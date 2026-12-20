"""Unit and parity tests for the streaming Parquet methylstore converter."""

from __future__ import annotations

import gzip
import json
import logging
from pathlib import Path

import polars as pl
import pytest

import epykit as ep
from epykit import convert as conv
from epykit.cli import build_parser
from epykit.io import _resolve_n_jobs

EXPECTED_SCHEMA = {
    "chrom": pl.Utf8,
    "pos": pl.Int32,
    "strand": pl.Utf8,
    "context": pl.Utf8,
    "N_meth": pl.Int32,
    "N_unmeth": pl.Int32,
    "coverage": pl.Int32,
    "sample": pl.Utf8,
}


def _read_sample_store(store_dir: Path, sample_id: str) -> pl.DataFrame:
    sample_dir = store_dir / f"sample={sample_id}"
    parts = sorted(sample_dir.glob("chrom=*/part-0.parquet"))
    if not parts:
        return pl.DataFrame(schema=EXPECTED_SCHEMA)
    return pl.concat([pl.read_parquet(str(p)) for p in parts]).sort(["chrom", "pos"])


def _write_cov(path: Path, rows: list[tuple[str, int, int, float, int, int]], *, gz: bool = False) -> None:
    text = "".join(f"{c}\t{s}\t{e}\t{pct:.2f}\t{m}\t{u}\n" for c, s, e, pct, m, u in rows)
    if gz:
        with gzip.open(path, "wt", encoding="utf-8") as fh:
            fh.write(text)
    else:
        path.write_text(text, encoding="utf-8")


def _write_fasta(path: Path, seqs: dict[str, str]) -> Path:
    lines: list[str] = []
    for chrom, seq in seqs.items():
        lines.append(f">{chrom}\n")
        lines.append(f"{seq}\n")
    path.write_text("".join(lines), encoding="utf-8")
    # Build .fai index via pyfaidx
    from pyfaidx import Fasta

    fa = Fasta(str(path))
    fa.close()
    return path


def test_bismark_cov_and_gz_schema_and_coordinates(tmp_path: Path) -> None:
    rows = [
        ("chr1", 100, 100, 75.0, 3, 1),
        ("chr1", 200, 200, 50.0, 5, 5),
        ("chr2", 50, 50, 100.0, 10, 0),
    ]
    plain = tmp_path / "s1.cov"
    gz = tmp_path / "s1.cov.gz"
    _write_cov(plain, rows, gz=False)
    _write_cov(gz, rows, gz=True)

    out_plain = tmp_path / "out_plain"
    out_gz = tmp_path / "out_gz"
    base1 = conv.convert_sample(str(plain), "s1", str(out_plain))
    base2 = conv.convert_sample(str(gz), "s1", str(out_gz))
    assert base1 == "one_based"
    assert base2 == "one_based"

    df1 = _read_sample_store(out_plain, "s1")
    df2 = _read_sample_store(out_gz, "s1")
    assert dict(df1.schema) == EXPECTED_SCHEMA
    assert df1.equals(df2)
    # 1-based positions shifted by -1
    assert df1["pos"].to_list() == [99, 199, 49]
    assert df1["coverage"].to_list() == [4, 10, 10]
    assert df1["strand"].to_list() == ["*", "*", "*"]


def test_methyldackel_and_combined_strand_bed(tmp_path: Path) -> None:
    md_path = tmp_path / "sample.bedGraph"
    md_path.write_text(
        'track type="bedGraph" description="MethylDackel"\n'
        "chr1\t10\t11\t80.0\t4\t1\n"
        "chr1\t20\t21\t50.0\t2\t2\n",
        encoding="utf-8",
    )
    out_md = tmp_path / "out_md"
    base_md = conv.convert_sample(str(md_path), "s_md", str(out_md), format="methyldackel")
    assert base_md == "zero_based"
    df_md = _read_sample_store(out_md, "s_md")
    assert dict(df_md.schema) == EXPECTED_SCHEMA
    assert df_md["pos"].to_list() == [10, 20]
    assert df_md["N_meth"].to_list() == [4, 2]
    assert df_md["N_unmeth"].to_list() == [1, 2]
    assert df_md["coverage"].to_list() == [5, 4]

    bed_path = tmp_path / "combined.bed"
    bed_path.write_text(
        "chr1\t100\t102\t3\t5\t60.0\t4\t5\t80.0\t7\t10\t70.0\n"
        "chr2\t300\t302\t0\t4\t0.0\t2\t6\t33.3\t2\t10\t20.0\n",
        encoding="utf-8",
    )
    out_bed = tmp_path / "out_bed"
    base_bed = conv.convert_sample(
        str(bed_path), "s_bed", str(out_bed), format="combined_strand_bed"
    )
    assert base_bed == "zero_based"
    df_bed = _read_sample_store(out_bed, "s_bed")
    assert dict(df_bed.schema) == EXPECTED_SCHEMA
    assert df_bed["pos"].to_list() == [100, 300]
    assert df_bed["N_meth"].to_list() == [7, 2]
    assert df_bed["N_unmeth"].to_list() == [3, 8]
    assert df_bed["coverage"].to_list() == [10, 10]


def test_position_based_dyad_merging_edge_cases(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # 0-based input (end == start + 1) covering:
    # - pair [10, 11] -> 10
    # - triple [20, 21, 22] -> (20,21)->20, singleton 22
    # - quad [30, 31, 32, 33] -> (30,31)->30, (32,33)->32
    # - duplicates [40, 40, 41] -> 40 (sum of all 3)
    # - right-hand duplicates [50, 51, 51] -> 50 (sum of all 3)
    # - pure duplicate singleton [60, 60] -> 60
    # Deliberately out of order to test sorting too!
    rows = [
        ("chr1", 60, 61, 50.0, 1, 1),
        ("chr1", 11, 12, 50.0, 2, 3),
        ("chr1", 10, 11, 50.0, 4, 1),
        ("chr1", 22, 23, 50.0, 1, 0),
        ("chr1", 20, 21, 50.0, 2, 2),
        ("chr1", 21, 22, 50.0, 3, 1),
        ("chr1", 30, 31, 50.0, 1, 0),
        ("chr1", 31, 32, 50.0, 2, 0),
        ("chr1", 32, 33, 50.0, 3, 0),
        ("chr1", 33, 34, 50.0, 4, 0),
        ("chr1", 40, 41, 50.0, 1, 1),
        ("chr1", 40, 41, 50.0, 2, 2),
        ("chr1", 41, 42, 50.0, 3, 3),
        ("chr1", 50, 51, 50.0, 1, 0),
        ("chr1", 51, 52, 50.0, 2, 0),
        ("chr1", 51, 52, 50.0, 3, 0),
        ("chr1", 60, 61, 50.0, 4, 5),
    ]
    cov_path = tmp_path / "dyads.cov"
    _write_cov(cov_path, rows)

    out_merged = tmp_path / "merged"
    with caplog.at_level(logging.WARNING, logger="epykit.convert"):
        conv.convert_sample(str(cov_path), "s1", str(out_merged), merge_strands=True)

    assert any("Paired 6 dyads" in rec.message for rec in caplog.records)

    df = _read_sample_store(out_merged, "s1")
    assert df["pos"].to_list() == [10, 20, 22, 30, 32, 40, 50, 60]
    assert df["N_meth"].to_list() == [6, 5, 1, 3, 7, 6, 6, 5]
    assert df["N_unmeth"].to_list() == [4, 3, 0, 0, 0, 6, 0, 6]
    assert df["coverage"].to_list() == [10, 8, 1, 3, 7, 12, 6, 11]

    # merge_strands=False keeps all 17 rows sorted by pos with no warning
    caplog.clear()
    out_unmerged = tmp_path / "unmerged"
    with caplog.at_level(logging.WARNING, logger="epykit.convert"):
        conv.convert_sample(str(cov_path), "s1", str(out_unmerged), merge_strands=False)
    assert not caplog.records
    df_u = _read_sample_store(out_unmerged, "s1")
    assert df_u.height == len(rows)
    assert df_u["pos"].is_sorted()


def test_premerged_file_emits_no_warning(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    rows = [
        ("chr1", 10, 11, 50.0, 2, 2),
        ("chr1", 15, 16, 50.0, 3, 3),
        ("chr2", 100, 101, 50.0, 4, 1),
    ]
    cov_path = tmp_path / "premerged.cov"
    _write_cov(cov_path, rows)

    with caplog.at_level(logging.WARNING, logger="epykit.convert"):
        conv.convert_sample(str(cov_path), "s1", str(tmp_path / "out"), merge_strands=True)
    assert not caplog.records


def test_interleaved_chroms_within_and_across_batches(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Interleaved chr1 / chr2 / chr1 / chr2 with dyads split across blocks
    rows = [
        ("chr1", 10, 11, 50.0, 3, 1),
        ("chr2", 50, 51, 50.0, 2, 2),
        ("chr1", 11, 12, 50.0, 4, 2),
        ("chr2", 51, 52, 50.0, 5, 1),
        ("chr1", 30, 31, 50.0, 1, 0),
        ("chr2", 80, 81, 50.0, 6, 4),
    ]
    interleaved = tmp_path / "interleaved.cov"
    contiguous = tmp_path / "contiguous.cov"
    _write_cov(interleaved, rows)
    _write_cov(contiguous, sorted(rows, key=lambda r: (r[0], r[1])))

    out_contig = tmp_path / "out_contig"
    out_in_batch = tmp_path / "out_in_batch"
    out_cross_batch = tmp_path / "out_cross_batch"

    conv.convert_sample(str(contiguous), "s1", str(out_contig))
    conv.convert_sample(str(interleaved), "s1", str(out_in_batch))

    # Force multi-batch streaming AND deferred spill on tiny 6-row file
    monkeypatch.setattr(conv, "_DEFERRED_ROW_LIMIT", 2)
    conv.convert_sample(str(interleaved), "s1", str(out_cross_batch), _chunk_size=2)

    df_ref = _read_sample_store(out_contig, "s1")
    df_in = _read_sample_store(out_in_batch, "s1")
    df_cross = _read_sample_store(out_cross_batch, "s1")

    assert df_in.equals(df_ref)
    assert df_cross.equals(df_ref)
    assert df_ref["chrom"].to_list() == ["chr1", "chr1", "chr2", "chr2"]
    assert df_ref["pos"].to_list() == [10, 30, 50, 80]
    assert df_ref["N_meth"].to_list() == [7, 1, 7, 6]


def test_reference_fasta_strand_inference_and_merge(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # 0-based seq: index 0=A, 1=C, 2=G, 3=T, 4=c, 5=g, 6=N, 7=C, 8=A, 9=G
    fa = _write_fasta(tmp_path / "ref.fa", {"chr1": "ACGTcgNCAG"})

    # 1-based Bismark coords (start==end): shift -1 gives 0-based pos:
    # pos=1 (C,+), pos=2 (G,-) -> pair at 1
    # pos=4 (c,+), pos=5 (g,-) -> pair at 4
    # pos=7 (C,+)              -> unpaired + at 7
    # pos=9 (G,-)              -> unpaired - shifted to 8
    # pos=6 (N,*)              -> *
    # pos=50 (OOB,*)           -> *
    # chrUn (missing chrom)    -> *
    rows = [
        ("chr1", 2, 2, 50.0, 3, 1),
        ("chr1", 3, 3, 50.0, 2, 4),
        ("chr1", 5, 5, 50.0, 5, 0),
        ("chr1", 6, 6, 50.0, 1, 1),
        ("chr1", 7, 7, 50.0, 1, 0),
        ("chr1", 8, 8, 50.0, 4, 2),
        ("chr1", 10, 10, 50.0, 2, 3),
        ("chr1", 51, 51, 50.0, 1, 1),
        ("chrUn", 2, 2, 50.0, 2, 0),
    ]
    cov_path = tmp_path / "ref_test.cov"
    _write_cov(cov_path, rows)

    # merge_strands=False: exact inferred strand on every row
    out_unmerged = tmp_path / "out_unmerged"
    conv.convert_sample(
        str(cov_path),
        "s1",
        str(out_unmerged),
        reference_fasta=str(fa),
        merge_strands=False,
    )
    df_u = _read_sample_store(out_unmerged, "s1")
    chr1_u = df_u.filter(pl.col("chrom") == "chr1").sort("pos")
    assert chr1_u["pos"].to_list() == [1, 2, 4, 5, 6, 7, 9, 50]
    assert chr1_u["strand"].to_list() == ["+", "-", "+", "-", "*", "+", "-", "*"]
    chrun_u = df_u.filter(pl.col("chrom") == "chrUn")
    assert chrun_u["strand"].to_list() == ["*"]

    # Direct _infer_strand matches
    inferred = conv._infer_strand(df_u.select(["chrom", "pos"]), str(fa))
    assert inferred.to_list() == df_u["strand"].to_list()

    # merge_strands=True: merges + and shifted -, logs exact unpaired warning
    out_merged = tmp_path / "out_merged"
    with caplog.at_level(logging.WARNING, logger="epykit.convert"):
        conv.convert_sample(
            str(cov_path),
            "s1",
            str(out_merged),
            reference_fasta=str(fa),
            merge_strands=True,
        )
    assert any("Paired sites: 2" in r.message for r in caplog.records)
    assert any("Unpaired + strand: 1/3" in r.message for r in caplog.records)
    assert any("Unpaired - strand: 1/3" in r.message for r in caplog.records)

    df_m = _read_sample_store(out_merged, "s1")
    chr1_m = df_m.filter(pl.col("chrom") == "chr1").sort("pos")
    assert chr1_m["pos"].to_list() == [1, 4, 7, 8]
    assert chr1_m["strand"].to_list() == ["+", "+", "+", "+"]
    assert chr1_m["N_meth"].to_list() == [5, 6, 4, 2]
    assert chr1_m["N_unmeth"].to_list() == [5, 1, 2, 3]
    assert chr1_m["coverage"].to_list() == [10, 7, 6, 5]

    # Direct _merge_cpg_pairs matches on chr1
    direct = conv._merge_cpg_pairs(chr1_u)
    assert direct.equals(chr1_m)


def test_canonical_only_and_empty_files(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    rows = [
        ("chr1", 10, 11, 50.0, 2, 2),
        ("chrUn_gl000220", 10, 11, 50.0, 3, 1),
        ("chrX", 20, 21, 50.0, 4, 0),
        ("chr14_KI270722v1_random", 30, 31, 50.0, 1, 1),
    ]
    cov_path = tmp_path / "mixed.cov"
    _write_cov(cov_path, rows)

    out_dir = tmp_path / "store"
    with caplog.at_level(logging.INFO, logger="epykit._chroms"):
        conv.convert_sample(str(cov_path), "s1", str(out_dir), canonical_only=True)

    df = _read_sample_store(out_dir, "s1")
    assert sorted(df["chrom"].unique().to_list()) == ["chr1", "chrX"]
    assert any("dropping 2 contig(s)" in r.message for r in caplog.records)

    # All-non-canonical replaces prior partitions cleanly
    non_canon = tmp_path / "non_canon.cov"
    _write_cov(non_canon, [("chrUn_foo", 10, 11, 50.0, 1, 1)])
    conv.convert_sample(str(non_canon), "s1", str(out_dir), canonical_only=True)
    assert list((out_dir / "sample=s1").glob("chrom=*")) == []

    # 0-byte empty file and header-only MethylDackel file
    empty_cov = tmp_path / "empty.cov"
    empty_cov.write_text("", encoding="utf-8")
    assert conv.convert_sample(str(empty_cov), "s_empty", str(out_dir)) == "zero_based"
    assert list((out_dir / "sample=s_empty").glob("chrom=*")) == []

    empty_md = tmp_path / "empty.bedGraph"
    empty_md.write_text('track type="bedGraph"\n', encoding="utf-8")
    assert (
        conv.convert_sample(str(empty_md), "s_empty_md", str(out_dir), format="methyldackel")
        == "zero_based"
    )
    assert list((out_dir / "sample=s_empty_md").glob("chrom=*")) == []


def test_manifest_merge_strands_cache_compatibility(tmp_path: Path) -> None:
    cov_path = tmp_path / "s1.cov"
    _write_cov(
        cov_path,
        [
            ("chr1", 10, 11, 50.0, 2, 1),
            ("chr1", 11, 12, 50.0, 3, 2),
        ],
    )
    store = tmp_path / "store"

    # Initial conversion (merge_strands=True)
    assert conv.ensure_converted_sample(str(cov_path), "s1", str(store), merge_strands=True) is True
    # Cached hit
    assert (
        conv.ensure_converted_sample(str(cov_path), "s1", str(store), merge_strands=True) is False
    )

    # Simulate a legacy manifest_version=2 file without the merge_strands key
    mp = store / "sample=s1" / conv.RAW_MANIFEST_NAME
    payload = json.loads(mp.read_text())
    assert payload["merge_strands"] is True
    del payload["merge_strands"]
    mp.write_text(json.dumps(payload))

    # Legacy manifest reuses for merge_strands=True
    assert (
        conv.ensure_converted_sample(str(cov_path), "s1", str(store), merge_strands=True) is False
    )
    # Toggling to merge_strands=False invalidates and rebuilds
    assert (
        conv.ensure_converted_sample(str(cov_path), "s1", str(store), merge_strands=False) is True
    )
    df_unmerged = _read_sample_store(store, "s1")
    assert df_unmerged.height == 2
    assert json.loads(mp.read_text())["merge_strands"] is False
    # Subsequent call with merge_strands=False hits cache
    assert (
        conv.ensure_converted_sample(str(cov_path), "s1", str(store), merge_strands=False) is False
    )


def test_resolve_n_jobs_and_parallel_read_bismark(tmp_path: Path) -> None:
    assert _resolve_n_jobs(None, 0) == 1
    assert _resolve_n_jobs(None, 1) == 1
    assert 1 <= _resolve_n_jobs(None, 10) <= 8
    assert _resolve_n_jobs(1, 10) == 1
    assert _resolve_n_jobs(4, 2) == 2
    assert _resolve_n_jobs(-1, 3) >= 1
    with pytest.raises(ValueError, match="n_jobs"):
        _resolve_n_jobs(0, 4)
    with pytest.raises(ValueError, match="n_jobs"):
        _resolve_n_jobs(-2, 4)

    # Create 4 gzipped samples and verify n_jobs=1 and n_jobs=3 produce identical stores
    sheet_lines = ["sample_id,group,path\n"]
    for i in range(4):
        p = tmp_path / f"sample_{i}.cov.gz"
        rows = [
            ("chr1", 100 + i, 100 + i, 50.0, 2 + i, 3),
            ("chr1", 101 + i, 101 + i, 50.0, 4, 1 + i),
            ("chr2", 500, 500, 80.0, 8, 2),
        ]
        _write_cov(p, rows, gz=True)
        grp = "trt" if i < 2 else "ctrl"
        sheet_lines.append(f"S{i},{grp},{p}\n")
    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text("".join(sheet_lines), encoding="utf-8")

    md_seq = ep.read_bismark(
        str(sheet),
        treatment_group="trt",
        control_group="ctrl",
        store_dir=str(tmp_path / "store_seq"),
        n_jobs=1,
    )
    md_par = ep.read_bismark(
        str(sheet),
        treatment_group="trt",
        control_group="ctrl",
        store_dir=str(tmp_path / "store_par"),
        n_jobs=3,
    )
    assert md_seq.uns["n_sites_raw"] == md_par.uns["n_sites_raw"] == 8
    for i in range(4):
        d1 = _read_sample_store(Path(md_seq.store), f"S{i}")
        d2 = _read_sample_store(Path(md_par.store), f"S{i}")
        assert d1.equals(d2)

    # Second call with n_jobs=None hits cache cleanly
    md_cached = ep.read_bismark(
        str(sheet),
        treatment_group="trt",
        control_group="ctrl",
        store_dir=str(tmp_path / "store_par"),
        n_jobs=None,
    )
    assert md_cached.uns["n_sites_raw"] == 8


def test_cli_convert_coordinate_base_flag(tmp_path: Path) -> None:
    cov = tmp_path / "s1.cov"
    _write_cov(cov, [("chr1", 10, 10, 50.0, 2, 2)])
    out = tmp_path / "cli_out"
    args = build_parser().parse_args(
        [
            "convert",
            "--input",
            str(cov),
            "--sample-id",
            "s1",
            "--output-dir",
            str(out),
            "--coordinate-base",
            "zero_based",
        ]
    )
    args.func(args)
    df = _read_sample_store(out, "s1")
    # Forced zero_based keeps pos == 10 (no -1 shift despite start == end)
    assert df["pos"].to_list() == [10]


def test_read_only_hpc_numba_safeguards(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import os
    import stat

    from epykit import _config, _convert_kernels

    # 1. _ensure_numba_cache_dir redirects to tempdir when pkg & HOME are read-only
    ro_pkg = tmp_path / "ro_pkg"
    ro_home = tmp_path / "ro_home"
    rw_tmp = tmp_path / "rw_tmp"
    ro_pkg.mkdir()
    ro_home.mkdir()
    rw_tmp.mkdir()
    os.chmod(ro_pkg, stat.S_IRUSR | stat.S_IXUSR)
    os.chmod(ro_home, stat.S_IRUSR | stat.S_IXUSR)
    try:
        monkeypatch.delenv("NUMBA_CACHE_DIR", raising=False)
        monkeypatch.setenv("HOME", str(ro_home))
        monkeypatch.setenv("XDG_CACHE_HOME", str(ro_home))
        monkeypatch.setattr(_config, "__file__", str(ro_pkg / "_config.py"))
        monkeypatch.setattr(_config.tempfile, "gettempdir", lambda: str(rw_tmp))

        _config._ensure_numba_cache_dir()
        assert os.environ.get("NUMBA_CACHE_DIR") == str(rw_tmp / "epykit_numba_cache")

        # Respects an explicit user-supplied NUMBA_CACHE_DIR
        monkeypatch.setenv("NUMBA_CACHE_DIR", "/custom/numba/cache")
        _config._ensure_numba_cache_dir()
        assert os.environ.get("NUMBA_CACHE_DIR") == "/custom/numba/cache"
    finally:
        os.chmod(ro_pkg, stat.S_IRWXU)
        os.chmod(ro_home, stat.S_IRWXU)

    # 2. _safe_njit falls back to cache=False if cache=True raises RuntimeError
    calls: list[bool] = []
    real_njit = _convert_kernels.njit

    def _flaky_njit(*, cache: bool = False, **kwargs):
        calls.append(cache)
        if cache:
            raise RuntimeError("cannot cache function: no locator available")
        return real_njit(cache=False, **kwargs)

    monkeypatch.setattr(_convert_kernels, "njit", _flaky_njit)

    @_convert_kernels._safe_njit(nogil=True)
    def _add_one(x: int) -> int:
        return x + 1

    assert calls == [True, False]
    assert _add_one(41) == 42
