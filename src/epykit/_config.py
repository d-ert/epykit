r"""Process-wide runtime configuration helpers.

Currently exposes one knob: :func:`set_tmp_dir`, which redirects every
internal ``tempfile.TemporaryDirectory`` call (DMC chrom staging, DMR
tile aggregation, DVC streaming, smoothed-DMC pseudo-count store, etc.)
to a user-chosen directory. Useful when the default OS tempdir (Windows:
``%TEMP%`` on ``C:\``) sits on a small or full drive and you want
transient work to go elsewhere without setting environment variables.
"""

from __future__ import annotations

import logging
import os
import tempfile
from pathlib import Path

logger = logging.getLogger(__name__)


def set_tmp_dir(path: str | Path | None) -> str:
    """Redirect all of epykit's transient temp files to ``path``.

    Sets :data:`tempfile.tempdir` to ``path`` (created if it doesn't
    exist) AND mirrors the value into the ``TMPDIR``/``TEMP``/``TMP``
    environment variables so any subprocesses epykit spawns (Dask
    workers, Ray actors) inherit the same setting.

    Pass ``None`` to restore the OS default behaviour.

    Examples
    --------
    Redirect all epykit transient work to a path on a larger drive::

        import epykit as ep
        ep.set_tmp_dir("/scratch/epykit_tmp")  # or e.g. "C:/work/epykit_tmp" on Windows
        # ... every subsequent tl.dmc / tl.dmr / pp.smooth call now
        # stages its per-chrom parquet files under D:/work/epykit_tmp.

    Returns
    -------
    str
        The effective temp directory after the call (the OS default
        when ``path`` is None, otherwise the resolved absolute path).
    """
    if path is None:
        tempfile.tempdir = None
        for var in ("TMPDIR", "TEMP", "TMP"):
            os.environ.pop(var, None)
        effective = tempfile.gettempdir()
        logger.info("epykit tmp dir reset to OS default: %s", effective)
        return effective

    resolved = Path(path).expanduser().resolve()
    resolved.mkdir(parents=True, exist_ok=True)
    s = str(resolved)
    tempfile.tempdir = s
    for var in ("TMPDIR", "TEMP", "TMP"):
        os.environ[var] = s
    logger.info("epykit tmp dir set to: %s", s)
    return s


def _is_writable_dir(path: Path) -> bool:
    """Return True if *path* (or its nearest existing ancestor) is writable."""
    cur = path
    while not cur.exists():
        parent = cur.parent
        if parent == cur:
            return False
        cur = parent
    return cur.is_dir() and os.access(cur, os.W_OK | os.X_OK)


def _ensure_numba_cache_dir() -> None:
    """Redirect ``NUMBA_CACHE_DIR`` to a writable tempdir on read-only HPCs.

    Numba's ``@njit(cache=True)`` writes compiled caches next to the source
    file (``__pycache__``) or under the user's cache directory (``~/.cache``).
    In locked-down HPC containers (Singularity/Apptainer/SLURM) where both
    ``site-packages`` and ``$HOME`` are read-only, importing any module with
    ``@njit(cache=True)`` raises ``RuntimeError: cannot cache function``.

    When ``NUMBA_CACHE_DIR`` is not explicitly set and neither the package
    directory nor the standard user cache directory is writable, point
    ``NUMBA_CACHE_DIR`` at a subdirectory of :func:`tempfile.gettempdir`
    (respecting ``$TMPDIR`` / ``$SLURM_TMPDIR``) before Numba initializes.
    """
    if os.environ.get("NUMBA_CACHE_DIR"):
        return
    pkg_dir = Path(__file__).resolve().parent
    if _is_writable_dir(pkg_dir / "__pycache__"):
        return
    xdg = os.environ.get("XDG_CACHE_HOME")
    user_cache = Path(xdg) if xdg else Path.home() / ".cache"
    if _is_writable_dir(user_cache):
        return
    tmp_root = Path(tempfile.gettempdir())
    if _is_writable_dir(tmp_root):
        os.environ["NUMBA_CACHE_DIR"] = str(tmp_root / "epykit_numba_cache")


def get_tmp_dir() -> str:
    """Return the directory currently used for epykit's transient files."""
    return tempfile.tempdir or tempfile.gettempdir()


__all__ = ["get_tmp_dir", "set_tmp_dir"]
