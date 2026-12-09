"""The ghfc-ngs workflow parameters file of a cohort.

Every cohort directory may hold ``<NAME>.params.yml``, the parameter file the
workflow was launched with. Its ``steps`` array is the list of pipeline steps
requested for the cohort, and it is the only source of that list until the
pipeline writes a run record (see :mod:`genetics_viz.utils.cohort_state`).

A project may say what its cohorts share once, in ``<PROJECT>.params.yml``
beside ``cohorts/`` (ghfc-ngs ``documentation/params.md``, "A project file and a
cohort file"). The workflow then runs on the two as one: the project's keys,
the cohort's over them. :func:`load_params` returns that, so a label the
project file holds (``mito_label``, ``cnv_panel_dir``) is found whichever file
says it; :func:`load_params_file` reads one file alone.

Functions here take paths rather than a :class:`~genetics_viz.models.Cohort`,
so the module stays free of a models import -- the same reason given in
``utils/ancestry.py`` for its loosely typed cohort argument.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import yaml

logger = logging.getLogger(__name__)

#: Preferred first. The workflow writes ``.yml``; tolerating the other spelling
#: costs one extra stat and saves a cohort from silently losing both new tabs.
_PARAMS_SUFFIXES = (".params.yml", ".params.yaml")

#: ``(path, mtime, size)`` -> parsed mapping. Keyed on the stat rather than the
#: path alone so an edited file is re-read without any invalidation plumbing.
_params_cache: Dict[Tuple[str, float, int], Dict[str, Any]] = {}


def find_params_file(cohort_dir: Path, cohort_name: str) -> Optional[Path]:
    """Return the cohort's workflow parameters file, or None when absent."""
    for suffix in _PARAMS_SUFFIXES:
        candidate = cohort_dir / f"{cohort_name}{suffix}"
        if candidate.is_file():
            return candidate
    return None


def find_project_params_file(params_file: Optional[Path]) -> Optional[Path]:
    """The project parameters file a cohort's file is read with, or None.

    ``<DATA>/<PROJECT>.params.yml`` for ``<DATA>/cohorts/<NAME>/<NAME>.params.yml``,
    ``<PROJECT>`` being the name of the data directory: where ghfc-ngs's
    launcher looks. None when the file is not under a ``cohorts`` directory, or
    the project has no such file.
    """
    if params_file is None:
        return None
    cohorts_dir = params_file.parent.parent
    if cohorts_dir.name != "cohorts":
        return None
    project_dir = cohorts_dir.parent
    for suffix in _PARAMS_SUFFIXES:
        candidate = project_dir / f"{project_dir.name}{suffix}"
        if candidate.is_file():
            return candidate
    return None


def read_params_text(path: Path) -> str:
    """Return the file verbatim, comments included.

    The Parameters tab shows this rather than a re-serialised mapping: the real
    files carry substantial explanation in comments (the ``ancestry_panel_name``
    invalidation warning, the depth/GQ threshold measurements) that parsing
    throws away.
    """
    try:
        return path.read_text()
    except OSError as e:
        logger.warning("Could not read params file %s: %s", path, e)
        return ""


def load_params(path: Path) -> Dict[str, Any]:
    """The parameters a cohort runs on: its project's file, then its own.

    As the workflow reads them: the project's keys, the cohort's over them, and
    the project's ``resources`` kept apart as ``project_resources``. A cohort
    whose project has no parameters file is its own file alone. Each file is
    cached on its stat, so an edit of either is picked up.
    """
    cohort = load_params_file(path)
    project_file = find_project_params_file(path)
    if project_file is None:
        return cohort
    merged: Dict[str, Any] = {}
    for key, value in load_params_file(project_file).items():
        merged["project_resources" if key == "resources" else key] = value
    merged.update(cohort)
    return merged


def load_params_file(path: Path) -> Dict[str, Any]:
    """Parse one parameters file, cached on its stat. Returns {} on failure."""
    try:
        stat = path.stat()
    except OSError as e:
        logger.warning("Could not stat params file %s: %s", path, e)
        return {}

    key = (str(path), stat.st_mtime, stat.st_size)
    cached = _params_cache.get(key)
    if cached is not None:
        return cached

    try:
        with open(path, "r") as f:
            data = yaml.safe_load(f) or {}
    except (OSError, yaml.YAMLError) as e:
        # A malformed params file is a degraded state, not an error: the rest of
        # the cohort page still works without it.
        logger.warning("Could not parse params file %s: %s", path, e)
        data = {}

    if not isinstance(data, dict):
        logger.warning("Params file %s is not a mapping", path)
        data = {}

    _params_cache[key] = data
    return data


def get_requested_steps(params: Dict[str, Any]) -> List[str]:
    """Return the ``steps`` array as a list of strings.

    Coerced defensively: the key may be missing, a scalar, or carry non-string
    entries, and none of those should break the page that renders it.
    """
    raw = params.get("steps")
    if isinstance(raw, str):
        return [raw]
    if not isinstance(raw, (list, tuple)):
        return []
    return [str(step) for step in raw if step is not None]


def clear_params_cache() -> None:
    """Drop every cached parameters mapping."""
    _params_cache.clear()
