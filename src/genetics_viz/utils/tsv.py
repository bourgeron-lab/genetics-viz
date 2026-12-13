"""Tab-separated file reading helpers."""

import csv
import fcntl
import gzip
import logging
import re
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Tuple

import polars as pl

logger = logging.getLogger(__name__)


def clean_tsv_field(text: str) -> str:
    """Make free text safe as one TSV field: no tabs, no line breaks.

    The curation files (notes, diagnostics, validations) are appended to line by
    line, so a tab or newline typed into a comment would split the record.
    """
    return (
        text.replace("\t", " ")
        .replace("\r\n", " ")
        .replace("\n", " ")
        .replace("\r", " ")
    )


def _tsv_line(fields: Iterable[Any]) -> str:
    return "\t".join(clean_tsv_field(str(v)) for v in fields) + "\n"


def append_tsv_row(path: Path, header: List[str], fields: Iterable[Any]) -> None:
    """Append one record to a curation file, writing ``header`` first if it is new.

    Every field goes through :func:`clean_tsv_field`. The write holds an
    exclusive ``flock``, and the header check is made under it, at the end of
    the file as it is now: two first saves must not both write the header.
    """
    append_tsv_rows(path, header, [fields])


def append_tsv_rows(
    path: Path, header: List[str], rows: Iterable[Iterable[Any]]
) -> None:
    """Append several records under one lock, as :func:`append_tsv_row`.

    With no rows, this only creates the file with its header.

    A file whose header is a strict prefix of ``header`` was written before
    columns were added at the end; its header line is rewritten first, under
    the same lock, so the new records' extra fields are named. Older records
    keep their shorter lines, which ``csv.DictReader`` reads as empty there.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a+") as f:
        fcntl.flock(f.fileno(), fcntl.LOCK_EX)
        try:
            f.seek(0, 2)
            if f.tell() == 0:
                f.write("\t".join(header) + "\n")
            else:
                _extend_header(f, header)
            f.writelines(_tsv_line(fields) for fields in rows)
            # Before unlocking: buffered lines would reach the file only at
            # close, and the next writer would find it empty.
            f.flush()
        finally:
            fcntl.flock(f.fileno(), fcntl.LOCK_UN)


def _extend_header(f: Any, header: List[str]) -> None:
    """Rewrite the header of the locked ``a+`` file ``f`` when it is a prefix of ``header``."""
    f.seek(0)
    current = f.readline().rstrip("\r\n").split("\t")
    if len(current) >= len(header) or header[: len(current)] != current:
        return
    rest = f.read()
    f.truncate(0)
    # Append mode writes at the end, which is now the start.
    f.write("\t".join(header) + "\n" + rest)


def rewrite_tsv_rows(
    path: Path, change: Callable[[List[Dict[str, str]]], bool]
) -> bool:
    """Edit a curation file in place: read, ``change`` the rows, write back.

    ``change`` edits the list of row dicts in place and returns whether it
    changed anything; the file is rewritten only then. Read and write happen
    under one exclusive ``flock``, so a save in between is neither lost nor
    truncated away. Returns ``change``'s answer, ``False`` for a missing file.

    Rows are read with ``QUOTE_NONE`` and written back unquoted, as
    :func:`append_tsv_row` writes them: a ``csv.DictWriter`` would quote a
    comment holding ``"``, and the next read would keep the quotes.
    """
    if not path.exists():
        return False
    with open(path, "r+") as f:
        fcntl.flock(f.fileno(), fcntl.LOCK_EX)
        try:
            reader = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
            rows = list(reader)
            fieldnames = list(reader.fieldnames or [])
            if not change(rows):
                return False
            f.seek(0)
            f.write("\t".join(fieldnames) + "\n")
            f.writelines(
                _tsv_line(row.get(name) or "" for name in fieldnames) for row in rows
            )
            f.truncate()
            f.flush()
            return True
        finally:
            fcntl.flock(f.fileno(), fcntl.LOCK_UN)


def set_ignore(
    path: Path,
    family_id: str,
    variant_key: str,
    sample: str,
    timestamp: str,
    ignore_value: str,
) -> bool:
    """Set ``Ignore`` on one validation or diagnostic record, in place.

    The record is the one of this family, variant, sample and timestamp: both
    kinds of file key their rows alike. Returns False when none matches.
    """

    def change(rows: List[Dict[str, str]]) -> bool:
        for row in rows:
            if (
                row.get("FID") == family_id
                and row.get("Variant") == variant_key
                and row.get("Sample") == sample
                and row.get("Timestamp") == timestamp
            ):
                row["Ignore"] = ignore_value
                return True
        return False

    return rewrite_tsv_rows(path, change)


def _header(path: Path) -> list[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        return fh.readline().rstrip("\n").split("\t")


def read_tsv_or_none(
    path: Path,
    *,
    string_columns: Optional[Iterable[str]] = None,
    parquet: bool = False,
    **kwargs: Any,
) -> pl.DataFrame | None:
    """Read a tab-separated file, returning ``None`` when it holds no rows at all.

    Wombat writes a zero-byte file when a step produced nothing - a family
    without two sequenced parents has no de novo mutations to report, for
    instance - and :func:`polars.read_csv` raises ``NoDataError`` on such a
    file rather than returning an empty frame. That is an expected, ordinary
    outcome here, not a failure, so it comes back as ``None`` and callers can
    skip the file without wrapping every read in a try/except that would also
    swallow real errors.

    A file carrying only a header still returns an empty DataFrame, which a
    ``len(df) == 0`` check already covers, and a *missing* file still raises
    ``FileNotFoundError`` - that one is not expected.

    ``string_columns`` names identifier columns to read as strings when the
    file has them. Left to inference, a column of family IDs whose first rows
    happen to be numeric is typed as an integer, and the read then fails on the
    first ID that is not (``AU-ANG-FER-MPX3``).

    Other keyword arguments are passed through to :func:`polars.read_csv`;
    ``separator`` defaults to a tab.

    ``parquet`` reads ghfc-ngs's Parquet copy instead when it is current
    (:func:`parquet_copy`), typed as the TSV read would be
    (:func:`read_parquet_copy`). Only the cohort tables have one: callers
    reading them opt in, so other reads pay no extra stat over the share.
    """
    if parquet and isinstance(path, (str, Path)):
        copy = parquet_copy(Path(path))
        if copy is not None and _parquet_kwargs_ok(kwargs):
            return read_parquet_copy(copy, string_columns=string_columns, **kwargs)
    kwargs.setdefault("separator", "\t")
    if string_columns:
        wanted = set(string_columns)
        overrides = {c: pl.Utf8 for c in _header(Path(path)) if c in wanted}
        if overrides:
            kwargs["schema_overrides"] = {
                **overrides,
                **kwargs.get("schema_overrides", {}),
            }
    try:
        return pl.read_csv(path, **kwargs)
    except pl.exceptions.NoDataError:
        return None


#: ``read_csv`` arguments :func:`read_parquet_copy` honours. A read with any
#: other one (``skip_rows``, ``n_rows``…) goes to the TSV.
_PARQUET_KWARGS = {
    "separator",
    "null_values",
    "infer_schema_length",
    "infer_schema",
    "schema_overrides",
    "quote_char",
    "columns",
    "truncate_ragged_lines",
    "ignore_errors",
    "low_memory",
}


def _parquet_kwargs_ok(kwargs: Dict[str, Any]) -> bool:
    columns = kwargs.get("columns")
    if columns is not None and not all(isinstance(c, str) for c in columns):
        return False  # by index: the copy can have a column more (family_id)
    if kwargs.get("has_header", True) is not True:
        return False
    return set(kwargs) - {"has_header"} <= _PARQUET_KWARGS


#: How much older than its table a Parquet copy may be and still be its copy.
PARQUET_SLACK_S = 600


def parquet_copy(path: Path) -> Optional[Path]:
    """ghfc-ngs's Parquet copy of a cohort table, when it is current.

    ghfc-ngs (#140, #141) writes ``<name>.parquet`` beside
    the large cohort tables (Wombat results, ``dnm``, ROH ``roh`` and
    ``roh_genes``, STR ``genotypes``, WisecondorX ``_aberrations.bed``), in
    the task that writes the table. Nextflow publishes the two a moment apart,
    in either order (CANDY_mpx's copy is 0.16 s older than its table), so the
    copy is used unless it is more than :data:`PARQUET_SLACK_S` older: a
    table rewritten by an older pipeline keeps a copy hours or days old.
    A copy is ~10 times smaller than the TSV, and over SMB the transfer is
    the cost: dataset_paper's 144 MB Wombat de novo table took 12.7 s.
    """
    copy = path.with_suffix(".parquet")
    if copy == path:
        return None
    try:
        table, parquet = path.stat().st_mtime, copy.stat().st_mtime
    except OSError:
        return None
    return copy if parquet >= table - PARQUET_SLACK_S else None


def read_parquet_copy(
    path: Path,
    *,
    columns: Optional[Iterable[str]] = None,
    string_columns: Optional[Iterable[str]] = None,
    schema_overrides: Optional[Dict[str, Any]] = None,
    infer_schema_length: Optional[int] = 100,
    infer_schema: bool = True,
    drop: Iterable[str] = (),
    **_: Any,
) -> Optional[pl.DataFrame]:
    """A Parquet copy, typed as :func:`read_tsv_or_none` would type its TSV.

    The copy is typed from all its values, ``.`` and empty cells null, IDs
    text. A read of every column as text (``infer_schema=False`` or
    ``infer_schema_length=0``) casts them all back to ``String``, numbers as
    Polars writes them (``1.2e-5`` for the TSV's ``1.2e-05``); otherwise
    ``schema_overrides`` and ``string_columns`` are applied. ``columns`` keeps
    those the copy has; ``drop`` removes columns the TSV does not have (the
    Wombat copy's ``family_id``). ``None`` for a copy with no column: the copy
    of a blank table.
    """
    names = list(pl.read_parquet_schema(path))
    if not names:
        return None
    wanted = [c for c in names if c not in set(drop)]
    if columns is not None:
        keep = set(columns)
        wanted = [c for c in wanted if c in keep]
    df = pl.read_parquet(path, columns=wanted)
    if not infer_schema or infer_schema_length == 0:
        return df.with_columns(pl.all().cast(pl.String))
    casts: Dict[str, Any] = {c: pl.String for c in string_columns or ()}
    casts.update(schema_overrides or {})
    present = {c: t for c, t in casts.items() if c in df.columns}
    if present:
        df = df.with_columns(
            pl.col(c).cast(t, strict=False) for c, t in present.items()
        )
    return df


def inputs_step(path: Path) -> Optional[str]:
    """The ``#step`` of a pipeline ``inputs.tsv`` snapshot, ``None`` if unknown.

    The snapshot opens with ``#``-prefixed key/value lines (``#inputs v1``,
    ``#step sampleqc``, ``#label …``). Only those lines are read.
    """
    try:
        with open(path, "r") as f:
            for line in f:
                if not line.startswith("#"):
                    break
                key, _, value = line.rstrip("\n").partition("\t")
                if key == "#step":
                    return value.strip() or None
    except OSError:
        return None
    return None


def find_labels(
    directory: Path, prefix: str, kind: str, step: Optional[str] = None
) -> List[str]:
    """Labels of the ``<prefix>.<label>.<kind>.tsv`` files in ``directory``.

    Newest first, then by name. The label is the whole middle of the name: a
    lazy capture would cut a dotted label short. Used where the pipeline names
    a step's files by a free label (an STR catalog, a sample QC sites file)
    rather than by a bundle version and filter tag.

    ``step`` keeps only the labels written by that pipeline step. Two steps
    can share a directory and a kind: ``sampleqc`` and ``genomeqc`` both write
    ``qc/<prefix>.<label>.{samples,flags}.tsv``. A label whose
    ``<prefix>.<label>.inputs.tsv`` names another ``#step`` is left out; one
    with no snapshot, or no ``#step`` in it, is kept.
    """
    if not directory.is_dir():
        return []
    pattern = re.compile(rf"^{re.escape(prefix)}\.(.+)\.{re.escape(kind)}\.tsv$")
    found: List[Tuple[float, str]] = []
    try:
        for entry in directory.iterdir():
            m = pattern.match(entry.name)
            if m:
                found.append((entry.stat().st_mtime, m.group(1)))
    except OSError:
        logger.warning("Cannot list %s", directory, exc_info=True)
        return []
    if step is not None:
        found = [
            (mtime, label)
            for mtime, label in found
            if inputs_step(directory / f"{prefix}.{label}.inputs.tsv") in (None, step)
        ]
    return [label for _, label in sorted(found, key=lambda t: (-t[0], t[1]))]


def collect_streaming(lf: pl.LazyFrame) -> pl.DataFrame:
    """Collect with the streaming engine, under either polars name for it.

    ``collect(engine="streaming")`` is the current name; polars before about
    1.23 (the project allows 1.17) refuses it and takes ``streaming=True``.
    Production installs with ``uvx``, which may resolve any allowed version.
    """
    try:
        return lf.collect(engine="streaming")
    except (TypeError, ValueError):
        return lf.collect(streaming=True)
