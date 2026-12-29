"""On-disk layout of the mhcseqs data directory: where files live and what is there.

The build, the CLI, the versioned-dataset installer and the maintainer
scripts that use the data directory find it through
:func:`resolve_data_dir`: ``$MHCSEQS_DATA`` when set to a non-empty value,
otherwise ``~/.cache/mhcseqs``.  This module also names the built files and
backs the ``mhcseqs data`` CLI commands.  The data directory holds:

* **source** FASTA files downloaded from IMGT/HLA and IPD-MHC, under ``fasta/``
* **built** CSVs and reports produced by ``mhcseqs build``
* versioned datasets and source bundles (managed by
  :mod:`mhcseqs.mhc_protein_dataset`)

These functions are pure (no printing) so they can be unit-tested; the CLI
layer in ``__main__`` handles formatting.
"""

from __future__ import annotations

import gzip
import io
from contextlib import contextmanager
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Collection, Generator, Sequence, TextIO, cast

from .download import SOURCES


@contextmanager
def open_text_file(
    path: str | Path,
    mode: str = "r",
    *,
    encoding: str = "utf-8",
    newline: str | None = None,
) -> Generator[TextIO, None, None]:
    """Open a plain or ``.gz``-compressed text file transparently.

    Writes ``.gz`` files with ``mtime=0`` and an empty internal filename so
    regenerated compressed data artifacts remain byte-for-byte deterministic.
    """
    p = Path(path)
    if p.suffix == ".gz":
        base_mode = mode.replace("t", "")
        if any(flag in base_mode for flag in ("w", "a", "x")):
            with p.open(f"{base_mode}b") as raw_out:
                with gzip.GzipFile(filename="", mode=f"{base_mode}b", fileobj=raw_out, mtime=0) as gz_out:
                    with io.TextIOWrapper(gz_out, encoding=encoding, newline=newline) as text_out:
                        yield text_out
        else:
            with gzip.open(p, f"{base_mode}t", encoding=encoding, newline=newline) as text_in:
                yield cast(TextIO, text_in)
    else:
        with p.open(mode, encoding=encoding, newline=newline) as handle:
            yield cast(TextIO, handle)


def validate_csv_header(
    header: Sequence[str] | None,
    *,
    path: str | Path | None = None,
    required_columns: Collection[str] = (),
) -> dict[str, int]:
    """Validate a CSV header row and return its ``{column_name: index}`` position map.

    Rejects empty headers, blank column names, duplicate column names (required
    or optional), and missing required columns while preserving support for
    reordered unique columns.

    Parameters
    ----------
    header : sequence of str or None
        Header row returned by ``next(csv.reader(...), None)`` or
        ``csv.DictReader.fieldnames``.
    path : str or Path, optional
        File path included in error messages when validation fails.
    required_columns : collection of str, optional
        Column names that must be present in *header*.

    Returns
    -------
    dict of str to int
        Mapping from validated column name to 0-based column index.

    Raises
    ------
    ValueError
        If the header is empty, contains blank or repeated column names, or
        omits any column in *required_columns*.
    """
    label = f"CSV {Path(path).name}" if path is not None else "CSV"
    if not header:
        loc = f": {path}" if path is not None else ""
        raise ValueError(f"CSV file is empty{loc}")

    seen: dict[str, int] = {}
    duplicates: list[str] = []
    seen_duplicates: set[str] = set()
    blank_positions: list[int] = []
    for idx, raw_name in enumerate(header):
        name = raw_name.strip()
        if not name:
            blank_positions.append(idx)
            continue
        if name in seen:
            if name not in seen_duplicates:
                duplicates.append(name)
                seen_duplicates.add(name)
        else:
            seen[name] = idx

    if blank_positions:
        pos_list = ", ".join(str(p) for p in blank_positions)
        raise ValueError(f"{label} has blank header column name(s) at index {pos_list}")
    if duplicates:
        dup_list = ", ".join(sorted(duplicates))
        raise ValueError(f"{label} has duplicate header column(s): {dup_list}")

    missing = set(required_columns) - set(seen)
    if missing:
        raise ValueError(f"{label} is missing required column(s): {', '.join(sorted(missing))}")
    return seen


# Environment variable that overrides the default data directory.
DATA_DIR_ENV_VAR = "MHCSEQS_DATA"
SHARED_CACHE_DIR_ENV_VAR = "OPENVAX_DATA_CACHE"

# Built artifacts produced by the build pipeline, relative to the output dir.
RAW_CSV = "mhc-seqs-raw.csv"
FULL_SEQS_CSV = "mhc-full-seqs.csv"
MERGE_REPORT = "mhc-merge-report.txt"
VALIDATION_REPORT = "mhc-validation-report.txt"
CATALOG_MANIFEST_FILENAME = "mhc-catalog-manifest.json"
BUILT_FILES = (
    CATALOG_MANIFEST_FILENAME,
    RAW_CSV,
    FULL_SEQS_CSV,
    MERGE_REPORT,
    VALIDATION_REPORT,
)


def resolve_data_location(data_dir: str | Path | None = None):
    """Resolve the mhcseqs data directory and why it was chosen, without creating it.

    Precedence: explicit *data_dir* -> ``$MHCSEQS_DATA`` ->
    ``$OPENVAX_DATA_CACHE/mhcseqs`` -> populated shared platform cache ->
    populated legacy ``~/.cache/mhcseqs`` -> default shared platform cache.
    """
    import datacache

    return datacache.resolve_cache_dir(
        "mhcseqs",
        DATA_DIR_ENV_VAR,
        override=data_dir,
        legacy=(Path.home() / ".cache" / "mhcseqs",),
    )


def resolve_data_dir(data_dir: str | Path | None = None) -> Path:
    """Return the mhcseqs data directory, without creating it.

    Parameters
    ----------
    data_dir : str or Path, optional
        Explicit directory chosen by the caller. When given, it is returned
        as a :class:`~pathlib.Path` and the environment is ignored.

    Returns
    -------
    Path
        Resolved data directory path.
    """
    return Path(resolve_data_location(data_dir).path)


@dataclass
class DataFile:
    """One tracked data file (a source FASTA or a built artifact)."""

    key: str  # SOURCES key for sources, filename for built artifacts
    kind: str  # "source" or "built"
    path: Path
    exists: bool
    size: int  # bytes (0 if missing)
    mtime: float  # epoch seconds (0.0 if missing)
    url: str = ""  # upstream URL for sources, "" for built artifacts


def fasta_dir(data_dir: Path) -> Path:
    """Directory holding downloaded source FASTA files."""
    return data_dir / "fasta"


def find_csv(
    name: str,
    search_dir: str | Path | None = None,
    *,
    data_dir: str | Path | None = None,
) -> Path:
    """Locate a built CSV file in an explicit directory or the resolved data directory.

    Search order:
    1. *search_dir* (when explicitly provided, e.g. CLI ``--output-dir``)
    2. Resolved data directory (*data_dir* if given, else :func:`resolve_data_dir`)

    Raises
    ------
    FileNotFoundError
        If *name* does not exist in any candidate directory.
    """
    candidates: list[Path] = []
    if search_dir is not None:
        candidates.append(Path(search_dir).expanduser() / name)
    resolved_data = Path(data_dir).expanduser() if data_dir is not None else resolve_data_dir()
    candidates.append(resolved_data / name)
    seen: set[Path] = set()
    for p in candidates:
        resolved = p.resolve()
        if resolved in seen:
            continue
        seen.add(resolved)
        if p.exists():
            return p
    raise FileNotFoundError(f"{name} not found. Run 'mhcseqs data install catalog' (prebuilt release) or mhcseqs.build() / 'mhcseqs build' first.")


ALLELE_LOOKUP_FIELDS = (
    "two_field_allele",
    "representative_allele",
    "allele_normalized",
    "allele_raw",
    "source_id",
    "registry_id",
    "nucleotide_id",
)

# Provisional names from the deposits and their historical table spellings
# (#305). Use source accessions as fallbacks only, without assigning new
# registry alleles or expanding a match to other spellings of an allele.
PROVISIONAL_ACCESSIONS = {
    name.casefold(): accession.casefold()
    for accession, names in {
        "A8W3P6": ("BoLA-T5",),
        "A8W3P7": ("BoLA-T7",),
        "BAI44723.1": ("Mamu A2*0547", "Mamu-A2:0547"),
        "BAK52505.1": ("SLA-1-HB01",),
        "BAK52507.1": ("SLA-1-HB03",),
        "BAK52508.1": ("SLA-1-HB04",),
        "BAJ39880.1": ("SLA-2-HB01", "SLA-2:HB01"),
        "BAK86299.1": ("SLA-2-LWH", "SLA-2:LWH.AA"),
        "BAJ60598.1": ("SLA-2-TPK", "SLA-2:TPK.AA"),
        "BAK86300.1": ("SLA-2-YC", "SLA-2:YC.AA"),
        "BAK86301.1": ("SLA-2-YTH", "SLA-2:YTH.AA"),
    }.items()
    for name in names
}


@lru_cache(maxsize=8192)
def _cached_ranked_query_candidates(token: str) -> tuple[frozenset[str], frozenset[str]]:
    import mhcgnomes

    from .alleles import MOLECULE_RESULT_TYPES, canonical_allele_name, is_generated_short_prefix, padded_group_alias, parse_allele_name
    from .species import full_species_name_alias

    exact_candidates = {token.casefold()}
    fallback_candidates: set[str] = set()
    if accession := PROVISIONAL_ACCESSIONS.get(token.casefold()):
        fallback_candidates.add(accession)
    parsed = parse_allele_name(token)
    aliased = mhcgnomes.parse(
        token,
        required_result_types=MOLECULE_RESULT_TYPES,
        use_allele_aliases=True,
        raise_on_error=False,
    )
    if isinstance(parsed, mhcgnomes.Allele) and aliased == parsed:
        aliased = padded_group_alias(parsed)
    if aliased is not None and not is_generated_short_prefix(token, aliased) and aliased != parsed:
        aliased_restricted = aliased.restrict_allele_fields(2)
        for obj in (aliased, aliased_restricted):
            for cand in (canonical_allele_name(obj).casefold(), str(obj.to_string()).casefold()):
                if cand not in exact_candidates:
                    fallback_candidates.add(cand)
    if parsed is not None:
        restricted = parsed.restrict_allele_fields(2)
        obj_variants = [parsed, restricted]
        for obj in (parsed, restricted):
            exact_candidates.add(canonical_allele_name(obj).casefold())
            exact_candidates.add(str(obj.to_string()).casefold())
            # Bridge mhcgnomes >= 3.95.0 class-qualified gene-less AccessionedAllele
            # ("Species-classI*uniprot:ACC") <-> class-agnostic ("Species-uniprot:ACC")
            # so queries with or without class match both older and newer catalogs.
            if isinstance(obj, mhcgnomes.AccessionedAllele) and obj.gene is None and obj.mhc_class is not None:
                unqualified = obj.copy(mhc_class=None)
                obj_variants.append(unqualified)
                exact_candidates.add(canonical_allele_name(unqualified).casefold())
                exact_candidates.add(str(unqualified.to_string()).casefold())

        # Keep own-species full binomial aliases in exact_candidates, while placing
        # genus-parent and member-species bridged prefixes in fallback_candidates so
        # exact species matches (e.g. Bubu-DQA*22:02:02) are never shadowed by a
        # genus-parent row (BoLA-DQA*22:02:02) that happens to appear earlier in CSV.
        species = getattr(parsed, "species", None)
        if species is not None and species.name:
            own_alias = full_species_name_alias(species.name)
            if own_alias:
                for obj in obj_variants:
                    body = str(obj.to_string(include_species=False))
                    if body:
                        exact_candidates.add(f"{own_alias}-{body}".casefold())

            bridged_prefixes: set[str] = set()
            if species.name.endswith(" sp.") and species.mhc_prefix:
                for sp_obj in mhcgnomes.species.find_matching_species_objects(species.mhc_prefix):
                    if sp_obj.name:
                        alias = full_species_name_alias(sp_obj.name)
                        if alias:
                            bridged_prefixes.add(alias)
                    if sp_obj.mhc_prefix:
                        bridged_prefixes.add(sp_obj.mhc_prefix)
            parent = getattr(species, "parent", None)
            if parent is not None and getattr(parent, "name", None) and parent.name.endswith(" sp."):
                if parent.mhc_prefix:
                    bridged_prefixes.add(parent.mhc_prefix)
                parent_alias = full_species_name_alias(parent.name)
                if parent_alias:
                    bridged_prefixes.add(parent_alias)
            for rel_prefix in bridged_prefixes:
                for obj in obj_variants:
                    body = str(obj.to_string(include_species=False))
                    if body:
                        cand = f"{rel_prefix}-{body}".casefold()
                        if cand not in exact_candidates:
                            fallback_candidates.add(cand)

        # Bridge single-locus rat Class Ia haplotype 'a' (DA strain: RT1-A*a /
        # Rano-A*a -> curated full-length Rano-A1*a / RT1-A1*a, UniProt P16391).
        # Multi-locus haplotypes such as 'c' (PVG: both RT1-A1*c and RT1-A2*c)
        # are intentionally left un-aliased to avoid misattribution (#255).
        if (
            isinstance(restricted, mhcgnomes.Allele)
            and species is not None
            and getattr(species, "mhc_prefix", None) in ("RT1", "Rano")
            and restricted.gene_name == "A"
            and restricted.allele_fields == ("a",)
        ):
            exact_candidates.update({"rano-a1*a", "rt1-a1*a"})

        # Bridge 2-digit <-> 3-digit zero-padded numeric first allele fields
        # (e.g. literature "BF2*21:01" / "Gaga-BF2*21:01" <-> IPD-MHC "GallusGallus-BF2*021:01").
        if isinstance(restricted, mhcgnomes.Allele) and restricted.allele_fields:
            f0 = restricted.allele_fields[0]
            if f0.isdigit():
                alt_f0 = f0.zfill(3) if len(f0) == 2 else (f0[1:] if len(f0) == 3 and f0.startswith("0") else None)
                if alt_f0 is not None:
                    needle_colon = f"*{f0}:"
                    repl_colon = f"*{alt_f0}:"
                    needle_end = f"*{f0}"
                    repl_end = f"*{alt_f0}"
                    for bucket in (exact_candidates, fallback_candidates):
                        padded: set[str] = set()
                        for cand in bucket:
                            if needle_colon in cand:
                                padded.add(cand.replace(needle_colon, repl_colon, 1))
                            elif cand.endswith(needle_end):
                                padded.add(cand[: -len(needle_end)] + repl_end)
                        bucket.update(padded)
                    fallback_candidates.difference_update(exact_candidates)
    return frozenset(exact_candidates), frozenset(fallback_candidates)


def build_ranked_query_candidates(query: str) -> tuple[set[str], set[str]]:
    """Return ``(exact_candidates, fallback_candidates)`` for ranked allele lookup.

    *exact_candidates* includes the queried species' own canonical, raw, and
    binomial-alias forms. *fallback_candidates* includes attested allele
    aliases and genus or sibling species bridges. An exact row always wins.
    A normalized group can use a legacy alias only within that group.
    """
    token = query.strip()
    if not token:
        return set(), set()
    exact, fallback = _cached_ranked_query_candidates(token)
    return set(exact), set(fallback)


def build_query_candidates(query: str) -> set[str]:
    """Return casefolded candidate strings for matching an allele query against CSV rows."""
    exact, fallback = build_ranked_query_candidates(query)
    return exact | fallback


def _row_extra_match_tokens(row: dict[str, str]) -> set[str]:
    """Derive legacy/alias tokens for a CSV row to keep ``match_allele_row`` in parity with ``AlleleCatalog``."""
    extra: set[str] = set()
    tfa = (row.get("two_field_allele") or row.get("allele_normalized") or "").strip()
    if not tfa:
        return extra
    if "*" in tfa and ":" in tfa:
        left, right = tfa.split("*", 1)
        if left and ":" in right:
            db_acc = right.split()[0]
            if "-" not in left:
                extra.add(f"{left}-{db_acc}".casefold())
            else:
                sp_part, maybe_cls = left.rsplit("-", 1)
                if sp_part and maybe_cls.casefold() in ("classi", "classii"):
                    extra.add(f"{sp_part}-{db_acc}".casefold())
    if tfa.startswith(("H2-", "RT1-", "Rano-")) and "*uniprot:" not in tfa and "-uniprot:" not in tfa:
        extra.update(build_query_candidates(tfa))
    return extra


def match_allele_row(
    row: dict[str, str],
    query: str,
    *,
    query_candidates: set[str] | None = None,
) -> bool:
    """Return whether a raw or full-seqs CSV row matches *query*."""
    candidates = query_candidates if query_candidates is not None else build_query_candidates(query)
    if not candidates:
        return False
    for field in ALLELE_LOOKUP_FIELDS:
        val = (row.get(field) or "").strip()
        if val and val.casefold() in candidates:
            return True
    extra = _row_extra_match_tokens(row)
    return bool(extra and not extra.isdisjoint(candidates))


def _stat(path: Path, key: str, kind: str, url: str = "") -> DataFile:
    if path.exists():
        st = path.stat()
        return DataFile(key, kind, path, True, st.st_size, st.st_mtime, url)
    return DataFile(key, kind, path, False, 0, 0.0, url)


def inventory(data_dir: Path) -> list[DataFile]:
    """Return the status of every tracked source and built data file."""
    fdir = fasta_dir(data_dir)
    items = [_stat(fdir / info["filename"], key, "source", info["url"]) for key, info in SOURCES.items()]
    items += [_stat(data_dir / name, name, "built", "") for name in BUILT_FILES]
    return items


def clear(
    data_dir: Path,
    *,
    sources: bool = True,
    built: bool = False,
    source_keys: list[str] | None = None,
) -> list[Path]:
    """Delete cached data files; return the paths actually removed.

    Removes source FASTA files when *sources* is True (restricted to
    *source_keys* if given) and built CSVs/reports when *built* is True.
    """
    removed: list[Path] = []
    for item in inventory(data_dir):
        if item.kind == "source":
            if not sources:
                continue
            if source_keys and item.key not in source_keys:
                continue
        elif item.kind == "built" and not built:
            continue
        if item.exists:
            item.path.unlink()
            removed.append(item.path)
    return removed
