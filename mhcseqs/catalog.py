"""Prebuilt release catalog installer and fast cached in-memory allele index.

Two capabilities live here:

1. **Prebuilt release catalog installation** (:func:`install_catalog`,
   :func:`validate_catalog`): downloads version-matched ``mhc-full-seqs.csv``
   (and optionally ``mhc-seqs-raw.csv`` and build reports) published on GitHub
   releases into the standard ``mhcseqs`` data directory via ``datacache`` —
   turning fresh setup from a ~15-minute local build into a few-second
   download.
2. **Fast cached in-memory indexing** (:class:`AlleleCatalog`,
   :class:`CatalogEntry`, :func:`load_catalog`): loads ``mhc-full-seqs.csv``
   once per ``(path, mtime, size)`` into compact slotted records with O(1)
   exact, normalized, genus-bridged, and ``source_id`` lookup.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import tempfile
import threading
import urllib.error
from collections import OrderedDict
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING, Any, Iterable, Iterator, Mapping, Sequence

from .datafiles import (
    CATALOG_MANIFEST_FILENAME,
    FULL_SEQS_CSV,
    MERGE_REPORT,
    RAW_CSV,
    VALIDATION_REPORT,
    build_query_candidates,
    build_ranked_query_candidates,
    find_csv,
    resolve_data_dir,
    validate_csv_header,
)
from .mhc_protein_dataset import publication_lock
from .version import __version__

if TYPE_CHECKING:
    from .b2m import B2MRecord
    from .domain_types import AlleleRecord
    from .ectodomain import EctodomainRecord
    from .imgt import GrooveAlignment
    from .imgt_c_domain import CDomainAlignment, EctodomainAlignment

_INLINE_MUTATION_TOKEN_RE = re.compile(r"^[A-Za-z]\d+[A-Za-z]$")
# Tandem genomic alpha/beta Class II pairs in Carassius gibelio (GCF_023724105.1; PMID 41459947)
_CAGI_COGNATE_PARTNERS: dict[str, str] = {
    "DDA": "DDB",
    "DDB": "DDA",
    "DFA": "DFB",
    "DFB": "DFA",
    "DAA": "DAB",
    "DAB": "DAA",
    "DHA": "DHB",
    "DHB": "DHA",
}


CATALOG_DATASET_NAME = "catalog"
RELEASE_BASE_URL = "https://github.com/pirl-unc/mhcseqs/releases/download"

_READ_CHUNK_BYTES = 1 << 20
_MAX_CACHED_CATALOGS = 8
_REQUIRED_FULL_CSV_COLUMNS = frozenset({"two_field_allele", "sequence"})
_REQUIRED_RAW_CSV_COLUMNS = frozenset({"allele_normalized", "sequence"})

_CATALOG_CACHE_LOCK = threading.RLock()
_CATALOG_CACHE: OrderedDict[tuple[Path, int, int], AlleleCatalog] = OrderedDict()


class CatalogError(RuntimeError):
    """Failed catalog download, missing artifact, or corrupt cached catalog."""


class CatalogNotInstalledError(CatalogError):
    """The built/installed catalog CSV is not present on disk."""


@dataclass(frozen=True)
class CatalogPaths:
    """Paths to an installed or built ``mhcseqs`` catalog."""

    version: str | None
    sequences: Path
    raw: Path | None = None
    merge_report: Path | None = None
    validation_report: Path | None = None
    manifest: Path | None = None


def _normalize_release_version(version: str | None) -> str:
    raw = (__version__ if version is None else str(version)).strip()
    if raw.startswith(("v", "V")):
        raw = raw[1:].strip()
    if not raw:
        raise CatalogError("Catalog release version must be non-empty.")
    return raw


def _sha256_file(path: Path) -> tuple[int, str]:
    digest = hashlib.sha256()
    total = 0
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(_READ_CHUNK_BYTES), b""):
            total += len(chunk)
            digest.update(chunk)
    return total, digest.hexdigest()


def _parse_catalog_csv_header(
    header: Sequence[str] | None,
    path: Path,
    required_columns: frozenset[str] = frozenset(),
) -> dict[str, int]:
    try:
        return validate_csv_header(header, path=path, required_columns=required_columns)
    except ValueError as exc:
        raise CatalogError(str(exc)) from exc


def _validate_csv_header(path: Path, required_columns: frozenset[str]) -> None:
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle)
            header = next(reader, None)
    except OSError as exc:
        raise CatalogError(f"Cannot read CSV {path}: {exc}") from exc
    _parse_catalog_csv_header(header, path, required_columns=required_columns)


def _verify_file_metadata(path: Path, metadata: Mapping[str, Any]) -> None:
    if not path.is_file():
        raise CatalogError(f"Missing catalog file: {path}")
    actual_bytes, actual_sha = _sha256_file(path)
    expected_bytes = int(metadata["bytes"])
    if actual_bytes != expected_bytes:
        raise CatalogError(f"Wrong byte count for {path.name}: expected {expected_bytes}, found {actual_bytes}")
    expected_sha = str(metadata["sha256"])
    if actual_sha != expected_sha:
        raise CatalogError(f"SHA-256 mismatch for {path.name}: expected {expected_sha}, found {actual_sha}")


def _fetch_url(url: str, destination: Path) -> None:
    import datacache

    datacache.fetch_file(
        url,
        destination=destination,
        force=True,
        raw=True,
        timeout=300,
        show_progress=datacache.should_show_progress("auto"),
    )


def _is_not_found_error(exc: BaseException) -> bool:
    cur: BaseException | None = exc
    seen: set[int] = set()
    while cur is not None and id(cur) not in seen:
        seen.add(id(cur))
        if isinstance(cur, urllib.error.HTTPError) and cur.code == 404:
            return True
        if "404" in str(cur):
            return True
        cur = cur.__cause__ or cur.__context__
    return False


def _gunzip_file(src_gz: Path, dst_path: Path) -> None:
    with gzip.open(src_gz, "rb") as src, dst_path.open("wb") as dst:
        shutil.copyfileobj(src, dst, length=_READ_CHUNK_BYTES)


def build_catalog_manifest(
    output_dir: str | Path,
    version: str | None = None,
    *,
    compress: bool = True,
) -> Path:
    """Create ``mhc-catalog-manifest.json`` (and optional ``.csv.gz`` archives) for a release build.

    Used by the release workflow to attach integrity metadata and compressed
    archives alongside the uncompressed release CSVs.
    """
    out = Path(output_dir)
    resolved_version = _normalize_release_version(version)
    files_meta: dict[str, dict[str, Any]] = {}

    for filename in (FULL_SEQS_CSV, RAW_CSV, MERGE_REPORT, VALIDATION_REPORT):
        path = out / filename
        if not path.is_file():
            continue
        size, sha = _sha256_file(path)
        entry: dict[str, Any] = {
            "filename": filename,
            "bytes": size,
            "sha256": sha,
        }
        if compress and filename.endswith(".csv"):
            gz_name = f"{filename}.gz"
            gz_path = out / gz_name
            with path.open("rb") as src, gzip.open(gz_path, "wb", compresslevel=9) as dst:
                shutil.copyfileobj(src, dst, length=_READ_CHUNK_BYTES)
            gz_size, gz_sha = _sha256_file(gz_path)
            entry["gzip"] = {
                "filename": gz_name,
                "bytes": gz_size,
                "sha256": gz_sha,
            }
        files_meta[filename] = entry

    if FULL_SEQS_CSV not in files_meta:
        raise CatalogError(f"Cannot build catalog manifest: missing {out / FULL_SEQS_CSV}")

    manifest_payload = {
        "schema_version": 1,
        "dataset": CATALOG_DATASET_NAME,
        "version": resolved_version,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "files": files_meta,
    }
    manifest_path = out / CATALOG_MANIFEST_FILENAME
    manifest_path.write_text(json.dumps(manifest_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest_path


def _stage_asset(
    base_url: str,
    filename: str,
    *,
    meta: Mapping[str, Any] | None,
    required_columns: frozenset[str] | None,
    tmp_dir: Path,
) -> dict[str, Any]:
    staged = tmp_dir / filename
    gzip_meta = meta.get("gzip") if isinstance(meta, Mapping) else None
    if isinstance(gzip_meta, Mapping) and gzip_meta.get("filename"):
        gz_name = str(gzip_meta["filename"])
        staged_gz = tmp_dir / gz_name
        _fetch_url(f"{base_url}/{gz_name}", staged_gz)
        _verify_file_metadata(staged_gz, gzip_meta)
        _gunzip_file(staged_gz, staged)
        staged_gz.unlink(missing_ok=True)
    else:
        _fetch_url(f"{base_url}/{filename}", staged)

    if isinstance(meta, Mapping) and "bytes" in meta and "sha256" in meta:
        _verify_file_metadata(staged, meta)
    if required_columns is not None:
        _validate_csv_header(staged, required_columns)

    size, sha = _sha256_file(staged)
    return {"filename": filename, "bytes": size, "sha256": sha}


def _publish_catalog(dest: Path, staging: Path, replacements: list[str], removals: list[str]) -> None:
    """Publish verified files and the manifest last. Restore prior files if publication fails."""
    backup = staging / "previous"
    backup.mkdir()
    changed: list[str] = []
    names = [*removals, *replacements, CATALOG_MANIFEST_FILENAME]
    for name in names:
        if (dest / name).is_file():
            shutil.copy2(dest / name, backup / name)
    try:
        for name in names:
            target = dest / name
            if name in removals:
                target.unlink()
            else:
                os.replace(staging / name, target)
            changed.append(name)
    except BaseException:
        for name in reversed(changed):
            previous = backup / name
            if previous.is_file():
                os.replace(previous, dest / name)
            else:
                (dest / name).unlink()
        raise


def install_catalog(
    version: str | None = None,
    *,
    data_dir: str | Path | None = None,
    include_raw: bool = False,
    include_reports: bool = True,
    force: bool = False,
    base_url: str | None = None,
) -> CatalogPaths:
    """Download prebuilt catalog CSVs from a GitHub release into the mhcseqs cache.

    Parameters
    ----------
    version : str, optional
        Package release version to install (e.g. ``"2.15.0"`` or ``"v2.15.0"``).
        Defaults to the installed :data:`mhcseqs.__version__`.
    data_dir : str or Path, optional
        Target directory for ``mhc-full-seqs.csv`` and companion files.
        Defaults to :func:`mhcseqs.datafiles.resolve_data_dir`.
    include_raw : bool, optional
        Also download ``mhc-seqs-raw.csv``. Default: False.
    include_reports : bool, optional
        Also download ``mhc-merge-report.txt`` and
        ``mhc-validation-report.txt`` when available. Default: True.
    force : bool, optional
        Re-download and overwrite existing files even if already present.
    base_url : str, optional
        Override the release asset base URL (primarily for mirrors and tests).

    Returns
    -------
    CatalogPaths
        Paths to the installed catalog files.
    """
    import datacache

    resolved_version = _normalize_release_version(version)
    dest_dir = resolve_data_dir(data_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)

    release_url = base_url.rstrip("/") if base_url else f"{RELEASE_BASE_URL}/v{resolved_version}"
    lock_target = dest_dir / CATALOG_DATASET_NAME

    with publication_lock(lock_target):
        manifest_path = dest_dir / CATALOG_MANIFEST_FILENAME
        existing_manifest: dict[str, Any] | None = None
        if manifest_path.is_file():
            try:
                existing_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                existing_manifest = None

        columns = {
            FULL_SEQS_CSV: _REQUIRED_FULL_CSV_COLUMNS,
            RAW_CSV: _REQUIRED_RAW_CSV_COLUMNS,
            MERGE_REPORT: None,
            VALIDATION_REPORT: None,
        }
        same_release = existing_manifest is not None and existing_manifest.get("version") == resolved_version
        installed = existing_manifest.get("files", {}) if same_release else {}
        unavailable = set(existing_manifest.get("unavailable_reports", ())) if same_release and not force else set()
        requested = {FULL_SEQS_CSV, *installed}
        if include_raw:
            requested.add(RAW_CSV)
        if include_reports:
            requested.update((MERGE_REPORT, VALIDATION_REPORT))

        recorded_files = {}
        downloads = []
        removals = []
        for name in columns:
            target = dest_dir / name
            if name not in requested or name in unavailable:
                if target.is_file():
                    removals.append(name)
                continue
            if not force and name in installed:
                try:
                    _verify_file_metadata(target, installed[name])
                    recorded_files[name] = installed[name]
                    continue
                except CatalogError:
                    pass  # Stage a verified replacement for this file.
            downloads.append(name)

        if not downloads and not removals:
            return _catalog_paths(dest_dir, resolved_version)

        with tempfile.TemporaryDirectory(prefix=".catalog-install-", dir=dest_dir) as scratch:
            tmp_root = Path(scratch)
            remote_manifest: dict[str, Any] | None = None
            staged_manifest = tmp_root / CATALOG_MANIFEST_FILENAME
            if downloads:
                try:
                    _fetch_url(f"{release_url}/{CATALOG_MANIFEST_FILENAME}", staged_manifest)
                    remote_manifest = json.loads(staged_manifest.read_text(encoding="utf-8"))
                except datacache.OfflineError:
                    raise
                except Exception as exc:
                    if not _is_not_found_error(exc):
                        raise CatalogError(f"Failed to fetch catalog manifest from {release_url}: {exc}") from exc

            remote_files = remote_manifest.get("files", {}) if remote_manifest is not None else {}
            replacements = []
            for filename in downloads:
                optional_report = filename in (MERGE_REPORT, VALIDATION_REPORT)
                if remote_manifest is None or filename in remote_files or not optional_report:
                    try:
                        recorded_files[filename] = _stage_asset(
                            release_url,
                            filename,
                            meta=remote_files.get(filename),
                            required_columns=columns[filename],
                            tmp_dir=tmp_root,
                        )
                    except (datacache.OfflineError, CatalogError):
                        raise
                    except Exception as exc:
                        if remote_manifest is not None or not optional_report or not _is_not_found_error(exc):
                            raise CatalogError(f"Failed to install {filename} for mhcseqs v{resolved_version} from {release_url}: {exc}") from exc
                    else:
                        replacements.append(filename)
                        continue
                # The manifest omits this report, or a legacy release returned 404.
                unavailable.add(filename)
                if (dest_dir / filename).is_file():
                    removals.append(filename)

            local_manifest = {
                "schema_version": 1,
                "dataset": CATALOG_DATASET_NAME,
                "version": resolved_version,
                "source_url": release_url,
                "installed_at": datetime.now(timezone.utc).isoformat(),
                "files": recorded_files,
                "unavailable_reports": sorted(unavailable),
            }
            staged_manifest.write_text(json.dumps(local_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            _publish_catalog(dest_dir, tmp_root, replacements, removals)
        return _catalog_paths(dest_dir, resolved_version)


def _catalog_paths(parent: Path, version: str | None) -> CatalogPaths:
    def present(name: str) -> Path | None:
        path = parent / name
        return path if path.is_file() else None

    return CatalogPaths(
        version=version,
        sequences=parent / FULL_SEQS_CSV,
        raw=present(RAW_CSV),
        merge_report=present(MERGE_REPORT),
        validation_report=present(VALIDATION_REPORT),
        manifest=present(CATALOG_MANIFEST_FILENAME),
    )


def validate_catalog(
    *,
    data_dir: str | Path | None = None,
    search_dir: str | Path | None = None,
) -> CatalogPaths:
    """Validate an installed or locally built catalog offline and return its paths."""
    try:
        full_path = find_csv(FULL_SEQS_CSV, search_dir=search_dir, data_dir=data_dir).resolve()
    except FileNotFoundError as exc:
        try:
            manifest = find_csv(CATALOG_MANIFEST_FILENAME, search_dir=search_dir, data_dir=data_dir)
        except FileNotFoundError:
            raise CatalogNotInstalledError("Catalog is not installed. Run 'mhcseqs data install catalog' or 'mhcseqs build' first.") from exc
        raise CatalogError(f"Missing catalog file: {manifest.parent / FULL_SEQS_CSV}") from exc

    parent = full_path.parent
    manifest_path = parent / CATALOG_MANIFEST_FILENAME
    version: str | None = None

    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise CatalogError(f"Invalid catalog manifest {manifest_path}: {exc}") from exc
        version = str(manifest.get("version")) if manifest.get("version") else None
        files_meta = manifest.get("files", {})
        if FULL_SEQS_CSV not in files_meta:
            raise CatalogError(f"Catalog manifest is missing metadata for {FULL_SEQS_CSV}")
        for fname, fmeta in files_meta.items():
            _verify_file_metadata(parent / fname, fmeta)
        for name in (RAW_CSV, MERGE_REPORT, VALIDATION_REPORT):
            if name not in files_meta and (parent / name).is_file():
                raise CatalogError(f"Catalog file is present but absent from the installed manifest: {name}")
    else:
        _validate_csv_header(full_path, _REQUIRED_FULL_CSV_COLUMNS)

    return _catalog_paths(parent, version)


# ---------------------------------------------------------------------------
# Fast cached in-memory catalog
# ---------------------------------------------------------------------------


def _parse_int(value: str) -> int:
    if not value:
        return 0
    try:
        return int(value)
    except ValueError:
        return 0


def _parse_bool(value: str) -> bool:
    return value.strip().lower() == "true" if value else False


@dataclass(frozen=True, slots=True)
class CatalogEntry:
    """Compact, typed record for one row of ``mhc-full-seqs.csv``."""

    two_field_allele: str
    representative_allele: str = ""
    protein_seq_selection: str = ""
    gene: str = ""
    mhc_class: str = ""
    chain: str = ""
    species: str = ""
    species_category: str = ""
    species_prefix: str = ""
    source: str = ""
    source_id: str = ""
    seq_len: int = 0
    sequence: str = ""
    mature_start: int = 0
    mature_sequence: str = ""
    groove1: str = ""
    groove2: str = ""
    groove_seq: str = ""
    groove1_len: int = 0
    groove2_len: int = 0
    ig_domain: str = ""
    ig_domain_len: int = 0
    tail: str = ""
    tail_len: int = 0
    domain_architecture: str = ""
    domain_spans: str = ""
    groove_status: str = ""
    groove_flags: tuple[str, ...] = ()
    anchor_type: str = ""
    is_null: bool = False
    is_questionable: bool = False
    is_pseudogene: bool = False
    is_functional: bool = False
    source_status_release: str = ""
    source_status: str = ""
    source_uniparc_id: str = ""
    source_successor: str = ""
    source_sequence_match: str = ""
    source_successor_sequence_match: str = ""
    source_is_fragment: str = ""
    source_signal_evidence: str = ""
    source_signal_evidence_source: str = ""
    allele_raw: str = ""
    allele_normalized: str = ""
    registry_id: str = ""
    nucleotide_id: str = ""

    @property
    def allele(self) -> str:
        """Primary canonical allele identifier."""
        return self.two_field_allele or self.representative_allele

    @property
    def is_complete_groove(self) -> bool:
        """Whether all expected groove domains cover both IMGT boundaries.

        The parser can return "ok" for an alignable fragment. Internal
        deletions are allowed, but terminal truncation and unknown residues
        are not complete coverage.
        """
        if self.groove_status != "ok":
            return False
        if self.mhc_class == "I":
            if not self.groove1 or not self.groove2:
                return False
            indices = (0, 1)
        elif self.mhc_class == "II" and self.chain in ("alpha", "beta"):
            indices = (0,) if self.chain == "alpha" else (1,)
        else:
            return False
        alignment = self.align_imgt()
        domains = (alignment.alpha1, alignment.alpha2)
        for index in indices:
            domain = domains[index]
            if domain is None or not domain.query_seq or domain.is_truncated or "X" in domain.query_seq:
                return False
        return True

    def to_dict(self) -> dict[str, str]:
        """Serialize back to the ``mhc-full-seqs.csv`` string-dict schema.

        Preserves optional ``allele_raw`` and ``allele_normalized`` provenance
        aliases when populated on the entry.
        """
        out = {
            "two_field_allele": self.two_field_allele,
            "representative_allele": self.representative_allele,
            "protein_seq_selection": self.protein_seq_selection,
            "gene": self.gene,
            "mhc_class": self.mhc_class,
            "chain": self.chain,
            "species": self.species,
            "species_category": self.species_category,
            "species_prefix": self.species_prefix,
            "source": self.source,
            "source_id": self.source_id,
            "registry_id": self.registry_id,
            "nucleotide_id": self.nucleotide_id,
            "source_status_release": self.source_status_release,
            "source_status": self.source_status,
            "source_uniparc_id": self.source_uniparc_id,
            "source_successor": self.source_successor,
            "source_sequence_match": self.source_sequence_match,
            "source_successor_sequence_match": self.source_successor_sequence_match,
            "source_is_fragment": self.source_is_fragment,
            "source_signal_evidence": self.source_signal_evidence,
            "source_signal_evidence_source": self.source_signal_evidence_source,
            "seq_len": str(self.seq_len),
            "sequence": self.sequence,
            "mature_start": str(self.mature_start),
            "mature_sequence": self.mature_sequence,
            "groove1": self.groove1,
            "groove2": self.groove2,
            "groove_seq": self.groove_seq,
            "groove1_len": str(self.groove1_len),
            "groove2_len": str(self.groove2_len),
            "ig_domain": self.ig_domain,
            "ig_domain_len": str(self.ig_domain_len),
            "tail": self.tail,
            "tail_len": str(self.tail_len),
            "domain_architecture": self.domain_architecture,
            "domain_spans": self.domain_spans,
            "groove_status": self.groove_status,
            "groove_flags": ",".join(self.groove_flags),
            "anchor_type": self.anchor_type,
            "is_null": str(self.is_null),
            "is_questionable": str(self.is_questionable),
            "is_pseudogene": str(self.is_pseudogene),
            "is_functional": str(self.is_functional),
        }
        if self.allele_raw:
            out["allele_raw"] = self.allele_raw
        if self.allele_normalized:
            out["allele_normalized"] = self.allele_normalized
        return out

    def as_allele_record(self, *, mutations: str | Sequence[object] = ()) -> AlleleRecord:
        """Run :func:`mhcseqs.decompose_domains` on this entry (with optional mutations)."""
        from .domain_parsing import decompose_domains

        result = decompose_domains(
            self.sequence,
            mhc_class=self.mhc_class,
            chain=self.chain,
            allele=self.two_field_allele,
            gene=self.gene,
            species=self.species,
            mutations=mutations,
        )
        final_seq = result.sequence if result.mutations and result.sequence else self.sequence
        return replace(
            result,
            full_allele=self.representative_allele,
            species=self.species,
            species_category=self.species_category,
            species_prefix=self.species_prefix,
            source=self.source,
            source_id=self.source_id,
            sequence=final_seq,
            seq_len=len(final_seq),
        )

    def align_imgt(self) -> GrooveAlignment:
        """Align this entry's binding groove onto the IMGT G-DOMAIN & pan-class frames."""
        from .imgt import align_groove_to_imgt

        return align_groove_to_imgt(self.groove1, self.groove2, mhc_class=self.mhc_class)

    def align_stalk(self) -> CDomainAlignment | None:
        """Align this entry's membrane-proximal Ig-like domain onto the 100-slot IMGT C-DOMAIN frame.

        Infers ``B2M`` (B2M rows), ``C-ALPHA3`` (Class I heavy chain),
        ``C-ALPHA2`` (Class II alpha), or ``C-BETA2`` (Class II beta) from
        ``mhc_class``, ``chain``, and ``gene``. Returns ``None`` when no stalk
        sequence is available or the entry is not a canonical MHC C1-set stalk.
        """
        from .imgt_c_domain import align_c_domain_to_imgt

        cls = self.mhc_class.strip().upper()
        ch = self.chain.strip().lower()
        gene = self.gene.strip().upper()
        if ch == "b2m" or gene in ("B2M", "BETA-2-MICROGLOBULIN"):
            seq = self.mature_sequence or self.ig_domain or self.sequence
            return align_c_domain_to_imgt(seq, "B2M") if seq else None
        if not self.ig_domain:
            return None
        if cls == "I":
            return align_c_domain_to_imgt(self.ig_domain, "C-ALPHA3")
        if cls == "II" and ch == "alpha":
            return align_c_domain_to_imgt(self.ig_domain, "C-ALPHA2")
        if cls == "II" and ch == "beta":
            return align_c_domain_to_imgt(self.ig_domain, "C-BETA2")
        return None

    def with_mutations(self, mutations: str | Sequence[object]) -> CatalogEntry:
        """Return a copy of this entry with mature-numbered mutations applied and validated."""
        if not mutations:
            return self
        rec = self.as_allele_record(mutations=mutations)
        return replace(
            self,
            sequence=rec.sequence,
            seq_len=len(rec.sequence),
            mature_start=rec.mature_start,
            mature_sequence=rec.mature_sequence,
            groove1=rec.groove1,
            groove2=rec.groove2,
            groove_seq=rec.groove_seq,
            groove1_len=rec.groove1_len,
            groove2_len=rec.groove2_len,
            ig_domain=rec.ig_domain,
            ig_domain_len=rec.ig_domain_len,
            tail=rec.tail,
            tail_len=rec.tail_len,
        )


def _entry_from_mapping(row: Mapping[str, Any]) -> CatalogEntry:
    def _s(key: str) -> str:
        val = row.get(key)
        if val is None or (isinstance(val, float) and math.isnan(val)):
            return ""
        return str(val).strip()

    seq = _s("sequence")
    flags_raw = _s("groove_flags")
    flags = tuple(tok.strip() for tok in flags_raw.split(",") if tok.strip()) if flags_raw else ()
    seq_len_raw = _s("seq_len")
    g1 = _s("groove1")
    g2 = _s("groove2")
    ig = _s("ig_domain")
    tail = _s("tail")
    return CatalogEntry(
        two_field_allele=_s("two_field_allele"),
        representative_allele=_s("representative_allele"),
        protein_seq_selection=_s("protein_seq_selection"),
        gene=_s("gene"),
        mhc_class=_s("mhc_class"),
        chain=_s("chain"),
        species=_s("species"),
        species_category=_s("species_category"),
        species_prefix=_s("species_prefix"),
        source=_s("source"),
        source_id=_s("source_id"),
        registry_id=_s("registry_id"),
        nucleotide_id=_s("nucleotide_id"),
        source_status_release=_s("source_status_release"),
        source_status=_s("source_status"),
        source_uniparc_id=_s("source_uniparc_id"),
        source_successor=_s("source_successor"),
        source_sequence_match=_s("source_sequence_match"),
        source_successor_sequence_match=_s("source_successor_sequence_match"),
        source_is_fragment=_s("source_is_fragment"),
        source_signal_evidence=_s("source_signal_evidence"),
        source_signal_evidence_source=_s("source_signal_evidence_source"),
        seq_len=_parse_int(seq_len_raw) if seq_len_raw else len(seq),
        sequence=seq,
        mature_start=_parse_int(_s("mature_start")),
        mature_sequence=_s("mature_sequence"),
        groove1=g1,
        groove2=g2,
        groove_seq=_s("groove_seq"),
        groove1_len=_parse_int(_s("groove1_len")) if _s("groove1_len") else len(g1),
        groove2_len=_parse_int(_s("groove2_len")) if _s("groove2_len") else len(g2),
        ig_domain=ig,
        ig_domain_len=_parse_int(_s("ig_domain_len")) if _s("ig_domain_len") else len(ig),
        tail=tail,
        tail_len=_parse_int(_s("tail_len")) if _s("tail_len") else len(tail),
        domain_architecture=_s("domain_architecture"),
        domain_spans=_s("domain_spans"),
        groove_status=_s("groove_status"),
        groove_flags=flags,
        anchor_type=_s("anchor_type"),
        is_null=_parse_bool(_s("is_null")),
        is_questionable=_parse_bool(_s("is_questionable")),
        is_pseudogene=_parse_bool(_s("is_pseudogene")),
        is_functional=_parse_bool(_s("is_functional")),
        allele_raw=_s("allele_raw"),
        allele_normalized=_s("allele_normalized"),
    )


class AlleleCatalog:
    """In-memory indexed view of ``mhc-full-seqs.csv`` with O(1) allele lookup.

    Supports exact canonical keys, case-insensitive short aliases (``HLA-A*02:01``,
    ``A0201``, ``H2-Kb``), genus/species bridging (``FLA-E*003:01`` <->
    ``FelisCatus-E*003:01``), ``AccessionedAllele`` identifiers
    (``Saha-DAB*uniprot:B3F369``), and bare ``source_id`` database accessions
    (``B3F369``, ``P01898``).
    """

    def __init__(
        self,
        entries: Sequence[CatalogEntry],
        *,
        path: Path | None = None,
        extra_lookup_tokens: Mapping[int, tuple[str, ...]] | None = None,
    ) -> None:
        self._entries: tuple[CatalogEntry, ...] = tuple(entries)
        self.path: Path | None = path

        # Map casefolded lookup keys -> CSV-ordered row indices.
        key_index: dict[str, list[int]] = {}
        primary_index: dict[str, int] = {}

        for idx, entry in enumerate(self._entries):
            seen_for_row: set[str] = set()
            tfa_key = entry.two_field_allele.casefold()
            if tfa_key:
                primary_index.setdefault(tfa_key, idx)
            raw_tokens: list[str] = [
                entry.two_field_allele,
                entry.representative_allele,
                entry.source_id,
                entry.registry_id,
                entry.nucleotide_id,
                entry.allele_normalized,
                entry.allele_raw,
            ]
            # Bridge gene-less AccessionedAllele formats across mhcgnomes versions:
            # - mhcgnomes >= 3.95.0: "<Species>-classI*<db>:<acc>" -> "<Species>-<db>:<acc>"
            # - legacy pre-v2.18.0:  "<Species>*<db>:<acc> [class I|II]" -> "<Species>-<db>:<acc>"
            tfa = entry.two_field_allele
            if "*" in tfa and ":" in tfa:
                left, right = tfa.split("*", 1)
                if left and ":" in right:
                    db_acc = right.split()[0]
                    if "-" not in left:
                        raw_tokens.append(f"{left}-{db_acc}")
                    else:
                        sp_part, maybe_cls = left.rsplit("-", 1)
                        if sp_part and maybe_cls.casefold() in ("classi", "classii"):
                            raw_tokens.append(f"{sp_part}-{db_acc}")
            # Index mhcgnomes-canonicalized aliases for curated short-prefix mouse H2 / rat RT1
            # rows (e.g. "H2-Ab1*b" -> "h2-ab*b", "H2-Eb1*k" -> "h2-eb*k") so Class II heterodimer
            # queries like "H2-IAb" and "H2-IEk" resolve in O(1) time.
            if tfa.startswith(("H2-", "RT1-", "Rano-")) and "*uniprot:" not in tfa and "-uniprot:" not in tfa:
                raw_tokens.extend(build_query_candidates(tfa))
            if extra_lookup_tokens and idx in extra_lookup_tokens:
                raw_tokens.extend(extra_lookup_tokens[idx])
            for token in raw_tokens:
                if not token:
                    continue
                k = token.casefold()
                if k in seen_for_row:
                    continue
                seen_for_row.add(k)
                bucket = key_index.get(k)
                if bucket is None:
                    key_index[k] = [idx]
                else:
                    bucket.append(idx)

        self._primary_index: dict[str, int] = primary_index
        self._key_index: dict[str, tuple[int, ...]] = {k: tuple(v) for k, v in key_index.items()}
        self._stalk_consensus_index: tuple[dict[tuple[str, str, str, str], str], dict[tuple[str, str, str], str]] | None = None

    def __len__(self) -> int:
        return len(self._entries)

    def __str__(self) -> str:
        if self.path is not None:
            return f"AlleleCatalog(num_entries={len(self._entries)}, path={str(self.path)!r})"
        return f"AlleleCatalog(num_entries={len(self._entries)})"

    def __repr__(self) -> str:
        return str(self)

    def __iter__(self) -> Iterator[CatalogEntry]:
        return iter(self._entries)

    def __contains__(self, allele: object) -> bool:
        if not isinstance(allele, str):
            return False
        return self.get(allele) is not None

    @property
    def entries(self) -> tuple[CatalogEntry, ...]:
        """All catalog entries in file order."""
        return self._entries

    @classmethod
    def from_rows(
        cls,
        rows: Iterable[Mapping[str, Any]],
        *,
        path: Path | None = None,
    ) -> AlleleCatalog:
        """Build an :class:`AlleleCatalog` from an iterable of row dicts."""
        entries = [_entry_from_mapping(row) for row in rows]
        return cls(entries, path=path)

    @classmethod
    def from_csv(cls, path: str | Path) -> AlleleCatalog:
        """Load an :class:`AlleleCatalog` directly from ``mhc-full-seqs.csv``."""
        csv_path = Path(path)
        entries: list[CatalogEntry] = []

        with csv_path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle)
            header = next(reader, None)
            if not header:
                return cls((), path=csv_path)

            col = _parse_catalog_csv_header(header, csv_path)
            i_tfa = col.get("two_field_allele", -1)
            i_rep = col.get("representative_allele", -1)
            i_sel = col.get("protein_seq_selection", -1)
            i_gene = col.get("gene", -1)
            i_cls = col.get("mhc_class", -1)
            i_ch = col.get("chain", -1)
            i_sp = col.get("species", -1)
            i_spcat = col.get("species_category", -1)
            i_sppref = col.get("species_prefix", -1)
            i_src = col.get("source", -1)
            i_srcid = col.get("source_id", -1)
            i_registry_id = col.get("registry_id", -1)
            i_nucleotide_id = col.get("nucleotide_id", -1)
            i_source_status_release = col.get("source_status_release", -1)
            i_source_status = col.get("source_status", -1)
            i_source_uniparc_id = col.get("source_uniparc_id", -1)
            i_source_successor = col.get("source_successor", -1)
            i_source_sequence_match = col.get("source_sequence_match", -1)
            i_source_successor_sequence_match = col.get("source_successor_sequence_match", -1)
            i_source_is_fragment = col.get("source_is_fragment", -1)
            i_source_signal_evidence = col.get("source_signal_evidence", -1)
            i_source_signal_evidence_source = col.get("source_signal_evidence_source", -1)
            i_slen = col.get("seq_len", -1)
            i_seq = col.get("sequence", -1)
            i_ms = col.get("mature_start", -1)
            i_mseq = col.get("mature_sequence", -1)
            i_g1 = col.get("groove1", -1)
            i_g2 = col.get("groove2", -1)
            i_gseq = col.get("groove_seq", -1)
            i_g1l = col.get("groove1_len", -1)
            i_g2l = col.get("groove2_len", -1)
            i_ig = col.get("ig_domain", -1)
            i_igl = col.get("ig_domain_len", -1)
            i_tail = col.get("tail", -1)
            i_taill = col.get("tail_len", -1)
            i_arch = col.get("domain_architecture", -1)
            i_spans = col.get("domain_spans", -1)
            i_gstat = col.get("groove_status", -1)
            i_gflg = col.get("groove_flags", -1)
            i_anch = col.get("anchor_type", -1)
            i_null = col.get("is_null", -1)
            i_quest = col.get("is_questionable", -1)
            i_pseudo = col.get("is_pseudogene", -1)
            i_func = col.get("is_functional", -1)
            i_anorm = col.get("allele_normalized", -1)
            i_araw = col.get("allele_raw", -1)

            append = entries.append
            for idx, row in enumerate(reader):
                n = len(row)

                def _get(pos: int) -> str:
                    return row[pos].strip() if 0 <= pos < n else ""

                seq = _get(i_seq)
                g1 = _get(i_g1)
                g2 = _get(i_g2)
                ig = _get(i_ig)
                tail = _get(i_tail)
                slen_s = _get(i_slen)
                g1l_s = _get(i_g1l)
                g2l_s = _get(i_g2l)
                igl_s = _get(i_igl)
                taill_s = _get(i_taill)
                flags_s = _get(i_gflg)
                flags = tuple(tok.strip() for tok in flags_s.split(",") if tok.strip()) if flags_s else ()

                append(
                    CatalogEntry(
                        two_field_allele=_get(i_tfa),
                        representative_allele=_get(i_rep),
                        protein_seq_selection=_get(i_sel),
                        gene=_get(i_gene),
                        mhc_class=_get(i_cls),
                        chain=_get(i_ch),
                        species=_get(i_sp),
                        species_category=_get(i_spcat),
                        species_prefix=_get(i_sppref),
                        source=_get(i_src),
                        source_id=_get(i_srcid),
                        registry_id=_get(i_registry_id),
                        nucleotide_id=_get(i_nucleotide_id),
                        source_status_release=_get(i_source_status_release),
                        source_status=_get(i_source_status),
                        source_uniparc_id=_get(i_source_uniparc_id),
                        source_successor=_get(i_source_successor),
                        source_sequence_match=_get(i_source_sequence_match),
                        source_successor_sequence_match=_get(i_source_successor_sequence_match),
                        source_is_fragment=_get(i_source_is_fragment),
                        source_signal_evidence=_get(i_source_signal_evidence),
                        source_signal_evidence_source=_get(i_source_signal_evidence_source),
                        seq_len=_parse_int(slen_s) if slen_s else len(seq),
                        sequence=seq,
                        mature_start=_parse_int(_get(i_ms)),
                        mature_sequence=_get(i_mseq),
                        groove1=g1,
                        groove2=g2,
                        groove_seq=_get(i_gseq),
                        groove1_len=_parse_int(g1l_s) if g1l_s else len(g1),
                        groove2_len=_parse_int(g2l_s) if g2l_s else len(g2),
                        ig_domain=ig,
                        ig_domain_len=_parse_int(igl_s) if igl_s else len(ig),
                        tail=tail,
                        tail_len=_parse_int(taill_s) if taill_s else len(tail),
                        domain_architecture=_get(i_arch),
                        domain_spans=_get(i_spans),
                        groove_status=_get(i_gstat),
                        groove_flags=flags,
                        anchor_type=_get(i_anch),
                        is_null=_parse_bool(_get(i_null)),
                        is_questionable=_parse_bool(_get(i_quest)),
                        is_pseudogene=_parse_bool(_get(i_pseudo)),
                        is_functional=_parse_bool(_get(i_func)),
                        allele_raw=_get(i_araw),
                        allele_normalized=_get(i_anorm),
                    )
                )

        return cls(entries, path=csv_path)

    def _matching_indices(self, query: str) -> list[int]:
        token = (query or "").strip()
        if not token:
            return []
        exact_candidates, fallback_candidates = build_ranked_query_candidates(token)
        key_index = self._key_index
        exact_matched: set[int] = set()
        for cand in exact_candidates:
            hits = key_index.get(cand)
            if hits:
                exact_matched.update(hits)
        if exact_matched:
            return sorted(exact_matched)
        fallback_matched: set[int] = set()
        for cand in fallback_candidates:
            hits = key_index.get(cand)
            if hits:
                fallback_matched.update(hits)
        return sorted(fallback_matched)

    def get(self, allele: str) -> CatalogEntry | None:
        """Return the first matching :class:`CatalogEntry` in O(1) time, or ``None``.

        If *allele* carries inline ``mhcgnomes`` mutations (e.g.
        ``"HLA-DRB1*01:01 C30S mutant"``), the wild-type entry is resolved and
        returned with mutations applied via :meth:`CatalogEntry.with_mutations`.
        """
        token = (allele or "").strip()
        if not token:
            return None
        key = token.casefold()
        # Ultra-fast exact canonical match without invoking mhcgnomes.
        primary_idx = self._primary_index.get(key)
        if primary_idx is not None:
            return self._entries[primary_idx]
        indices = self._matching_indices(token)
        if indices:
            return self._entries[indices[0]]
        base_query, inline_muts = self._split_inline_mutations(token)
        if inline_muts and base_query != token:
            base_entry = self.get(base_query)
            if base_entry is not None:
                return base_entry.with_mutations(inline_muts)
        return None

    def get_all(self, allele: str) -> list[CatalogEntry]:
        """Return all matching :class:`CatalogEntry` rows in CSV order."""
        return [self._entries[idx] for idx in self._matching_indices(allele)]

    @staticmethod
    def _split_inline_mutations(query: str) -> tuple[str, tuple[object, ...]]:
        """Extract mhcgnomes inline mutations (e.g. ``'HLA-DRB1*01:01 C30S mutant'`` or ``'HLA-B*08:01 E76C'``)."""
        import mhcgnomes

        token = (query or "").strip()
        if not token:
            return "", ()
        parsed = mhcgnomes.parse(token, raise_on_error=False)
        muts = tuple(getattr(parsed, "mutations", ()) or ()) if parsed is not None else ()
        if muts and hasattr(parsed, "copy"):
            return str(parsed.copy(mutations=()).to_string()), muts
        # Also accept bare trailing mutation specs like "HLA-B*08:01 E76C" or "HLA-A*02:01 K66A D77S"
        # by delegating to mhcgnomes with the "mutant" keyword.
        if " " in token and not token.casefold().endswith("mutant"):
            parts = token.split()
            if len(parts) >= 2 and _INLINE_MUTATION_TOKEN_RE.match(parts[-1]):
                parsed_mut = mhcgnomes.parse(f"{token} mutant", raise_on_error=False)
                muts = tuple(getattr(parsed_mut, "mutations", ()) or ()) if parsed_mut is not None else ()
                if muts and hasattr(parsed_mut, "copy"):
                    return str(parsed_mut.copy(mutations=()).to_string()), muts
        return token, ()

    def lookup(
        self,
        allele: str,
        *,
        mutations: str | Sequence[object] = (),
    ) -> AlleleRecord:
        """Look up *allele* and return a fully decomposed :class:`AlleleRecord`.

        Supports both explicit ``mutations=...`` and inline ``mhcgnomes``
        mutant strings (e.g. ``"HLA-A*02:01 K66A mutant"``).
        """
        token = (allele or "").strip()
        base_query, inline_muts = self._split_inline_mutations(token)
        entry = self.get(base_query)
        if entry is None:
            import mhcgnomes

            parsed = mhcgnomes.parse(token, raise_on_error=False)
            if isinstance(parsed, mhcgnomes.Pair):
                raise KeyError(
                    f"Allele {token!r} is an MHC Class II Pair; use catalog.resolve_pair({token!r}) or catalog.pan_class_features({token!r})."
                )
            loc = f" in {self.path}" if self.path is not None else ""
            raise KeyError(f"Allele {token!r} not found{loc}")

        explicit_muts: tuple[object, ...] = (mutations,) if isinstance(mutations, str) else tuple(mutations or ())
        combined_muts = inline_muts + explicit_muts
        return entry.as_allele_record(mutations=combined_muts)

    def lookup_many(
        self,
        alleles: Iterable[str],
        *,
        missing: str = "omit",
    ) -> dict[str, CatalogEntry | None]:
        """Resolve a batch of allele queries into ``{query: CatalogEntry}``.

        Parameters
        ----------
        alleles : iterable of str
            Allele names, aliases, ``AccessionedAllele`` identifiers, or
            database accessions.
        missing : {"omit", "none", "raise"}, optional
            How to handle unresolved queries:
            - ``"omit"`` (default): omit missing alleles from the returned dict.
            - ``"none"``: include missing alleles mapped to ``None``.
            - ``"raise"``: raise :class:`KeyError` listing the missing alleles.
        """
        if missing not in ("omit", "none", "raise"):
            raise ValueError(f"Unsupported missing policy: {missing!r}. Expected 'omit', 'none', or 'raise'.")
        resolved: dict[str, CatalogEntry | None] = {}
        missing_keys: list[str] = []
        for raw in alleles:
            query = str(raw or "").strip()
            if not query:
                continue
            if query in resolved:
                continue
            hit = self.get(query)
            if hit is not None:
                resolved[query] = hit
            elif missing == "none":
                resolved[query] = None
            elif missing == "raise":
                missing_keys.append(query)
        if missing_keys:
            raise KeyError(f"Alleles not found in catalog: {missing_keys[:10]!r} ({len(missing_keys)} missing)")
        return resolved

    def filter(
        self,
        *,
        mhc_class: str | None = None,
        chain: str | None = None,
        species: str | None = None,
        species_category: str | None = None,
        source: str | None = None,
        gene: str | None = None,
        functional_only: bool = False,
        complete_only: bool = False,
    ) -> list[CatalogEntry]:
        """Filter catalog entries by metadata and groove quality flags."""
        mc_norm = mhc_class.strip().upper() if mhc_class else None
        chain_norm = chain.strip().lower() if chain else None
        sp_norm = species.strip().casefold() if species else None
        cat_norm = species_category.strip().casefold() if species_category else None
        src_norm = source.strip().casefold() if source else None
        gene_norm = gene.strip().casefold() if gene else None

        out: list[CatalogEntry] = []
        for entry in self._entries:
            if mc_norm is not None and entry.mhc_class.upper() != mc_norm:
                continue
            if chain_norm is not None and entry.chain.lower() != chain_norm:
                continue
            if sp_norm is not None and entry.species.casefold() != sp_norm:
                continue
            if cat_norm is not None and entry.species_category.casefold() != cat_norm:
                continue
            if src_norm is not None and entry.source.casefold() != src_norm:
                continue
            if gene_norm is not None and entry.gene.casefold() != gene_norm:
                continue
            if functional_only and not entry.is_functional:
                continue
            if complete_only and not entry.is_complete_groove:
                continue
            out.append(entry)
        return out

    def to_dicts(self) -> list[dict[str, str]]:
        """Return all entries as ``mhc-full-seqs.csv`` row dicts.

        When any entry retains ``allele_raw`` or ``allele_normalized`` lookup
        aliases, those keys are included uniformly across all exported dicts so
        rebuilding via :meth:`from_rows` or :meth:`to_dataframe` preserves them.
        """
        has_raw = any(entry.allele_raw for entry in self._entries)
        has_norm = any(entry.allele_normalized for entry in self._entries)
        rows: list[dict[str, str]] = []
        for entry in self._entries:
            row = entry.to_dict()
            if has_raw and "allele_raw" not in row:
                row["allele_raw"] = ""
            if has_norm and "allele_normalized" not in row:
                row["allele_normalized"] = ""
            rows.append(row)
        return rows

    def to_dataframe(self):
        """Return all entries as a :class:`pandas.DataFrame`."""
        import pandas as pd

        return pd.DataFrame(self.to_dicts())

    @staticmethod
    def _bare_gene_name(entry: CatalogEntry) -> str:
        """Return uppercase gene symbol stripped of any species prefix."""
        gene = (entry.gene or "").strip()
        if not gene or gene.startswith("~"):
            return ""
        prefix = (entry.species_prefix or "").strip()
        if prefix and gene.casefold().startswith(f"{prefix.casefold()}-"):
            gene = gene[len(prefix) + 1 :]
        elif "-" in gene:
            left, right = gene.split("-", 1)
            # Keep hyphenated avian B-LA / B-LB / B-LBI gene symbols intact,
            # while stripping species-prefixed tokens like "Gaga-BLB1" or "HLA-DRB1".
            if left.upper() != "B":
                gene = right
        return gene.strip().upper()

    @classmethod
    def _default_monomorphic_alpha_gene(cls, entry: CatalogEntry) -> str | None:
        """Return the monomorphic Class II alpha family for *entry*, if any."""
        gene = cls._bare_gene_name(entry)
        if gene.startswith("DRB"):
            return "DRA"
        if gene.startswith(("BLB", "B-LB")):
            return "BLA"
        return None

    def _find_default_monomorphic_alpha(self, beta_entry: CatalogEntry) -> CatalogEntry | None:
        """Locate the canonical monomorphic alpha entry (``DRA`` for ``DRB``, ``BLA`` for avian ``BLB``)."""
        alpha_family = self._default_monomorphic_alpha_gene(beta_entry)
        if alpha_family is None:
            return None
        prefix = (beta_entry.species_prefix or "").strip()
        species_cf = (beta_entry.species or "").strip().casefold()
        if not prefix and not species_cf:
            return None

        if alpha_family == "DRA":
            candidates = (f"{prefix}-DRA*01:01", f"{prefix}-DRA*01:02", f"{prefix}-DRA") if prefix else ()
            gene_matches = ("DRA", "DRA1")
        else:
            candidates = (f"{prefix}-BLA", f"{prefix}-BLA*01:01") if prefix else ()
            gene_matches = ("BLA", "BLA1", "B-LA")

        for candidate in candidates:
            hit = self.get(candidate)
            if hit is not None and hit.mhc_class == "II" and hit.chain == "alpha" and hit.groove1:
                return hit

        # Fall back to any matching alpha entry for this species, preferring complete grooves.
        prefix_cf = prefix.casefold()
        fallback: CatalogEntry | None = None
        for entry in self._entries:
            same_species = (prefix_cf and entry.species_prefix.casefold() == prefix_cf) or (species_cf and entry.species.casefold() == species_cf)
            if same_species and entry.mhc_class == "II" and entry.chain == "alpha" and self._bare_gene_name(entry) in gene_matches and entry.groove1:
                if entry.is_complete_groove:
                    return entry
                if fallback is None:
                    fallback = entry
        return fallback

    def _find_cognate_class_ii_partner(self, entry: CatalogEntry) -> CatalogEntry | None:
        """Match rodent DR orthologs by haplotype or tandem teleost loci by gene."""
        if entry.mhc_class != "II":
            return None
        sp_cf = (entry.species or "").strip().casefold()
        pref_cf = (entry.species_prefix or "").strip().casefold()
        # H2-E and RT1-D have multiple catalog alpha alleles. Never fall
        # through to a different haplotype, even when proteins are identical.
        if entry.chain == "beta" and pref_cf in ("h2", "rt1", "rano"):
            import mhcgnomes

            pair = mhcgnomes.parse(entry.allele, infer_class2_pairing=True, raise_on_error=False)
            if not isinstance(pair, mhcgnomes.Pair) or not isinstance(pair.beta, mhcgnomes.Allele):
                return None
            alpha = pair.alpha
            if not isinstance(alpha, mhcgnomes.Gene) or len(pair.beta.allele_fields) != 1:
                return None
            family = (alpha.name.upper(), pair.beta.gene.name.upper())
            if family not in {("EA", "EB"), ("DA", "DB1"), ("DA", "DB")}:
                return None
            haplotype = pair.beta.allele_fields[0]
            # Non-expressing H2-E haplotypes (Mathis et al., 1983, PMC393355).
            if family == ("EA", "EB") and haplotype in {"b", "s", "f", "q", "g7"}:
                return None
            hit = self.get(f"{alpha.to_string()}*{haplotype}")
            if (
                hit is not None
                and hit.mhc_class == "II"
                and hit.chain == "alpha"
                and hit.species == entry.species
                and hit.is_functional
                and not hit.is_null
                and not hit.is_pseudogene
                and hit.groove1
            ):
                return hit
            return None

        if sp_cf != "carassius gibelio" and pref_cf not in ("carassiusgibelio", "cagi"):
            return None
        bare = self._bare_gene_name(entry)
        partner_gene = _CAGI_COGNATE_PARTNERS.get(bare)
        if not partner_gene:
            return None
        want_chain = "beta" if entry.chain == "alpha" else "alpha"
        for candidate in (f"CarassiusGibelio-{partner_gene}", f"Cagi-{partner_gene}"):
            hit = self.get(candidate)
            if hit is not None and hit.mhc_class == "II" and hit.chain == want_chain:
                return hit
        return None

    @classmethod
    def parse_pair_query(
        cls,
        raw: str,
    ) -> tuple[str, str, tuple[object, ...], tuple[object, ...]] | None:
        """Parse a Class II pair query (with optional inline or bare trailing mutations).

        Returns ``(alpha_query, beta_query, alpha_mutations, beta_mutations)`` when
        *raw* represents an explicit Class II pair (e.g. ``"HLA-DQA1*01:02/DQB1*06:02"``,
        ``"Mamu-DRA*01:01/DRB1*01:01 C30S"``, ``"H2-IAb C30S"``), or ``None`` if
        *raw* is a single-allele query.
        """
        import mhcgnomes

        token = str(raw or "").strip()
        if not token:
            return None

        parsed = mhcgnomes.parse(token, raise_on_error=False)
        if not isinstance(parsed, mhcgnomes.Pair) and " " in token and not token.casefold().endswith("mutant"):
            parts = token.split()
            if len(parts) >= 2 and _INLINE_MUTATION_TOKEN_RE.match(parts[-1]):
                parsed_mut = mhcgnomes.parse(f"{token} mutant", raise_on_error=False)
                if isinstance(parsed_mut, mhcgnomes.Pair):
                    parsed = parsed_mut

        if isinstance(parsed, mhcgnomes.Pair) and parsed.alpha is not None and parsed.beta is not None:
            alpha_muts = tuple(getattr(parsed.alpha, "mutations", ()) or ())
            beta_muts = tuple(getattr(parsed.beta, "mutations", ()) or ())
            alpha_obj = parsed.alpha.copy(mutations=()) if alpha_muts and hasattr(parsed.alpha, "copy") else parsed.alpha
            beta_obj = parsed.beta.copy(mutations=()) if beta_muts and hasattr(parsed.beta, "copy") else parsed.beta
            return str(alpha_obj.to_string()), str(beta_obj.to_string()), alpha_muts, beta_muts

        if "/" in token:
            left, right = [p.strip() for p in token.split("/", 1)]
            if left and right:
                alpha_query, alpha_muts = cls._split_inline_mutations(left)
                right_head = right.split()[0]
                # Preserve left chain's species prefix if right chain omitted it (e.g. "BoLA-DRA/DRB3 C15S").
                if "-" not in right_head and "-" in left.split()[0]:
                    left_prefix = left.split()[0].split("-", 1)[0]
                    right_with_prefix = f"{left_prefix}-{right}"
                    beta_query, beta_muts = cls._split_inline_mutations(right_with_prefix)
                else:
                    beta_query, beta_muts = cls._split_inline_mutations(right)
                return alpha_query, beta_query, alpha_muts, beta_muts

        return None

    def resolve_pair(
        self,
        alpha_or_pair: str,
        beta: str | None = None,
        *,
        allow_default_dra: bool = True,
    ) -> tuple[CatalogEntry, CatalogEntry]:
        """Resolve an MHC Class II alpha/beta :class:`mhcgnomes.Pair` into ``(alpha_entry, beta_entry)``.

        Accepts:
        - Explicit ``(alpha, beta)`` allele names, e.g. ``("HLA-DQA1*01:02", "HLA-DQB1*06:02")``
        - A pair string parsed via ``mhcgnomes.parse`` into :class:`mhcgnomes.Pair`, e.g.
          ``"HLA-DQA1*01:02/DQB1*06:02"``, ``"Gaga-BLA/BLB1*02:01"``, or ``"H2-IAb"``
        - A single monomorphic-alpha Class II beta allele — mammalian ``DRB``
          (e.g. ``"HLA-DRB1*01:01"`` -> ``DRA*01:01``) or avian ``BLB``
          (e.g. ``"Gaga-BLB1*02:01"`` -> ``Gaga-BLA``) — when
          ``allow_default_dra=True``. Mouse H2-EB and rat RT1-Db1 require a
          functional alpha chain of the same haplotype for automatic pairing.
        """
        alpha_query: str | None = None
        beta_query: str | None = None
        alpha_muts: tuple[object, ...] = ()
        beta_muts: tuple[object, ...] = ()

        if beta is not None:
            alpha_query, alpha_muts = self._split_inline_mutations(str(alpha_or_pair or ""))
            beta_query, beta_muts = self._split_inline_mutations(str(beta or ""))
        else:
            raw = str(alpha_or_pair or "").strip()
            if not raw:
                raise KeyError("Empty pair query")
            parsed_pair = self.parse_pair_query(raw)
            if parsed_pair is not None:
                alpha_query, beta_query, alpha_muts, beta_muts = parsed_pair
            if alpha_query is None:
                # Single-allele query: allow default monomorphic alpha pairing
                # for mammalian DRB -> DRA and avian BLB -> BLA beta chains,
                # plus haplotype-matched rodent and tandem teleost loci.
                base_raw, single_muts = self._split_inline_mutations(raw)
                entry = self.get(base_raw)
                if entry is None:
                    raise KeyError(f"Class II allele {raw!r} not found in catalog")
                if entry.mhc_class != "II":
                    raise ValueError(
                        f"Cannot resolve single allele {raw!r} (class={entry.mhc_class!r}, chain={entry.chain!r}) "
                        "as a Class II pair without an explicit partner."
                    )
                if allow_default_dra:
                    cognate = self._find_cognate_class_ii_partner(entry)
                    if cognate is not None:
                        mutated = entry.with_mutations(single_muts) if single_muts else entry
                        return (mutated, cognate) if entry.chain == "alpha" else (cognate, mutated)
                if entry.chain != "beta":
                    raise ValueError(
                        f"Cannot resolve single allele {raw!r} (class={entry.mhc_class!r}, chain={entry.chain!r}) "
                        "as a Class II pair without an explicit partner."
                    )
                alpha_gene = self._default_monomorphic_alpha_gene(entry)
                if not allow_default_dra or alpha_gene is None:
                    raise ValueError(f"Class II beta allele {raw!r} (gene={entry.gene!r}) requires an explicit alpha chain.")
                default_alpha = self._find_default_monomorphic_alpha(entry)
                if default_alpha is None:
                    raise KeyError(f"No canonical {alpha_gene} alpha entry found for {entry.species_prefix!r} to pair with {raw!r}")
                return default_alpha, (entry.with_mutations(single_muts) if single_muts else entry)

        alpha_entry = self.get(alpha_query)
        if alpha_entry is None:
            raise KeyError(f"Class II alpha allele {alpha_query!r} not found in catalog")
        beta_entry = self.get(beta_query or "")
        if beta_entry is None:
            raise KeyError(f"Class II beta allele {beta_query!r} not found in catalog")

        if alpha_entry.mhc_class != "II" or alpha_entry.chain != "alpha":
            raise ValueError(f"Expected Class II alpha chain for {alpha_query!r}, got class={alpha_entry.mhc_class!r}, chain={alpha_entry.chain!r}")
        if beta_entry.mhc_class != "II" or beta_entry.chain != "beta":
            raise ValueError(f"Expected Class II beta chain for {beta_query!r}, got class={beta_entry.mhc_class!r}, chain={beta_entry.chain!r}")
        if alpha_muts:
            alpha_entry = alpha_entry.with_mutations(alpha_muts)
        if beta_muts:
            beta_entry = beta_entry.with_mutations(beta_muts)
        return alpha_entry, beta_entry

    def resolve_groove_entries(
        self,
        allele: str,
        beta: str | None = None,
        *,
        mutations: str | Sequence[object] = (),
        allow_default_dra: bool = True,
    ) -> tuple[CatalogEntry, CatalogEntry | None, str, bool]:
        """Resolve *allele* (and optional *beta* / *mutations*) into catalog entry objects.

        Returns
        -------
        tuple of (CatalogEntry, CatalogEntry or None, str, bool)
            ``(primary_entry, beta_entry, mhc_class, monomorphic_alpha)``. For
            Class I alleles *beta_entry* is ``None``; for paired Class II
            complexes *primary_entry* is the alpha chain and *beta_entry* is the
            beta chain.
        """
        explicit_muts: tuple[object, ...] = (mutations,) if isinstance(mutations, str) else tuple(mutations or ())

        if beta is not None:
            alpha_entry, beta_entry = self.resolve_pair(allele, beta, allow_default_dra=allow_default_dra)
            if explicit_muts:
                beta_entry = beta_entry.with_mutations(explicit_muts)
            mono = self._default_monomorphic_alpha_gene(beta_entry) is not None
            return alpha_entry, beta_entry, "II", mono

        raw = str(allele or "").strip()
        if not raw:
            raise KeyError("Empty allele query")

        if self.parse_pair_query(raw) is not None:
            alpha_entry, beta_entry = self.resolve_pair(raw, allow_default_dra=allow_default_dra)
            if explicit_muts:
                beta_entry = beta_entry.with_mutations(explicit_muts)
            mono = self._default_monomorphic_alpha_gene(beta_entry) is not None
            return alpha_entry, beta_entry, "II", mono

        base_raw, single_muts = self._split_inline_mutations(raw)
        entry = self.get(base_raw)
        if entry is None:
            loc = f" in {self.path}" if self.path is not None else ""
            raise KeyError(f"Allele {raw!r} not found{loc}")

        combined_muts = (*single_muts, *explicit_muts)
        if combined_muts:
            entry = entry.with_mutations(combined_muts)

        if entry.mhc_class == "I":
            return entry, None, "I", False
        if entry.mhc_class == "II" and allow_default_dra:
            cognate = self._find_cognate_class_ii_partner(entry)
            if cognate is not None:
                a_e, b_e = (entry, cognate) if entry.chain == "alpha" else (cognate, entry)
                mono = self._default_monomorphic_alpha_gene(b_e) is not None
                return a_e, b_e, "II", mono
            if entry.chain == "beta" and self._default_monomorphic_alpha_gene(entry) is not None:
                default_alpha = self._find_default_monomorphic_alpha(entry)
                if default_alpha is not None:
                    return default_alpha, entry, "II", True
        return entry, None, (entry.mhc_class or "II"), False

    def _resolve_groove_domains(
        self,
        allele: str,
        beta: str | None = None,
        *,
        mutations: str | Sequence[object] = (),
        allow_default_dra: bool = True,
    ) -> tuple[str, str, str]:
        """Resolve *allele* (and optional *beta* / *mutations*) into ``(groove1, groove2, mhc_class)``."""
        primary, beta_entry, cls, _ = self.resolve_groove_entries(
            allele,
            beta,
            mutations=mutations,
            allow_default_dra=allow_default_dra,
        )
        if beta_entry is not None:
            return primary.groove1, beta_entry.groove2, cls
        return primary.groove1, primary.groove2, cls

    @staticmethod
    def build_entry_metadata(
        entry: CatalogEntry,
        beta_entry: CatalogEntry | None = None,
        *,
        monomorphic_alpha: bool = False,
    ) -> dict[str, Any]:
        """Build uniform allele metadata (including ``aliases``) for a single chain or Class II pair."""
        from .alleles import allele_aliases

        if beta_entry is None:
            cls = entry.mhc_class.strip().upper()
            aliases = allele_aliases(
                entry.allele,
                species=entry.species,
                species_prefix=entry.species_prefix,
                representative_allele=entry.representative_allele,
                source_id=entry.source_id,
                allele_raw=entry.allele_raw,
                allele_normalized=entry.allele_normalized,
            )
            return {
                "allele": entry.allele,
                "representative_allele": entry.representative_allele,
                "gene": entry.gene,
                "mhc_class": cls,
                "species": entry.species,
                "species_category": entry.species_category,
                "species_prefix": entry.species_prefix,
                "source": entry.source,
                "source_id": entry.source_id,
                "is_functional": entry.is_functional,
                "groove_status": entry.groove_status,
                "aliases": ";".join(aliases),
            }

        sp = beta_entry.species or entry.species
        sp_cat = beta_entry.species_category or entry.species_category
        sp_pref = beta_entry.species_prefix or entry.species_prefix
        rep_a = entry.representative_allele or entry.allele
        rep_b = beta_entry.representative_allele or beta_entry.allele
        gene = f"{entry.gene}/{beta_entry.gene}" if entry.gene and beta_entry.gene else (entry.gene or beta_entry.gene)
        src = entry.source if entry.source == beta_entry.source else f"{entry.source}/{beta_entry.source}".strip("/")
        src_id = (
            f"{entry.source_id}/{beta_entry.source_id}" if entry.source_id and beta_entry.source_id else (entry.source_id or beta_entry.source_id)
        )
        status = "ok" if entry.groove_status == "ok" and beta_entry.groove_status == "ok" else f"{entry.groove_status}/{beta_entry.groove_status}"
        aliases = allele_aliases(
            entry.allele,
            species=sp,
            species_prefix=sp_pref,
            representative_allele=entry.representative_allele,
            source_id=entry.source_id,
            beta_allele=beta_entry.allele,
            beta_representative_allele=beta_entry.representative_allele,
            beta_source_id=beta_entry.source_id,
            monomorphic_alpha=monomorphic_alpha,
        )
        return {
            "allele": f"{entry.allele}/{beta_entry.allele}",
            "representative_allele": f"{rep_a}/{rep_b}" if rep_a and rep_b else "",
            "gene": gene,
            "mhc_class": "II",
            "species": sp,
            "species_category": sp_cat,
            "species_prefix": sp_pref,
            "source": src,
            "source_id": src_id,
            "is_functional": bool(entry.is_functional and beta_entry.is_functional),
            "groove_status": status,
            "aliases": ";".join(aliases),
        }

    def align_pan_class(
        self,
        allele: str,
        beta: str | None = None,
        *,
        mutations: str | Sequence[object] = (),
        allow_default_dra: bool = True,
    ) -> GrooveAlignment:
        """Align a Class I allele or Class II pair onto the unified 201-slot all-species pan-class IMGT frame."""
        from .imgt import align_groove_to_imgt

        g1, g2, cls = self._resolve_groove_domains(
            allele,
            beta,
            mutations=mutations,
            allow_default_dra=allow_default_dra,
        )
        return align_groove_to_imgt(g1, g2, mhc_class=cls)

    def pan_class_features(
        self,
        allele: str,
        beta: str | None = None,
        *,
        mutations: str | Sequence[object] = (),
        allow_default_dra: bool = True,
    ) -> dict[str, Any]:
        """Return predictor-ready pan-class IMGT groove features (201-slot full groove + all 5 nested tiers)."""
        return self.align_pan_class(allele, beta, mutations=mutations, allow_default_dra=allow_default_dra).to_pan_class_features()

    def pseudoseq(
        self,
        allele: str,
        region: Any = "binding_groove",
        *,
        scope: Any = None,
        beta: str | None = None,
        mutations: str | Sequence[object] = (),
        allow_default_dra: bool = True,
        missing: str = "X",
        deleted: str = "-",
    ) -> str:
        """Extract a structural IMGT pseudosequence for *allele* or a Class II pair.

        Even for ``netmhcpan`` and ``netmhciipan``, this selects structural
        positions. Use :func:`mhcseqs.netmhc_pseudoseq` for predictor alignment.
        Changing ``deleted`` only changes the character at the existing gap.

        Parameters
        ----------
        allele : str
            Class I allele, Class II pair string (``"HLA-DRA*01:01/DRB1*04:01"``),
            or monomorphic-alpha Class II beta allele (``"HLA-DRB1*04:01"``).
        region : Region, PseudoseqBaseline, str, or Pseudoseq, optional
            Groove region or baseline (default ``Region.BINDING_GROOVE``, 87 aa pan-class).
            See :func:`mhcseqs.list_pseudoseqs`.
        scope : Scope or str, optional
            Optional :class:`~mhcseqs.Scope` override for groove regions.
        beta : str, optional
            Explicit Class II beta allele when *allele* is a Class II alpha chain.
        mutations : str or sequence, optional
            Point mutations applied before extraction.
        allow_default_dra : bool, optional
            Auto-pair monomorphic-alpha Class II beta chains with canonical alpha (default True).
        missing, deleted : str, optional
            Placeholder characters for missing (``"X"``) and deleted (``"-"``) positions.
        """
        from .pseudosequences import get_pseudoseq

        spec = get_pseudoseq(region, scope=scope)
        aln = self.align_pan_class(allele, beta, mutations=mutations, allow_default_dra=allow_default_dra)
        return spec.extract(aln, missing=missing, deleted=deleted)

    def pseudoseqs(
        self,
        alleles: Sequence[str] | Any,
        region: Any = "binding_groove",
        *,
        scope: Any = None,
        allow_default_dra: bool = True,
        missing: str = "X",
        deleted: str = "-",
    ) -> dict[str, str]:
        """Extract a named pseudosequence for a batch of allele queries with domain-level alignment caching.

        Returns a ``{allele: pseudoseq_str}`` dictionary preserving input order.
        """
        from .pseudosequences import extract_pan_groove_from_domains, get_pseudoseq

        spec = get_pseudoseq(region, scope=scope)
        use_fast_slice = missing == "X" and deleted == "-"
        domain_cache: dict[tuple[str, str], str] = {}
        out: dict[str, str] = {}
        for query in alleles:
            if query in out:
                continue
            g1, g2, cls = self._resolve_groove_domains(query, allow_default_dra=allow_default_dra)
            spec.check_mhc_class(cls)
            if use_fast_slice:
                pan_seq = extract_pan_groove_from_domains(g1, g2, cls, domain_cache)
                out[query] = spec.slice_groove(pan_seq, mhc_class=cls)
            else:
                out[query] = spec.extract(g1, g2, mhc_class=cls, missing=missing, deleted=deleted)
        return out

    def pseudoseqs_dataframe(
        self,
        alleles: Sequence[str | tuple[str, str]] | Any = None,
        *,
        regions: Sequence[Any] | None = None,
        scope: Any = "pan_class",
        include_baselines: bool = True,
        mhc_class: str | None = None,
        species: str | None = None,
        species_category: str | None = None,
        source: str | None = None,
        gene: str | None = None,
        functional_only: bool = False,
        complete_only: bool = False,
        class_ii_pairs: Sequence[str | tuple[str, str]] = (),
        allow_default_dra: bool = True,
        missing: str = "X",
        deleted: str = "-",
    ):
        """Return a :class:`pandas.DataFrame` of pseudosequences with full allele metadata and ``aliases``.

        Aligns each unique groove domain once and slices all requested
        pseudosequence regions and baselines in a single pass. Pass *alleles* to
        query a specific list of allele names, Class II pairs, or inline
        mutants, or leave ``alleles=None`` to export the entire (optionally
        filtered) catalog.
        """
        from .pseudosequences import pseudoseqs_dataframe as _build_pseudoseqs_dataframe

        return _build_pseudoseqs_dataframe(
            alleles,
            regions=regions,
            scope=scope,
            include_baselines=include_baselines,
            mhc_class=mhc_class,
            species=species,
            species_category=species_category,
            source=source,
            gene=gene,
            functional_only=functional_only,
            complete_only=complete_only,
            class_ii_pairs=class_ii_pairs,
            allow_default_dra=allow_default_dra,
            missing=missing,
            deleted=deleted,
            catalog=self,
        )

    def _get_stalk_consensus_index(
        self,
    ) -> tuple[dict[tuple[str, str, str, str], str], dict[tuple[str, str, str], str]]:
        """Lazily build and cache per-locus and per-species Ig-domain consensus tables."""
        if self._stalk_consensus_index is None:
            from .ectodomain import build_stalk_consensus_index

            self._stalk_consensus_index = build_stalk_consensus_index(self)
        return self._stalk_consensus_index

    def lookup_b2m(
        self,
        species: str,
        *,
        allow_genus_fallback: bool = False,
    ) -> B2MRecord | None:
        """Look up a curated :class:`~mhcseqs.b2m.B2MRecord` for *species*."""
        from .b2m import lookup_b2m

        return lookup_b2m(species, allow_genus_fallback=allow_genus_fallback)

    def resolve_ectodomain(
        self,
        allele: str,
        beta: str | None = None,
        *,
        mutations: str | Sequence[object] = (),
        allow_default_dra: bool = True,
        stalk_fallback: bool | str | Sequence[str] = False,
        stalk1: str | None = None,
        stalk2: str | None = None,
        b2m_species: str | None = None,
        allow_b2m_genus_fallback: bool = True,
    ) -> EctodomainRecord:
        """Resolve a Class I allele or Class II pair to a 4-domain :class:`~mhcseqs.ectodomain.EctodomainRecord`.

        Parameters
        ----------
        allele : str
            Class I allele, Class II pair string (``"HLA-DQA1*01:02/DQB1*06:02"``,
            ``"H2-IAb"``), or monomorphic-alpha Class II beta allele
            (``"HLA-DRB1*01:01"``, ``"BoLA-DRB3*001:01"``, ``"Gaga-BLB1*02:01"``).
        beta : str, optional
            Explicit Class II beta allele when passing alpha and beta separately.
        mutations : str or sequence, optional
            Point mutations such as ``"E76C"`` or ``["K66A", "D77S"]``. Inline
            mutant strings such as ``"HLA-B*08:01 E76C"`` are also supported.
        allow_default_dra : bool, optional
            Pair monomorphic-alpha Class II beta chains (DRB -> DRA, BLB -> BLA)
            automatically when no explicit alpha chain is provided.
        stalk_fallback : bool, str, or sequence of str, optional
            Opt-in fallback chain for alleles lacking an exact ``ig_domain``:
            ``False`` / ``"exact"`` (default, exact only), ``"wt_parent"``,
            ``"gene_consensus"``, or ``True`` / ``"species_consensus"``
            (full ``exact -> wt_parent -> gene_consensus -> species_consensus``).
        stalk1 : str, optional
            Chimeric override for ``stalk1`` (allele name such as ``"H-2-Dd"``
            or raw amino-acid sequence).
        stalk2 : str, optional
            Chimeric override for ``stalk2`` (B2M species/alias, allele name, or
            raw amino-acid sequence).
        b2m_species : str, optional
            Explicit B2M species/alias override for Class I constructs (e.g.
            ``"mouse"`` or ``"human"`` for AAD/HHD transgenic mice).
        allow_b2m_genus_fallback : bool, optional
            When True (default), allow same-genus B2M fallback for uncurated
            species whose genus has a curated B2M entry.
        """
        from .ectodomain import resolve_catalog_ectodomain

        return resolve_catalog_ectodomain(
            self,
            allele,
            beta,
            mutations=mutations,
            allow_default_dra=allow_default_dra,
            stalk_fallback=stalk_fallback,
            stalk1=stalk1,
            stalk2=stalk2,
            b2m_species=b2m_species,
            allow_b2m_genus_fallback=allow_b2m_genus_fallback,
        )

    def align_ectodomain(
        self,
        allele: str,
        beta: str | None = None,
        *,
        mutations: str | Sequence[object] = (),
        allow_default_dra: bool = True,
        stalk_fallback: bool | str | Sequence[str] = False,
        stalk1: str | None = None,
        stalk2: str | None = None,
        b2m_species: str | None = None,
        allow_b2m_genus_fallback: bool = True,
    ) -> EctodomainAlignment:
        """Resolve and align all four MHC ectodomain domains onto the 401-slot pan-class IMGT frame.

        Combines the 201-slot peptide-presenting pan-class IMGT G-DOMAIN groove alignment
        (``HALF1`` + ``HALF2``) with the 200-slot pan-class IMGT C-DOMAIN stalk
        alignment (``B2M_ALPHA2`` aligning B2M <-> MHC-II alpha2, and
        ``ALPHA3_BETA2`` aligning MHC-I alpha3 <-> MHC-II beta2).
        """
        from .imgt_c_domain import align_ectodomain_to_imgt

        rec = self.resolve_ectodomain(
            allele,
            beta,
            mutations=mutations,
            allow_default_dra=allow_default_dra,
            stalk_fallback=stalk_fallback,
            stalk1=stalk1,
            stalk2=stalk2,
            b2m_species=b2m_species,
            allow_b2m_genus_fallback=allow_b2m_genus_fallback,
        )
        return align_ectodomain_to_imgt(rec)

    def pan_class_ectodomain_features(
        self,
        allele: str,
        beta: str | None = None,
        *,
        mutations: str | Sequence[object] = (),
        allow_default_dra: bool = True,
        stalk_fallback: bool | str | Sequence[str] = False,
        stalk1: str | None = None,
        stalk2: str | None = None,
        b2m_species: str | None = None,
        allow_b2m_genus_fallback: bool = True,
    ) -> dict[str, Any]:
        """Return predictor-ready 401-slot pan-class IMGT ectodomain features."""
        return self.align_ectodomain(
            allele,
            beta,
            mutations=mutations,
            allow_default_dra=allow_default_dra,
            stalk_fallback=stalk_fallback,
            stalk1=stalk1,
            stalk2=stalk2,
            b2m_species=b2m_species,
            allow_b2m_genus_fallback=allow_b2m_genus_fallback,
        ).to_pan_class_features()

    def iter_aligned(
        self,
        *,
        region: Any = "groove",
        scope: Any = "pan_class",
        include_b2m: bool = False,
        mhc_class: str | None = None,
        chain: str | None = None,
        species: str | None = None,
        species_category: str | None = None,
        source: str | None = None,
        gene: str | None = None,
        functional_only: bool = False,
        complete_only: bool = False,
        stalk_fallback: bool | str | Sequence[str] = False,
        allow_b2m_genus_fallback: bool = True,
        class_ii_pairs: Sequence[str | tuple[str, str]] = (),
    ) -> Iterator[dict[str, Any]]:
        """Yield IMGT-aligned rows across the catalog with domain-sequence deduplication.

        Parameters
        ----------
        region : Region or str, optional
            Structural region to align (default ``Region.GROOVE``):
            - ``Region.GROOVE``: aligns every matching binding-groove complex
              (Class I heavy chains, monomorphic-alpha Class II beta chains
              paired with canonical alpha, cognate Class II pairs, plus explicit
              ``class_ii_pairs``) onto all 5 nested groove regions in *scope*
              (``pocket_aligned``, ``groove_core_aligned``,
              ``binding_groove_aligned``, ``groove_surface_aligned``, and
              ``groove_aligned``).
            - ``Region.POCKET`` / ``Region.GROOVE_CORE`` /
              ``Region.BINDING_GROOVE`` / ``Region.GROOVE_SURFACE``: same paired
              complexes emitting metadata, ``aliases``, and that single aligned
              region column (``f"{region}_aligned"``) in *scope*.
            - ``Region.ECTODOMAIN``: resolves and aligns every matching 4-domain
              complex onto the full 401-slot ``ectodomain_aligned`` frame plus
              all 5 nested pan-class groove regions.
            - ``Region.CHAIN``: aligns each matching :class:`CatalogEntry`
              individually onto the unified pan-class slots
              (``groove1_aligned`` [103], ``groove2_aligned`` [98],
              ``b2m_alpha2_aligned`` [100], ``alpha3_beta2_aligned`` [100]).
              Pass ``include_b2m=True`` to append curated vertebrate B2M chains
              on the same ``b2m_alpha2_aligned`` frame alongside Class II α2.
        scope : Scope or str, optional
            Coordinate :class:`~mhcseqs.Scope` for groove regions (default
            ``Scope.PAN_CLASS``). ``Scope.CLASS_I`` (34/69/84/97/196) and
            ``Scope.CLASS_II`` (34/65/77/90/185) emit class-specific coordinates
            and filter to that MHC class.
        include_b2m : bool, optional
            In ``Region.CHAIN``, append curated vertebrate B2M chains matching
            the active filters. Default: False.
        mhc_class, chain, species, species_category, source, gene : str, optional
            Same metadata filters as :meth:`filter`.
        functional_only, complete_only : bool, optional
            Same quality filters as :meth:`filter`.
        stalk_fallback : bool, str, or sequence of str, optional
            Stalk fallback policy used in ``Region.ECTODOMAIN``. Default: False.
        allow_b2m_genus_fallback : bool, optional
            Whether Class I B2M lookup in ``Region.ECTODOMAIN`` allows
            same-genus fallback. Default: True.
        class_ii_pairs : sequence of str or (str, str), optional
            Additional explicit Class II alpha/beta pairs (e.g.
            ``["HLA-DQA1*01:02/DQB1*06:02"]`` or
            ``[("HLA-DQA1*01:02", "HLA-DQB1*06:02")]``) to include for paired
            groove or ectodomain regions.
        """
        from .imgt import IMGT_PAN_CLASS_HALF1_SLOTS, IMGT_PAN_CLASS_HALF2_SLOTS, align_domain_to_imgt
        from .imgt_c_domain import IMGT_C_DOMAIN_SLOTS, align_c_domain_to_imgt
        from .pseudosequences import GROOVE_REGIONS, Region, Scope, get_pseudoseq, normalize_region, normalize_scope

        region_norm = normalize_region(region)
        scope_norm = normalize_scope(scope)
        is_groove_region = region_norm in GROOVE_REGIONS

        if not is_groove_region and scope_norm is not Scope.PAN_CLASS:
            raise ValueError(
                f"scope={str(scope_norm)!r} is only supported for groove regions "
                f"({', '.join(str(r) for r in GROOVE_REGIONS)}); got region={str(region_norm)!r}."
            )
        if include_b2m and region_norm is not Region.CHAIN:
            raise ValueError(f"include_b2m=True is only supported when region=Region.CHAIN (got region={str(region_norm)!r}).")

        effective_mhc_class = mhc_class
        if scope_norm is Scope.CLASS_I:
            if mhc_class is not None and mhc_class.strip().upper() != "I":
                raise ValueError(f"scope='class_i' conflicts with mhc_class={mhc_class!r}.")
            if class_ii_pairs:
                raise ValueError("scope='class_i' cannot be combined with explicit class_ii_pairs.")
            effective_mhc_class = "I"
        elif scope_norm is Scope.CLASS_II:
            if mhc_class is not None and mhc_class.strip().upper() != "II":
                raise ValueError(f"scope='class_ii' conflicts with mhc_class={mhc_class!r}.")
            effective_mhc_class = "II"

        pocket_spec = get_pseudoseq(Region.POCKET, scope=scope_norm)
        groove_core_spec = get_pseudoseq(Region.GROOVE_CORE, scope=scope_norm)
        binding_groove_spec = get_pseudoseq(Region.BINDING_GROOVE, scope=scope_norm)
        groove_surface_spec = get_pseudoseq(Region.GROOVE_SURFACE, scope=scope_norm)
        groove_spec = get_pseudoseq(Region.GROOVE, scope=scope_norm)
        single_region_spec = get_pseudoseq(region_norm, scope=scope_norm) if (is_groove_region and region_norm is not Region.GROOVE) else None
        single_region_col = f"{region_norm}_aligned" if single_region_spec is not None else ""

        groove_cache: dict[tuple[str, str], str] = {}
        c_cache: dict[tuple[str, str], str] = {}

        def _align_g(seq: str, domain: str) -> str:
            if not seq:
                return ""
            key = (domain, seq)
            hit = groove_cache.get(key)
            if hit is None:
                hit = align_domain_to_imgt(seq, domain=domain).pan_class_fixed_seq
                groove_cache[key] = hit
            return hit

        def _align_c(seq: str, domain: str) -> str:
            if not seq:
                return ""
            key = (domain, seq)
            hit = c_cache.get(key)
            if hit is None:
                hit = align_c_domain_to_imgt(seq, domain).fixed_seq
                c_cache[key] = hit
            return hit

        matched = self.filter(
            mhc_class=effective_mhc_class,
            chain=chain,
            species=species,
            species_category=species_category,
            source=source,
            gene=gene,
            functional_only=functional_only,
            complete_only=complete_only,
        )

        if region_norm is Region.CHAIN:
            seen_b2m_keys: set[str] = set()
            for entry in matched:
                cls = entry.mhc_class.strip().upper()
                ch = entry.chain.strip().lower()
                gene_up = entry.gene.strip().upper()
                g1_aln = ""
                g2_aln = ""
                b2m_a2_aln = ""
                a3_b2_aln = ""
                c_dom = ""

                if ch == "b2m" or gene_up in ("B2M", "BETA-2-MICROGLOBULIN"):
                    b2m_seq = entry.mature_sequence or entry.ig_domain or entry.sequence
                    if b2m_seq:
                        c_dom = "B2M"
                        b2m_a2_aln = _align_c(b2m_seq, "B2M")
                    seen_b2m_keys.add(entry.allele.casefold())
                    if entry.source_id:
                        seen_b2m_keys.add(entry.source_id.casefold())
                elif cls == "I":
                    g1_aln = _align_g(entry.groove1, "G-ALPHA1")
                    g2_aln = _align_g(entry.groove2, "G-ALPHA2")
                    if entry.ig_domain:
                        c_dom = "C-ALPHA3"
                        a3_b2_aln = _align_c(entry.ig_domain, "C-ALPHA3")
                elif cls == "II" and ch == "alpha":
                    g1_aln = _align_g(entry.groove1, "G-ALPHA")
                    if entry.ig_domain:
                        c_dom = "C-ALPHA2"
                        b2m_a2_aln = _align_c(entry.ig_domain, "C-ALPHA2")
                elif cls == "II" and ch == "beta":
                    g2_aln = _align_g(entry.groove2, "G-BETA")
                    if entry.ig_domain:
                        c_dom = "C-BETA2"
                        a3_b2_aln = _align_c(entry.ig_domain, "C-BETA2")

                meta = self.build_entry_metadata(entry)
                yield {
                    "allele": meta["allele"],
                    "representative_allele": meta["representative_allele"],
                    "gene": meta["gene"],
                    "mhc_class": meta["mhc_class"],
                    "chain": ch,
                    "species": meta["species"],
                    "species_category": meta["species_category"],
                    "species_prefix": meta["species_prefix"],
                    "source": meta["source"],
                    "source_id": meta["source_id"],
                    "is_functional": meta["is_functional"],
                    "groove_status": meta["groove_status"],
                    "aliases": meta["aliases"],
                    "c_domain": c_dom,
                    "groove1_aligned": g1_aln,
                    "groove2_aligned": g2_aln,
                    "b2m_alpha2_aligned": b2m_a2_aln,
                    "alpha3_beta2_aligned": a3_b2_aln,
                }

            if include_b2m:
                mc_norm = mhc_class.strip().upper() if mhc_class else None
                ch_norm = chain.strip().lower() if chain else None
                sp_norm = species.strip().casefold() if species else None
                cat_norm = species_category.strip().casefold() if species_category else None
                src_norm = source.strip().casefold() if source else None
                gene_norm = gene.strip().casefold() if gene else None

                if (
                    (mc_norm is None or mc_norm == "I")
                    and (ch_norm is None or ch_norm == "b2m")
                    and (gene_norm is None or gene_norm == "b2m")
                    and (src_norm is None or src_norm == "uniprot")
                ):
                    from .b2m import load_b2m_table

                    for b2m_rec in load_b2m_table().values():
                        b2m_allele = f"B2M_{b2m_rec.species_key}"
                        if b2m_allele.casefold() in seen_b2m_keys or (
                            b2m_rec.uniprot_accession and b2m_rec.uniprot_accession.casefold() in seen_b2m_keys
                        ):
                            continue
                        if sp_norm is not None and b2m_rec.species.casefold() != sp_norm:
                            continue
                        b2m_cat = b2m_rec.species_category or ""
                        if cat_norm is not None and b2m_cat.casefold() != cat_norm:
                            continue
                        yield {
                            "allele": b2m_allele,
                            "representative_allele": b2m_allele,
                            "gene": "B2M",
                            "mhc_class": "I",
                            "chain": "b2m",
                            "species": b2m_rec.species,
                            "species_category": b2m_cat,
                            "species_prefix": "",
                            "source": "uniprot",
                            "source_id": b2m_rec.uniprot_accession,
                            "is_functional": True,
                            "groove_status": "b2m",
                            "aliases": b2m_rec.uniprot_accession,
                            "c_domain": "B2M",
                            "groove1_aligned": "",
                            "groove2_aligned": "",
                            "b2m_alpha2_aligned": _align_c(b2m_rec.mature_sequence, "B2M"),
                            "alpha3_beta2_aligned": "",
                        }
            return

        # Groove regions and ectodomain
        missing_g1 = "X" * len(IMGT_PAN_CLASS_HALF1_SLOTS)
        missing_g2 = "X" * len(IMGT_PAN_CLASS_HALF2_SLOTS)
        missing_c = "X" * len(IMGT_C_DOMAIN_SLOTS)

        if is_groove_region:

            def _groove_row_c1(entry: CatalogEntry) -> dict[str, Any]:
                g1_aln = _align_g(entry.groove1, "G-ALPHA1")
                g2_aln = _align_g(entry.groove2, "G-ALPHA2")
                pan_groove = (g1_aln or missing_g1) + (g2_aln or missing_g2)
                meta = self.build_entry_metadata(entry)
                if single_region_spec is not None:
                    return {
                        **meta,
                        single_region_col: single_region_spec.slice_groove(pan_groove, mhc_class="I"),
                    }
                return {
                    **meta,
                    "groove1_aligned": g1_aln,
                    "groove2_aligned": g2_aln,
                    "pocket_aligned": pocket_spec.slice_groove(pan_groove, mhc_class="I"),
                    "groove_core_aligned": groove_core_spec.slice_groove(pan_groove, mhc_class="I"),
                    "binding_groove_aligned": binding_groove_spec.slice_groove(pan_groove, mhc_class="I"),
                    "groove_surface_aligned": groove_surface_spec.slice_groove(pan_groove, mhc_class="I"),
                    "groove_aligned": groove_spec.slice_groove(pan_groove, mhc_class="I"),
                }

            def _groove_row_c2(alpha_entry: CatalogEntry, beta_entry: CatalogEntry) -> dict[str, Any]:
                g1_aln = _align_g(alpha_entry.groove1, "G-ALPHA")
                g2_aln = _align_g(beta_entry.groove2, "G-BETA")
                pan_groove = (g1_aln or missing_g1) + (g2_aln or missing_g2)
                mono = self._default_monomorphic_alpha_gene(beta_entry) is not None
                meta = self.build_entry_metadata(alpha_entry, beta_entry, monomorphic_alpha=mono)
                if single_region_spec is not None:
                    return {
                        **meta,
                        single_region_col: single_region_spec.slice_groove(pan_groove, mhc_class="II"),
                    }
                return {
                    **meta,
                    "groove1_aligned": g1_aln,
                    "groove2_aligned": g2_aln,
                    "pocket_aligned": pocket_spec.slice_groove(pan_groove, mhc_class="II"),
                    "groove_core_aligned": groove_core_spec.slice_groove(pan_groove, mhc_class="II"),
                    "binding_groove_aligned": binding_groove_spec.slice_groove(pan_groove, mhc_class="II"),
                    "groove_surface_aligned": groove_surface_spec.slice_groove(pan_groove, mhc_class="II"),
                    "groove_aligned": groove_spec.slice_groove(pan_groove, mhc_class="II"),
                }

            seen_grooves: set[str] = set()
            for entry in matched:
                cls = entry.mhc_class.strip().upper()
                ch = entry.chain.strip().lower()
                gene_up = entry.gene.strip().upper()
                if ch == "b2m" or gene_up in ("B2M", "BETA-2-MICROGLOBULIN"):
                    continue
                if cls == "I" and (entry.groove1 or entry.groove2):
                    if entry.allele in seen_grooves:
                        continue
                    seen_grooves.add(entry.allele)
                    yield _groove_row_c1(entry)
                elif cls == "II" and ch in ("alpha", "beta"):
                    has_groove = bool(entry.groove1) if ch == "alpha" else bool(entry.groove2)
                    if not has_groove:
                        continue
                    cognate = self._find_cognate_class_ii_partner(entry)
                    if cognate is not None:
                        a_entry, b_entry = (entry, cognate) if ch == "alpha" else (cognate, entry)
                    elif ch == "beta" and self._default_monomorphic_alpha_gene(entry) is not None:
                        default_alpha = self._find_default_monomorphic_alpha(entry)
                        if default_alpha is None:
                            continue
                        a_entry, b_entry = default_alpha, entry
                    else:
                        continue
                    pair_key = f"{a_entry.allele}/{b_entry.allele}"
                    if pair_key in seen_grooves:
                        continue
                    seen_grooves.add(pair_key)
                    yield _groove_row_c2(a_entry, b_entry)

            for pair_spec in class_ii_pairs:
                if isinstance(pair_spec, str):
                    a_entry, b_entry = self.resolve_pair(pair_spec)
                else:
                    alpha_name, beta_name = pair_spec
                    a_entry, b_entry = self.resolve_pair(alpha_name, beta_name)
                pair_key = f"{a_entry.allele}/{b_entry.allele}"
                if pair_key in seen_grooves:
                    continue
                seen_grooves.add(pair_key)
                yield _groove_row_c2(a_entry, b_entry)
            return

        def _ectodomain_row(
            rec: EctodomainRecord,
            primary_entry: CatalogEntry | None = None,
            beta_entry: CatalogEntry | None = None,
            *,
            monomorphic_alpha: bool = False,
        ) -> dict[str, Any]:
            if rec.mhc_class == "I":
                g1_aln = _align_g(rec.groove1, "G-ALPHA1")
                g2_aln = _align_g(rec.groove2, "G-ALPHA2")
                b2m_a2_aln = _align_c(rec.stalk2, "B2M")
                a3_b2_aln = _align_c(rec.stalk1, "C-ALPHA3")
            else:
                g1_aln = _align_g(rec.groove1, "G-ALPHA")
                g2_aln = _align_g(rec.groove2, "G-BETA")
                b2m_a2_aln = _align_c(rec.stalk1, "C-ALPHA2")
                a3_b2_aln = _align_c(rec.stalk2, "C-BETA2")

            groove_aln = (g1_aln or missing_g1) + (g2_aln or missing_g2)
            stalk_aln = (b2m_a2_aln or missing_c) + (a3_b2_aln or missing_c)
            if primary_entry is not None:
                meta = self.build_entry_metadata(primary_entry, beta_entry, monomorphic_alpha=monomorphic_alpha)
                meta_out = {
                    "allele": rec.allele,
                    "representative_allele": meta["representative_allele"],
                    "gene": meta["gene"],
                    "mhc_class": rec.mhc_class,
                    "species": rec.species,
                    "species_category": rec.species_category,
                    "species_prefix": meta["species_prefix"],
                    "source": meta["source"],
                    "source_id": meta["source_id"],
                    "is_functional": meta["is_functional"],
                    "aliases": meta["aliases"],
                }
            else:
                meta_out = {
                    "allele": rec.allele,
                    "representative_allele": "",
                    "gene": "",
                    "mhc_class": rec.mhc_class,
                    "species": rec.species,
                    "species_category": rec.species_category,
                    "species_prefix": "",
                    "source": "",
                    "source_id": "",
                    "is_functional": True,
                    "aliases": "",
                }
            return {
                **meta_out,
                "stalk_source": rec.stalk_source,
                "stalk1_source": rec.stalk1_source,
                "stalk2_source": rec.stalk2_source,
                "is_complete": rec.is_complete,
                "groove1_aligned": g1_aln,
                "groove2_aligned": g2_aln,
                "b2m_alpha2_aligned": b2m_a2_aln,
                "alpha3_beta2_aligned": a3_b2_aln,
                "pocket_aligned": pocket_spec.slice_groove(groove_aln),
                "groove_core_aligned": groove_core_spec.slice_groove(groove_aln),
                "binding_groove_aligned": binding_groove_spec.slice_groove(groove_aln),
                "groove_surface_aligned": groove_surface_spec.slice_groove(groove_aln),
                "groove_aligned": groove_aln,
                "stalk_aligned": stalk_aln,
                "ectodomain_aligned": groove_aln + stalk_aln,
            }

        seen_alleles: set[str] = set()
        for entry in matched:
            cls = entry.mhc_class.strip().upper()
            ch = entry.chain.strip().lower()
            gene_up = entry.gene.strip().upper()
            if ch == "b2m" or gene_up in ("B2M", "BETA-2-MICROGLOBULIN"):
                continue
            primary_e: CatalogEntry = entry
            beta_e: CatalogEntry | None = None
            mono_a = False
            if cls == "I" and (entry.groove1 or entry.groove2):
                query = entry.allele
            elif cls == "II" and ch in ("alpha", "beta") and (entry.groove1 if ch == "alpha" else entry.groove2):
                cognate = self._find_cognate_class_ii_partner(entry)
                if cognate is not None:
                    primary_e, beta_e = (entry, cognate) if ch == "alpha" else (cognate, entry)
                    mono_a = self._default_monomorphic_alpha_gene(beta_e) is not None
                    query = entry.allele
                elif ch == "beta" and self._default_monomorphic_alpha_gene(entry) is not None:
                    default_alpha = self._find_default_monomorphic_alpha(entry)
                    if default_alpha is None:
                        continue
                    primary_e, beta_e, mono_a = default_alpha, entry, True
                    query = entry.allele
                else:
                    continue
            else:
                continue

            if not query:
                continue
            rec = self.resolve_ectodomain(
                query,
                stalk_fallback=stalk_fallback,
                allow_b2m_genus_fallback=allow_b2m_genus_fallback,
            )
            if rec.allele in seen_alleles:
                continue
            seen_alleles.add(rec.allele)
            yield _ectodomain_row(rec, primary_e, beta_e, monomorphic_alpha=mono_a)

        for pair_spec in class_ii_pairs:
            if isinstance(pair_spec, str):
                a_e, b_e = self.resolve_pair(pair_spec)
                rec = self.resolve_ectodomain(
                    pair_spec,
                    stalk_fallback=stalk_fallback,
                    allow_b2m_genus_fallback=allow_b2m_genus_fallback,
                )
            else:
                alpha_name, beta_name = pair_spec
                a_e, b_e = self.resolve_pair(alpha_name, beta_name)
                rec = self.resolve_ectodomain(
                    alpha_name,
                    beta_name,
                    stalk_fallback=stalk_fallback,
                    allow_b2m_genus_fallback=allow_b2m_genus_fallback,
                )
            if rec.allele in seen_alleles:
                continue
            seen_alleles.add(rec.allele)
            mono_a = self._default_monomorphic_alpha_gene(b_e) is not None
            yield _ectodomain_row(rec, a_e, b_e, monomorphic_alpha=mono_a)

    def align_all(
        self,
        *,
        region: Any = "groove",
        scope: Any = "pan_class",
        include_b2m: bool = False,
        mhc_class: str | None = None,
        chain: str | None = None,
        species: str | None = None,
        species_category: str | None = None,
        source: str | None = None,
        gene: str | None = None,
        functional_only: bool = False,
        complete_only: bool = False,
        stalk_fallback: bool | str | Sequence[str] = False,
        allow_b2m_genus_fallback: bool = True,
        class_ii_pairs: Sequence[str | tuple[str, str]] = (),
    ):
        """Return a :class:`pandas.DataFrame` of IMGT alignments across the catalog.

        Wraps :meth:`iter_aligned`. Pass ``region`` (:class:`~mhcseqs.Region`)
        and ``scope`` (:class:`~mhcseqs.Scope`) to align paired binding grooves
        (``Region.GROOVE`` default, or a single compact region such as
        ``Region.BINDING_GROOVE`` or ``Region.POCKET``), 401-slot 4-domain
        complexes (``Region.ECTODOMAIN``), or per-chain entries
        (``Region.CHAIN``, optionally with ``include_b2m=True``).
        """
        import pandas as pd

        rows = list(
            self.iter_aligned(
                region=region,
                scope=scope,
                include_b2m=include_b2m,
                mhc_class=mhc_class,
                chain=chain,
                species=species,
                species_category=species_category,
                source=source,
                gene=gene,
                functional_only=functional_only,
                complete_only=complete_only,
                stalk_fallback=stalk_fallback,
                allow_b2m_genus_fallback=allow_b2m_genus_fallback,
                class_ii_pairs=class_ii_pairs,
            )
        )
        return pd.DataFrame(rows)


def clear_catalog_cache() -> None:
    """Clear the in-memory :func:`load_catalog` cache."""
    with _CATALOG_CACHE_LOCK:
        _CATALOG_CACHE.clear()


def load_catalog(
    path: str | Path | None = None,
    *,
    search_dir: str | Path | None = None,
    data_dir: str | Path | None = None,
    auto_install: bool = False,
) -> AlleleCatalog:
    """Load and cache an :class:`AlleleCatalog` for ``mhc-full-seqs.csv``.

    Results are cached in memory by ``(resolved_path, mtime_ns, size)``, so
    repeated calls are instantaneous and automatically refresh if the CSV on
    disk is rebuilt or replaced.

    Parameters
    ----------
    path : str or Path, optional
        Explicit path to ``mhc-full-seqs.csv``. When omitted, located via
        :func:`mhcseqs.datafiles.find_csv`.
    search_dir : str or Path, optional
        Explicit local directory checked first before the resolved data directory.
    data_dir : str or Path, optional
        Override the default ``mhcseqs`` data directory.
    auto_install : bool, optional
        If True and no local ``mhc-full-seqs.csv`` is found, automatically
        download the prebuilt catalog for the installed package version via
        :func:`install_catalog`. Default: False.
    """
    if path is not None:
        csv_path = Path(path)
    elif search_dir is None and data_dir is not None:
        candidate = resolve_data_dir(data_dir) / FULL_SEQS_CSV
        if candidate.is_file():
            csv_path = candidate
        elif auto_install:
            installed = install_catalog(data_dir=data_dir)
            csv_path = installed.sequences
        else:
            raise FileNotFoundError(
                f"{candidate} not found. Run 'mhcseqs data install catalog' (prebuilt release) or mhcseqs.build() / 'mhcseqs build' first."
            )
    else:
        try:
            csv_path = find_csv(FULL_SEQS_CSV, search_dir=search_dir, data_dir=data_dir)
        except FileNotFoundError:
            if not auto_install:
                raise
            installed = install_catalog(data_dir=data_dir)
            csv_path = installed.sequences

    resolved = csv_path.resolve()
    st = resolved.stat()
    cache_key = (resolved, st.st_mtime_ns, st.st_size)

    with _CATALOG_CACHE_LOCK:
        cached = _CATALOG_CACHE.get(cache_key)
        if cached is not None:
            _CATALOG_CACHE.move_to_end(cache_key)
            return cached

    catalog = AlleleCatalog.from_csv(resolved)
    with _CATALOG_CACHE_LOCK:
        _CATALOG_CACHE[cache_key] = catalog
        _CATALOG_CACHE.move_to_end(cache_key)
        while len(_CATALOG_CACHE) > _MAX_CACHED_CATALOGS:
            _CATALOG_CACHE.popitem(last=False)
    return catalog
