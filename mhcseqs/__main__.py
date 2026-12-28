# PYTHON_ARGCOMPLETE_OK
"""CLI entry point for mhcseqs.

Usage:
    mhcseqs build [--output-dir DIR] [--data-dir DIR] [--force-download]
    mhcseqs lookup ALLELE [--output-dir DIR] [--format {text,csv,tsv,json,fasta}] [--all] [--output PATH]
    mhcseqs ectodomain ALLELE [BETA] [--stalk-fallback {exact,wt_parent,gene_consensus,species_consensus}] [--align] [--format {text,json,fasta}]
    mhcseqs pseudoseq [ALLELE ...] [--region REGION] [--scope SCOPE] [--table | --list | --info REGION] [--format FMT]
    mhcseqs netmhc [ALLELE ...] [--input PATH | --audit TABLE] [-o PATH]
    mhcseqs align [--region REGION] [--scope SCOPE] [--mhc-class {I,II}] [--format {csv,tsv,fasta}]
    mhcseqs b2m [SPECIES] [--full] [--genus-fallback] [--align] [--list] [--format {text,json,fasta}]
    mhcseqs coreceptor [QUERY] [--species SPECIES] [--fallback {exact,genus,clade}] [--list] [--format {text,json,fasta}]
    mhcseqs data list [--details]
    mhcseqs data dirs
    mhcseqs data verify [--output-dir DIR]
    mhcseqs data install catalog [--version VERSION] [--include-raw] [--force]
    mhcseqs data install mhc-proteins [--version VERSION] [--with-sources] [--force]
    mhcseqs data path catalog [--version VERSION] [--json]
    mhcseqs data path mhc-proteins [--version VERSION]
    mhcseqs data refresh [--source imgt_hla|ipd_mhc]
    mhcseqs data clear [--source ...] [--built | --built-only]
    python -m mhcseqs build
    python -m mhcseqs lookup "HLA-A*02:01"
"""

from __future__ import annotations

import csv
import importlib
import io
import json
import os
import sys
from contextlib import contextmanager
from pathlib import Path
from typing import Any

import argcomplete

from .cli_help import HelpArgumentParser, style_status, style_table_header
from .version import __version__

LOOKUP_FORMATS = ("text", "csv", "tsv", "json", "fasta")
RECORD_FORMATS = ("text", "json", "fasta")
ALIGN_REGIONS = ("pocket", "groove_core", "binding_groove", "groove_surface", "groove", "ectodomain", "chain")
ALIGN_SCOPES = ("pan_class", "class_i", "class_ii")
ALIGN_FORMATS = ("csv", "tsv", "fasta")
PSEUDOSEQ_FORMATS = ("text", "fasta", "csv", "tsv", "json")
ALIGN_FASTA_COLUMNS = (
    "ectodomain_aligned",
    "groove_aligned",
    "groove_surface_aligned",
    "binding_groove_aligned",
    "groove_core_aligned",
    "pocket_aligned",
    "stalk_aligned",
    "groove1_aligned",
    "groove2_aligned",
    "b2m_alpha2_aligned",
    "alpha3_beta2_aligned",
)
ALIGN_FASTA_COLUMNS_BY_REGION: dict[str, tuple[str, ...]] = {
    "pocket": ("pocket_aligned",),
    "groove_core": ("groove_core_aligned",),
    "binding_groove": ("binding_groove_aligned",),
    "groove_surface": ("groove_surface_aligned",),
    "groove": (
        "groove_aligned",
        "groove_surface_aligned",
        "binding_groove_aligned",
        "groove_core_aligned",
        "pocket_aligned",
        "groove1_aligned",
        "groove2_aligned",
    ),
    "ectodomain": ALIGN_FASTA_COLUMNS,
    "chain": ("groove1_aligned", "groove2_aligned", "b2m_alpha2_aligned", "alpha3_beta2_aligned"),
}
STALK_FALLBACK_CHOICES = ("exact", "wt_parent", "gene_consensus", "species_consensus")
CORECEPTOR_FALLBACK_CHOICES = ("exact", "genus", "clade")
SOURCE_KEYS = ("imgt_hla", "ipd_mhc")
CATALOG_DATASET_NAME = "catalog"
MHC_PROTEIN_DATASET_NAME = "mhc-proteins"

_LAZY_ATTRS: dict[str, tuple[str, str]] = {
    "default_data_dir": (".", "default_data_dir"),
    "load_b2m_table": (".b2m", "load_b2m_table"),
    "lookup_b2m": (".b2m", "lookup_b2m"),
    "CatalogError": (".catalog", "CatalogError"),
    "CatalogNotInstalledError": (".catalog", "CatalogNotInstalledError"),
    "install_catalog": (".catalog", "install_catalog"),
    "load_catalog": (".catalog", "load_catalog"),
    "validate_catalog": (".catalog", "validate_catalog"),
    "list_coreceptors": (".coreceptors", "list_coreceptors"),
    "resolve_coreceptor": (".coreceptors", "resolve_coreceptor"),
    "align_c_domain_to_imgt": (".imgt_c_domain", "align_c_domain_to_imgt"),
    "align_ectodomain_to_imgt": (".imgt_c_domain", "align_ectodomain_to_imgt"),
    "IMGT_PAN_CLASS_HALF1_SLOTS": (".imgt", "IMGT_PAN_CLASS_HALF1_SLOTS"),
    "FULL_SEQS_CSV": (".datafiles", "FULL_SEQS_CSV"),
    "MERGE_REPORT": (".datafiles", "MERGE_REPORT"),
    "RAW_CSV": (".datafiles", "RAW_CSV"),
    "VALIDATION_REPORT": (".datafiles", "VALIDATION_REPORT"),
    "build_query_candidates": (".datafiles", "build_query_candidates"),
    "build_ranked_query_candidates": (".datafiles", "build_ranked_query_candidates"),
    "clear_data": (".datafiles", "clear"),
    "fasta_dir": (".datafiles", "fasta_dir"),
    "find_csv": (".datafiles", "find_csv"),
    "inventory": (".datafiles", "inventory"),
    "match_allele_row": (".datafiles", "match_allele_row"),
    "resolve_data_dir": (".datafiles", "resolve_data_dir"),
    "resolve_data_location": (".datafiles", "resolve_data_location"),
    "SOURCES": (".download", "SOURCES"),
    "download_all": (".download", "download_all"),
    "ProteinDatasetError": (".mhc_protein_dataset", "ProteinDatasetError"),
    "ProteinDatasetNotInstalledError": (".mhc_protein_dataset", "ProteinDatasetNotInstalledError"),
    "available_mhc_protein_dataset_versions": (".mhc_protein_dataset", "available_mhc_protein_dataset_versions"),
    "default_mhc_protein_dataset_version": (".mhc_protein_dataset", "default_mhc_protein_dataset_version"),
    "install_mhc_protein_dataset": (".mhc_protein_dataset", "install_mhc_protein_dataset"),
    "install_mhc_protein_source_bundle": (".mhc_protein_dataset", "install_mhc_protein_source_bundle"),
    "validate_mhc_protein_dataset": (".mhc_protein_dataset", "validate_mhc_protein_dataset"),
    "build_full_seqs": (".pipeline", "build_full_seqs"),
    "build_raw_index": (".pipeline", "build_raw_index"),
    "format_validation_report": (".validate", "format_validation_report"),
    "validate_build": (".validate", "validate_build"),
}


def _resolve(name: str) -> Any:
    """Resolve a lazily imported symbol while honoring test monkeypatches."""
    if name in globals():
        return globals()[name]
    return __getattr__(name)


def __getattr__(name: str) -> Any:
    if name in _LAZY_ATTRS:
        module_name, attr_name = _LAZY_ATTRS[name]
        module = importlib.import_module(module_name, __package__)
        value = getattr(module, attr_name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _manifest_dataset_versions() -> list[str]:
    """Read known dataset version strings directly from the packaged JSON manifest."""
    manifest_path = Path(__file__).with_name("mhc_protein_datasets.json")
    try:
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
        return list(payload.get("versions", ()))
    except OSError:
        return []


def complete_lookup_allele(prefix: str, parsed_args: Any = None, **kwargs: Any) -> list[str]:
    """Complete allele names locally from a built mhc-full-seqs.csv when available.

    Never touches the network and caps returned matches for snappy Tab completion.
    """
    output_dir = getattr(parsed_args, "output_dir", None) if parsed_args is not None else None
    try:
        csv_path = _resolve("find_csv")(_resolve("FULL_SEQS_CSV"), search_dir=output_dir)
    except FileNotFoundError:
        return []
    needle = prefix.upper()
    matches: list[str] = []
    try:
        with open(csv_path, "r", encoding="utf-8") as handle:
            header = handle.readline()
            if not header:
                return []
            for line in handle:
                allele = line.split(",", 1)[0].strip().strip('"')
                if allele and allele.upper().startswith(needle):
                    matches.append(allele)
                    if len(matches) >= 200:
                        break
    except OSError:
        return []
    return matches


def complete_b2m_species(prefix: str, parsed_args: Any = None, **kwargs: Any) -> list[str]:
    """Complete B2M species keys directly from bundled ``b2m_sequences.csv``."""
    csv_path = Path(__file__).with_name("b2m_sequences.csv")
    needle = prefix.casefold()
    matches: list[str] = []
    try:
        with open(csv_path, "r", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                key = (row.get("species_key") or "").strip()
                if key and key.casefold().startswith(needle):
                    matches.append(key)
                    if len(matches) >= 200:
                        break
    except OSError:
        return []
    return matches


def complete_coreceptor_query(prefix: str, parsed_args: Any = None, **kwargs: Any) -> list[str]:
    """Complete coreceptor queries directly from bundled ``coreceptor_sequences.csv``."""
    csv_path = Path(__file__).with_name("coreceptor_sequences.csv")
    needle = prefix.casefold()
    seen: set[str] = set()
    candidates: list[str] = []
    try:
        with open(csv_path, "r", encoding="utf-8") as handle:
            receptors_by_sp: dict[str, set[str]] = {}
            for row in csv.DictReader(handle):
                sp = (row.get("species_key") or "").strip()
                rec = (row.get("receptor") or "").strip()
                if sp and rec:
                    receptors_by_sp.setdefault(sp, set()).add(rec)
            for sp, recs in sorted(receptors_by_sp.items()):
                if "CD8A" in recs and "CD8B" in recs:
                    candidates.append(f"{sp}_CD8ab")
                if "KLRC1" in recs and "KLRD1" in recs:
                    candidates.append(f"{sp}_NKG2A_CD94")
                if "KLRC2" in recs and "KLRD1" in recs:
                    candidates.append(f"{sp}_NKG2C_CD94")
                for rec in sorted(recs):
                    candidates.append(f"{sp}_{rec}")
    except OSError:
        return []
    matches: list[str] = []
    for item in candidates:
        if item.casefold().startswith(needle) and item not in seen:
            seen.add(item)
            matches.append(item)
            if len(matches) >= 200:
                break
    return matches


def write_cli_output(rendered: str, output_path: Path | None) -> None:
    """Write CLI output to *output_path* if given, otherwise to stdout."""
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(rendered, encoding="utf-8")
    else:
        sys.stdout.write(rendered)


def format_ectodomain_result(rec: Any, fmt: str = "text", *, alignment: Any = None) -> str:
    """Format a resolved :class:`EctodomainRecord` (optionally with pan-class IMGT alignment)."""
    if alignment is not None:
        feats = alignment.to_pan_class_features()
        if fmt == "json":
            payload = {
                **rec.to_dict(),
                "pan_class_imgt": {
                    "groove_seq": feats["groove_seq"],
                    "groove_surface_seq": feats["groove_surface_seq"],
                    "binding_groove_seq": feats["binding_groove_seq"],
                    "groove_core_seq": feats["groove_core_seq"],
                    "b2m_alpha2_seq": feats["b2m_alpha2_seq"],
                    "alpha3_beta2_seq": feats["alpha3_beta2_seq"],
                    "stalk_seq": feats["stalk_seq"],
                    "ectodomain_seq": feats["seq"],
                    "pocket_seq": feats["pocket_seq"],
                    "coreceptor_seq": feats["coreceptor_seq"],
                    "insertion_counts": list(feats["insertion_counts"]),
                },
            }
            return json.dumps(payload, indent=2) + "\n"
        if fmt == "fasta":
            allele_id = rec.allele.replace(" ", "_")
            g_seq = feats["groove_seq"]
            half1_len = len(_resolve("IMGT_PAN_CLASS_HALF1_SLOTS"))
            entries = (
                ("HALF1", g_seq[:half1_len]),
                ("HALF2", g_seq[half1_len:]),
                ("B2M_ALPHA2", feats["b2m_alpha2_seq"]),
                ("ALPHA3_BETA2", feats["alpha3_beta2_seq"]),
            )
            lines = [f">{allele_id}|{role} class={rec.mhc_class} frame=pan_class_imgt len={len(seq)}\n{seq}" for role, seq in entries]
            return "\n".join(lines) + "\n"
        if fmt == "text":
            base = format_ectodomain_result(rec, fmt="text", alignment=None).rstrip("\n")
            extra = [
                f"pan_class_groove ({len(feats['groove_seq'])} slots): {feats['groove_seq']}",
                f"pan_class_groove_surface ({len(feats['groove_surface_seq'])} slots): {feats['groove_surface_seq']}",
                f"pan_class_binding_groove ({len(feats['binding_groove_seq'])} slots): {feats['binding_groove_seq']}",
                f"pan_class_groove_core ({len(feats['groove_core_seq'])} slots): {feats['groove_core_seq']}",
                f"pan_class_b2m_alpha2 ({len(feats['b2m_alpha2_seq'])} slots): {feats['b2m_alpha2_seq']}",
                f"pan_class_alpha3_beta2 ({len(feats['alpha3_beta2_seq'])} slots): {feats['alpha3_beta2_seq']}",
                f"pan_class_pocket ({len(feats['pocket_seq'])} slots): {feats['pocket_seq']}",
                f"pan_class_coreceptor ({len(feats['coreceptor_seq'])} slots): {feats['coreceptor_seq']}",
            ]
            return base + "\n" + "\n".join(extra) + "\n"
        raise ValueError(f"Unsupported ectodomain format: {fmt!r}")

    if fmt == "json":
        return json.dumps(rec.to_dict(), indent=2) + "\n"

    if fmt == "fasta":
        allele_id = rec.allele.replace(" ", "_")
        domain_entries = (
            ("groove1", rec.groove1, "exact", rec.allele),
            ("groove2", rec.groove2, "exact", rec.allele),
            ("stalk1", rec.stalk1, rec.stalk1_source, rec.stalk1_allele),
            ("stalk2", rec.stalk2, rec.stalk2_source, rec.stalk2_allele),
        )
        records = []
        for domain, seq, src, src_allele in domain_entries:
            if not seq:
                continue
            meta = [
                f"class={rec.mhc_class}",
                f"domain={domain}",
                f"source={src}",
            ]
            if src_allele:
                meta.append(f"from={src_allele.replace(' ', '_')}")
            records.append(f">{allele_id}|{domain} {' '.join(meta)}\n{seq}")
        return "\n".join(records) + "\n"

    if fmt == "text":
        lines = [
            f"allele: {rec.allele}",
            f"mhc_class: {rec.mhc_class}",
            f"species: {rec.species}",
            f"species_category: {rec.species_category}",
            f"is_complete: {rec.is_complete}",
            f"stalk_source: {rec.stalk_source}",
            f"stalk1_source: {rec.stalk1_source}" + (f" ({rec.stalk1_allele})" if rec.stalk1_allele else ""),
            f"stalk2_source: {rec.stalk2_source}" + (f" ({rec.stalk2_allele})" if rec.stalk2_allele else ""),
        ]
        if rec.mutations:
            lines.append(f"mutations: {', '.join(rec.mutations)}")
        lines.extend(
            [
                f"groove1 ({len(rec.groove1)} aa): {rec.groove1}",
                f"groove2 ({len(rec.groove2)} aa): {rec.groove2}",
                f"stalk1 ({len(rec.stalk1)} aa): {rec.stalk1}",
                f"stalk2 ({len(rec.stalk2)} aa): {rec.stalk2}",
            ]
        )
        return "\n".join(lines) + "\n"

    raise ValueError(f"Unsupported ectodomain format: {fmt!r}")


def format_b2m_record(rec: Any, *, fmt: str = "text", full: bool = False, alignment: Any = None) -> str:
    """Format a single :class:`B2MRecord` in text, JSON, or FASTA."""
    payload = {
        "allele": rec.allele,
        "species_key": rec.species_key,
        "species": rec.species,
        "organism": rec.organism,
        "organism_id": rec.organism_id,
        "species_category": rec.species_category,
        "uniprot_accession": rec.uniprot_accession,
        "signal_end": rec.signal_end,
        "is_fragment": rec.is_fragment,
        "signal_evidence": rec.signal_evidence,
        "signal_evidence_source": rec.signal_evidence_source,
        "mature_sequence": rec.mature_sequence,
        "sequence": rec.sequence,
    }
    if alignment is not None:
        payload["imgt_c_domain_seq"] = alignment.fixed_seq
        payload["imgt_c_domain_a3m"] = alignment.a3m_seq
        payload["imgt_c_domain_role"] = alignment.pan_class_role
    if fmt == "json":
        return json.dumps(payload, indent=2) + "\n"
    if fmt == "fasta":
        if alignment is not None:
            return (
                f">{rec.allele}|{rec.uniprot_accession}|B2M_ALPHA2 "
                f"species={rec.species.replace(' ', '_')} frame=imgt_c_domain len={len(alignment.fixed_seq)}\n{alignment.fixed_seq}\n"
            )
        seq = rec.sequence if full else rec.mature_sequence
        region = "precursor" if full else "mature"
        return (
            f">{rec.allele}|{rec.uniprot_accession} species={rec.species.replace(' ', '_')} category={rec.species_category} region={region}\n{seq}\n"
        )
    if fmt == "text":
        lines = [
            f"allele: {rec.allele}",
            f"species: {rec.species}",
            f"species_key: {rec.species_key}",
            f"species_category: {rec.species_category}",
            f"uniprot_accession: {rec.uniprot_accession}",
            f"organism_id: {rec.organism_id}",
            f"signal_end: {rec.signal_end}",
            f"is_fragment: {rec.is_fragment}",
            f"mature_sequence ({len(rec.mature_sequence)} aa): {rec.mature_sequence}",
            f"sequence ({len(rec.sequence)} aa): {rec.sequence}",
        ]
        if alignment is not None:
            lines.append(f"imgt_c_domain_b2m_alpha2 ({len(alignment.fixed_seq)} slots): {alignment.fixed_seq}")
        return "\n".join(lines) + "\n"
    raise ValueError(f"Unsupported b2m format: {fmt!r}")


def format_b2m_list(records: list[Any], *, fmt: str = "text", full: bool = False, color_stream: Any = None) -> str:
    """Format a list of :class:`B2MRecord` rows in text, JSON, or FASTA."""
    if fmt == "json":
        payload = [
            {
                "allele": r.allele,
                "species_key": r.species_key,
                "species": r.species,
                "organism_id": r.organism_id,
                "species_category": r.species_category,
                "uniprot_accession": r.uniprot_accession,
                "signal_end": r.signal_end,
                "is_fragment": r.is_fragment,
                "mature_len": len(r.mature_sequence),
                "mature_sequence": r.mature_sequence,
                "sequence": r.sequence,
            }
            for r in records
        ]
        return json.dumps(payload, indent=2) + "\n"
    if fmt == "fasta":
        region = "precursor" if full else "mature"
        lines = []
        for r in records:
            seq = r.sequence if full else r.mature_sequence
            lines.append(
                f">{r.allele}|{r.uniprot_accession} species={r.species.replace(' ', '_')} category={r.species_category} region={region}\n{seq}"
            )
        return "\n".join(lines) + ("\n" if lines else "")
    if fmt == "text":
        rows = [
            (
                r.species_key,
                r.uniprot_accession,
                str(len(r.mature_sequence)),
                r.species_category,
                r.species,
            )
            for r in records
        ]
        headers = ("SPECIES_KEY", "ACCESSION", "MATURE_LEN", "CATEGORY", "SPECIES")
        widths = [max(len(headers[i]), *(len(row[i]) for row in rows)) if rows else len(headers[i]) for i in range(5)]
        header_line = "  ".join(h.ljust(widths[i]) for i, h in enumerate(headers)).rstrip()
        if color_stream is not None:
            header_line = style_table_header(header_line, color_stream)
        out_lines = [header_line]
        for row in rows:
            out_lines.append("  ".join(val.ljust(widths[i]) for i, val in enumerate(row)).rstrip())
        return "\n".join(out_lines) + "\n"
    raise ValueError(f"Unsupported b2m format: {fmt!r}")


def format_coreceptor_complex(comp: Any, *, fmt: str = "text") -> str:
    """Format a resolved :class:`CoreceptorComplex` in text, JSON, or FASTA."""
    if fmt == "json":
        return json.dumps(comp.to_dict(), indent=2) + "\n"
    if fmt == "fasta":
        records = []
        base_ids = [
            f"{chain_rec.species_key}|{chain_name}|{chain_rec.uniprot_accession}" for chain_name, chain_rec in zip(comp.chain_names, comp.chains)
        ]
        id_counts: dict[str, int] = {}
        for bid in base_ids:
            id_counts[bid] = id_counts.get(bid, 0) + 1
        seen_ids: dict[str, int] = {}
        for idx, (chain_name, chain_rec, seq) in enumerate(zip(comp.chain_names, comp.chains, comp.sequences)):
            src = comp.chain_match_sources[idx] if idx < len(comp.chain_match_sources) else comp.match_source
            bid = base_ids[idx]
            if id_counts[bid] > 1:
                copy_num = seen_ids.get(bid, 0) + 1
                seen_ids[bid] = copy_num
                fasta_id = f"{chain_rec.species_key}|{chain_name}_{copy_num}|{chain_rec.uniprot_accession}"
            else:
                fasta_id = bid
            header = f">{fasta_id} complex={comp.name} species={chain_rec.species.replace(' ', '_')} match_source={src} topology={chain_rec.topology}"
            records.append(f"{header}\n{seq}")
        return "\n".join(records) + "\n"
    if fmt == "text":
        lines = [
            f"name: {comp.name}",
            f"species: {comp.species}",
            f"species_key: {comp.species_key}",
            f"species_category: {comp.species_category}",
            f"match_source: {comp.match_source}",
        ]
        if comp.match_source != "exact" and comp.queried_species:
            lines.append(f"queried_species: {comp.queried_species}")
        for idx, (chain_name, chain_rec, seq) in enumerate(zip(comp.chain_names, comp.chains, comp.sequences)):
            src = comp.chain_match_sources[idx] if idx < len(comp.chain_match_sources) else comp.match_source
            lines.append(
                f"chain{idx + 1}: {chain_name} "
                f"(uniprot={chain_rec.uniprot_accession}, species={chain_rec.species}, "
                f"topology={chain_rec.topology}, span={chain_rec.ectodomain_start}-{chain_rec.ectodomain_end}, "
                f"match_source={src})"
            )
            lines.append(f"  ectodomain ({len(seq)} aa): {seq}")
        return "\n".join(lines) + "\n"
    raise ValueError(f"Unsupported coreceptor format: {fmt!r}")


def format_coreceptor_list(records: list[Any], *, fmt: str = "text", color_stream: Any = None) -> str:
    """Format a list of :class:`CoreceptorRecord` entries in text, JSON, or FASTA."""
    if fmt == "json":
        payload = [
            {
                "receptor": r.receptor,
                "receptor_alias": r.receptor_alias,
                "species_key": r.species_key,
                "species": r.species,
                "organism_id": r.organism_id,
                "species_category": r.species_category,
                "uniprot_accession": r.uniprot_accession,
                "topology": r.topology,
                "is_reviewed": r.is_reviewed,
                "ectodomain_start": r.ectodomain_start,
                "ectodomain_end": r.ectodomain_end,
                "ectodomain_len": len(r.ectodomain_sequence),
                "ectodomain_sequence": r.ectodomain_sequence,
            }
            for r in records
        ]
        return json.dumps(payload, indent=2) + "\n"
    if fmt == "fasta":
        lines = [
            (
                f">{r.species_key}|{r.receptor}|{r.uniprot_accession} "
                f"species={r.species.replace(' ', '_')} topology={r.topology} "
                f"span={r.ectodomain_start}-{r.ectodomain_end}\n{r.ectodomain_sequence}"
            )
            for r in records
        ]
        return "\n".join(lines) + ("\n" if lines else "")
    if fmt == "text":
        rows = [
            (
                r.species_key,
                r.receptor,
                r.uniprot_accession,
                str(len(r.ectodomain_sequence)),
                r.topology,
                r.species,
            )
            for r in records
        ]
        headers = ("SPECIES_KEY", "RECEPTOR", "ACCESSION", "ECTO_LEN", "TOPOLOGY", "SPECIES")
        widths = [max(len(headers[i]), *(len(row[i]) for row in rows)) if rows else len(headers[i]) for i in range(6)]
        header_line = "  ".join(h.ljust(widths[i]) for i, h in enumerate(headers)).rstrip()
        if color_stream is not None:
            header_line = style_table_header(header_line, color_stream)
        out_lines = [header_line]
        for row in rows:
            out_lines.append("  ".join(val.ljust(widths[i]) for i, val in enumerate(row)).rstrip())
        return "\n".join(out_lines) + "\n"
    raise ValueError(f"Unsupported coreceptor format: {fmt!r}")


def cmd_ectodomain(args):
    dd = _cli_data_dir(create=False)
    try:
        csv_path = _resolve("find_csv")(
            _resolve("FULL_SEQS_CSV"),
            search_dir=args.output_dir,
            data_dir=dd,
        )
    except FileNotFoundError:
        print(
            "No built CSVs found. Run 'mhcseqs data install catalog' or 'mhcseqs build' first.",
            file=sys.stderr,
        )
        sys.exit(1)

    catalog = _resolve("load_catalog")(csv_path)
    try:
        rec = catalog.resolve_ectodomain(
            args.allele,
            args.beta,
            mutations=tuple(args.mutations or ()),
            allow_default_dra=not args.no_default_dra,
            stalk_fallback=args.stalk_fallback,
            stalk1=args.stalk1,
            stalk2=args.stalk2,
            b2m_species=args.b2m_species,
            allow_b2m_genus_fallback=not args.no_b2m_genus_fallback,
        )
    except (KeyError, ValueError) as exc:
        msg = exc.args[0] if exc.args else str(exc)
        print(f"error: {msg}", file=sys.stderr)
        sys.exit(1)

    alignment = _resolve("align_ectodomain_to_imgt")(rec) if getattr(args, "align", False) else None
    rendered = format_ectodomain_result(rec, fmt=args.format, alignment=alignment)
    write_cli_output(rendered, args.output)


def format_aligned_rows(
    rows: list[dict[str, Any]],
    *,
    fmt: str = "csv",
    region: str = "groove",
    column: str | None = None,
) -> str:
    """Format aligned catalog rows as CSV, TSV, or FASTA."""
    if fmt in ("csv", "tsv"):
        if not rows:
            return ""
        delimiter = "\t" if fmt == "tsv" else ","
        buf = io.StringIO()
        fieldnames = list(rows[0].keys())
        writer = csv.DictWriter(buf, fieldnames=fieldnames, delimiter=delimiter, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        return buf.getvalue()
    if fmt == "fasta":
        valid_cols = ALIGN_FASTA_COLUMNS_BY_REGION.get(region, ALIGN_FASTA_COLUMNS)
        if column:
            if column not in valid_cols:
                raise ValueError(f"--column {column!r} is not available for region {region!r} (valid: {', '.join(valid_cols)}).")
            cols = (column,)
        elif region == "ectodomain":
            cols = ("ectodomain_aligned",)
        elif region in ("pocket", "groove_core", "binding_groove", "groove_surface", "groove"):
            cols = (f"{region}_aligned",)
        else:
            cols = ("groove1_aligned", "groove2_aligned", "b2m_alpha2_aligned", "alpha3_beta2_aligned")
        lines: list[str] = []
        for row in rows:
            ident = str(row.get("allele") or "unknown").replace(" ", "_")
            for col in cols:
                seq = str(row.get(col) or "")
                if not seq:
                    continue
                lines.append(f">{ident}|{col}\n{seq}")
        return "\n".join(lines) + ("\n" if lines else "")
    raise ValueError(f"Unsupported align format: {fmt!r}")


def cmd_align(args):
    if args.column is not None:
        valid_cols = ALIGN_FASTA_COLUMNS_BY_REGION.get(args.region, ALIGN_FASTA_COLUMNS)
        if args.column not in valid_cols:
            print(
                f"error: --column {args.column!r} is not available for region {args.region!r} (valid: {', '.join(valid_cols)}).",
                file=sys.stderr,
            )
            sys.exit(2)

    dd = _cli_data_dir(create=False)
    try:
        csv_path = _resolve("find_csv")(
            _resolve("FULL_SEQS_CSV"),
            search_dir=args.output_dir,
            data_dir=dd,
        )
    except FileNotFoundError:
        print(
            "No built CSVs found. Run 'mhcseqs data install catalog' or 'mhcseqs build' first.",
            file=sys.stderr,
        )
        sys.exit(1)

    catalog = _resolve("load_catalog")(csv_path)
    try:
        rows = list(
            catalog.iter_aligned(
                region=args.region,
                scope=args.scope,
                include_b2m=args.include_b2m,
                mhc_class=args.mhc_class,
                chain=args.chain,
                species=args.species,
                species_category=args.species_category,
                source=args.source,
                gene=args.gene,
                functional_only=args.functional_only,
                complete_only=args.complete_only,
                stalk_fallback=args.stalk_fallback,
                allow_b2m_genus_fallback=not args.no_b2m_genus_fallback,
                class_ii_pairs=tuple(args.pairs or ()),
            )
        )
    except (KeyError, ValueError) as exc:
        msg = exc.args[0] if exc.args else str(exc)
        print(f"error: {msg}", file=sys.stderr)
        sys.exit(1)

    if not rows:
        print("No matching catalog entries to align.", file=sys.stderr)
        sys.exit(1)

    rendered = format_aligned_rows(rows, fmt=args.format, region=args.region, column=args.column)
    write_cli_output(rendered, args.output)


def cmd_netmhc(args):
    from .catalog import CatalogError, load_catalog
    from .netmhc import audit_netmhc, netmhc_pseudoseq

    try:
        if args.audit:
            if args.alleles or args.input or args.require_complete:
                raise ValueError("--audit retains all rows and cannot be combined with queries, --input or --require-complete")
            if args.output is not None and args.output.resolve() == args.audit.resolve():
                raise ValueError("The audit output must differ from the input reference table")
            frame = audit_netmhc(args.audit, catalog=load_catalog(search_dir=args.output_dir))
            write_cli_output(frame.to_csv(sep="\t", index=False), args.output)
            return
        names = list(args.alleles)
        if args.input:
            names.extend(line.strip() for line in args.input.read_text().splitlines() if line.strip())
        if not names:
            raise ValueError("Provide allele or pair IDs as arguments or via --input")
        if any(len(name.split()) != 1 or name != name.strip() for name in names):
            raise ValueError("Expected one identifier without whitespace per line")
        if len(set(names)) != len(names):
            raise ValueError("Duplicate allele or pair ID")
        catalog = load_catalog(search_dir=args.output_dir)
        lines = [f"{name}\t{netmhc_pseudoseq(name, catalog=catalog, require_complete=args.require_complete)}\n" for name in names]
        write_cli_output("".join(lines), args.output)
    except (CatalogError, KeyError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(2)


def cmd_pseudoseq(args):
    from .pseudosequences import get_pseudoseq, list_pseudoseqs

    if args.list:
        try:
            specs = list_pseudoseqs(scope=args.scope, include_baselines=not args.no_baselines)
        except ValueError as exc:
            print(f"error: {exc}", file=sys.stderr)
            sys.exit(2)
        if args.format == "json":
            payload = [
                {
                    "id": p.id,
                    "name": str(p.name),
                    "scope": str(p.scope),
                    "length": len(p),
                    "is_baseline": p.is_baseline,
                    "description": p.description,
                }
                for p in specs
            ]
            write_cli_output(json.dumps(payload, indent=2) + "\n", args.output)
            return
        if args.format in ("csv", "tsv"):
            buf = io.StringIO()
            writer = csv.writer(buf, delimiter="\t" if args.format == "tsv" else ",")
            writer.writerow(["id", "name", "scope", "length", "is_baseline", "description"])
            for p in specs:
                writer.writerow([p.id, str(p.name), str(p.scope), len(p), p.is_baseline, p.description])
            write_cli_output(buf.getvalue(), args.output)
            return
        lines = [f"{'ID':24s} {'SCOPE':10s} {'LEN':>4s}  DESCRIPTION"]
        for p in specs:
            lines.append(f"{p.id:24s} {str(p.scope):10s} {len(p):4d}  {p.description}")
        write_cli_output("\n".join(lines) + "\n", args.output)
        return

    if args.info is not None:
        try:
            spec = get_pseudoseq(args.info, scope=args.scope)
        except ValueError as exc:
            print(f"error: {exc}", file=sys.stderr)
            sys.exit(2)
        if args.format == "json":
            write_cli_output(json.dumps(spec.to_dict(), indent=2) + "\n", args.output)
            return
        if args.format in ("csv", "tsv"):
            buf = io.StringIO()
            writer = csv.writer(buf, delimiter="\t" if args.format == "tsv" else ",")
            writer.writerow(
                [
                    "index",
                    "pan_index",
                    "domain",
                    "imgt_pos",
                    "structural_element",
                    "class_i_mature_pos",
                    "class_ii_alpha_mature_pos",
                    "class_ii_beta_mature_pos",
                    "tags",
                ]
            )
            for pos in spec.positions:
                writer.writerow(
                    [
                        pos.index,
                        pos.pan_index,
                        pos.domain,
                        pos.imgt_pos,
                        pos.structural_element,
                        "" if pos.class_i_mature_pos is None else pos.class_i_mature_pos,
                        "" if pos.class_ii_alpha_mature_pos is None else pos.class_ii_alpha_mature_pos,
                        "" if pos.class_ii_beta_mature_pos is None else pos.class_ii_beta_mature_pos,
                        ";".join(pos.tags),
                    ]
                )
            write_cli_output(buf.getvalue(), args.output)
            return
        lines = [
            f"{spec.id} ({spec.scope}, {len(spec)} aa): {spec.description}",
            f"{'IDX':>3s} {'PAN':>3s} {'DOMAIN':8s} {'IMGT':5s} {'ELEMENT':10s} {'C1':>4s} {'C2A':>4s} {'C2B':>4s}  TAGS",
        ]
        for pos in spec.positions:
            c1 = "-" if pos.class_i_mature_pos is None else str(pos.class_i_mature_pos)
            c2a = "-" if pos.class_ii_alpha_mature_pos is None else str(pos.class_ii_alpha_mature_pos)
            c2b = "-" if pos.class_ii_beta_mature_pos is None else str(pos.class_ii_beta_mature_pos)
            lines.append(
                f"{pos.index:3d} {pos.pan_index:3d} {pos.domain:8s} {pos.imgt_pos:5s} "
                f"{pos.structural_element:10s} {c1:>4s} {c2a:>4s} {c2b:>4s}  {', '.join(pos.tags)}"
            )
        write_cli_output("\n".join(lines) + "\n", args.output)
        return

    if args.table:
        if args.beta is not None or args.mutations:
            print("error: --table cannot be combined with --beta or --mutation; pass inline pairs/mutants directly.", file=sys.stderr)
            sys.exit(2)
        dd = _cli_data_dir(create=False)
        try:
            csv_path = _resolve("find_csv")(
                _resolve("FULL_SEQS_CSV"),
                search_dir=args.output_dir,
                data_dir=dd,
            )
        except FileNotFoundError:
            print(
                "No built CSVs found. Run 'mhcseqs data install catalog' or 'mhcseqs build' first.",
                file=sys.stderr,
            )
            sys.exit(1)

        catalog = _resolve("load_catalog")(csv_path)
        try:
            df = catalog.pseudoseqs_dataframe(
                args.alleles or None,
                scope=args.scope or "pan_class",
                include_baselines=not args.no_baselines,
                mhc_class=args.mhc_class,
                species=args.species,
                gene=args.gene,
                functional_only=args.functional_only,
                complete_only=args.complete_only,
                allow_default_dra=not args.no_default_dra,
            )
        except (KeyError, ValueError) as exc:
            msg = exc.args[0] if exc.args else str(exc)
            print(f"error: {msg}", file=sys.stderr)
            sys.exit(1)

        fmt = args.format
        if fmt == "fasta":
            print("error: --table does not support --format fasta; use csv, tsv, json, or text.", file=sys.stderr)
            sys.exit(2)
        if fmt == "json":
            write_cli_output(json.dumps(df.to_dict(orient="records"), indent=2) + "\n", args.output)
        elif fmt in ("csv", "tsv"):
            sep = "\t" if fmt == "tsv" else ","
            write_cli_output(df.to_csv(index=False, sep=sep), args.output)
        else:
            write_cli_output(df.to_csv(index=False, sep="\t"), args.output)
        return

    if not args.alleles:
        print("error: specify one or more alleles, --table, --list, or --info REGION.", file=sys.stderr)
        sys.exit(2)

    try:
        spec = get_pseudoseq(args.region, scope=args.scope)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(2)

    if args.beta is not None and len(args.alleles) != 1:
        print("error: --beta can only be used with a single alpha allele.", file=sys.stderr)
        sys.exit(2)

    dd = _cli_data_dir(create=False)
    try:
        csv_path = _resolve("find_csv")(
            _resolve("FULL_SEQS_CSV"),
            search_dir=args.output_dir,
            data_dir=dd,
        )
    except FileNotFoundError:
        print(
            "No built CSVs found. Run 'mhcseqs data install catalog' or 'mhcseqs build' first.",
            file=sys.stderr,
        )
        sys.exit(1)

    catalog = _resolve("load_catalog")(csv_path)
    try:
        if args.beta is not None or args.mutations:
            results = {}
            for allele in args.alleles:
                label = f"{allele}/{args.beta}" if args.beta else allele
                results[label] = catalog.pseudoseq(
                    allele,
                    spec,
                    beta=args.beta,
                    mutations=tuple(args.mutations or ()),
                    allow_default_dra=not args.no_default_dra,
                )
        else:
            results = catalog.pseudoseqs(
                args.alleles,
                spec,
                allow_default_dra=not args.no_default_dra,
            )
    except (KeyError, ValueError) as exc:
        msg = exc.args[0] if exc.args else str(exc)
        print(f"error: {msg}", file=sys.stderr)
        sys.exit(1)

    if args.format == "json":
        payload = {
            "pseudoseq": spec.id,
            "scope": spec.scope,
            "length": len(spec),
            "sequences": results,
        }
        write_cli_output(json.dumps(payload, indent=2) + "\n", args.output)
    elif args.format == "fasta":
        lines = [f">{allele.replace(' ', '_')}\n{seq}" for allele, seq in results.items()]
        write_cli_output("\n".join(lines) + "\n", args.output)
    elif args.format in ("csv", "tsv"):
        buf = io.StringIO()
        writer = csv.writer(buf, delimiter="\t" if args.format == "tsv" else ",")
        writer.writerow(["allele", "pseudoseq", "scope", "length", "sequence"])
        for allele, seq in results.items():
            writer.writerow([allele, spec.id, spec.scope, len(spec), seq])
        write_cli_output(buf.getvalue(), args.output)
    else:
        if len(results) == 1:
            seq = next(iter(results.values()))
            write_cli_output(seq + "\n", args.output)
        else:
            lines = [f"{allele}\t{seq}" for allele, seq in results.items()]
            write_cli_output("\n".join(lines) + "\n", args.output)


def cmd_b2m(args):
    if args.list:
        table = _resolve("load_b2m_table")()
        records = sorted(table.values(), key=lambda r: (r.species_category, r.species_key))
        if args.category:
            cat = args.category.strip().casefold()
            records = [r for r in records if r.species_category.casefold() == cat]
        rendered = format_b2m_list(records, fmt=args.format, full=args.full, color_stream=None if args.output else sys.stdout)
        write_cli_output(rendered, args.output)
        return

    if not args.species:
        print("error: provide a species name/alias or pass --list", file=sys.stderr)
        sys.exit(1)

    rec = _resolve("lookup_b2m")(args.species, allow_genus_fallback=args.genus_fallback)
    if rec is None:
        hint = "" if args.genus_fallback else " (retry with --genus-fallback for same-genus matches)"
        print(f"No curated B2M entry found for '{args.species}'{hint}", file=sys.stderr)
        sys.exit(1)

    alignment = _resolve("align_c_domain_to_imgt")(rec.mature_sequence, "B2M") if getattr(args, "align", False) else None
    rendered = format_b2m_record(rec, fmt=args.format, full=args.full, alignment=alignment)
    write_cli_output(rendered, args.output)


def cmd_coreceptor(args):
    if args.list:
        records = _resolve("list_coreceptors")(species=args.species, receptor=args.receptor)
        rendered = format_coreceptor_list(records, fmt=args.format, color_stream=None if args.output else sys.stdout)
        write_cli_output(rendered, args.output)
        return

    if not args.query:
        print("error: provide a coreceptor query (e.g. 'human_CD8ab') or pass --list", file=sys.stderr)
        sys.exit(1)

    try:
        comp = _resolve("resolve_coreceptor")(
            args.query,
            species=args.species,
            fallback=args.fallback,
        )
    except (KeyError, ValueError) as exc:
        msg = exc.args[0] if exc.args else str(exc)
        print(f"error: {msg}", file=sys.stderr)
        sys.exit(1)

    rendered = format_coreceptor_complex(comp, fmt=args.format)
    write_cli_output(rendered, args.output)


def cmd_build(args):
    dd = Path(_resolve("default_data_dir")())
    out_dir: Path = args.output_dir or dd
    data_dir: Path = args.data_dir or _resolve("fasta_dir")(dd)
    sources = _resolve("SOURCES")

    print("=" * 60)
    print("Step 1/4: Downloading FASTA source files")
    print("=" * 60)
    paths = _resolve("download_all")(data_dir, force=args.force_download)
    print()

    fasta_inputs = [
        (paths["imgt_hla"], sources["imgt_hla"]["label"]),
        (paths["ipd_mhc"], sources["ipd_mhc"]["label"]),
    ]

    raw_csv = out_dir / _resolve("RAW_CSV")
    print("=" * 60)
    print("Step 2/4: Building raw sequence index")
    print("=" * 60)
    raw_stats = _resolve("build_raw_index")(fasta_inputs, raw_csv)
    print(f"  Raw index: {json.dumps(raw_stats, indent=2)}")
    print(f"  -> {raw_csv}")
    print()

    full_csv = out_dir / _resolve("FULL_SEQS_CSV")
    report_path = out_dir / _resolve("MERGE_REPORT")
    print("=" * 60)
    print("Step 3/4: Selecting two-field representatives + groove extraction")
    print("=" * 60)
    full_stats = _resolve("build_full_seqs")(raw_csv, full_csv, report_path=report_path)
    print(f"  Full seqs: {json.dumps(full_stats, indent=2)}")
    print(f"  -> {full_csv}")
    print(f"  -> {report_path}")
    print()

    print("=" * 60)
    print("Step 4/4: Validation sanity checks")
    print("=" * 60)
    warnings, val_stats = _resolve("validate_build")(raw_csv, full_csv)
    report = _resolve("format_validation_report")(warnings, val_stats)
    print(report)
    validation_path = out_dir / _resolve("VALIDATION_REPORT")
    with open(validation_path, "w", encoding="utf-8") as f:
        f.write(report + "\n")
    print(f"  -> {validation_path}")
    print()

    # A local build supersedes any previously installed release manifest in out_dir.
    from .catalog import CATALOG_MANIFEST_FILENAME

    (out_dir / CATALOG_MANIFEST_FILENAME).unlink(missing_ok=True)

    print("=" * 60)
    print("Done!")
    print(f"  {raw_csv}")
    print(f"  {full_csv}")
    print(f"  {report_path}")
    print(f"  {validation_path}")


def format_lookup_results(
    matches: list[tuple[str, dict[str, str]]],
    fmt: str = "text",
) -> str:
    """Format matched lookup rows in the requested output format.

    All formats emit full sequences without truncation.
    """
    if fmt == "text":
        blocks = []
        for csv_name, row in matches:
            lines = [f"--- {csv_name} ---"]
            for k, v in row.items():
                lines.append(f"  {k}: {v}")
            blocks.append("\n".join(lines))
        return "\n\n".join(blocks) + "\n"

    if fmt == "json":
        payload = [{"csv": csv_name, **row} for csv_name, row in matches]
        return json.dumps(payload, indent=2) + "\n"

    if fmt in ("csv", "tsv"):
        buf = io.StringIO()
        fieldnames = ["csv"]
        seen_fields = {"csv"}
        for _, row in matches:
            for key in row:
                if key not in seen_fields:
                    seen_fields.add(key)
                    fieldnames.append(key)
        delimiter = "\t" if fmt == "tsv" else ","
        writer = csv.DictWriter(
            buf,
            fieldnames=fieldnames,
            delimiter=delimiter,
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        for csv_name, row in matches:
            writer.writerow({"csv": csv_name, **row})
        return buf.getvalue()

    if fmt == "fasta":
        records = []
        for csv_name, row in matches:
            allele_id = (
                row.get("representative_allele") or row.get("allele_normalized") or row.get("two_field_allele") or row.get("allele_raw") or "unknown"
            )
            meta = [f"csv={csv_name}"]
            for key in ("gene", "mhc_class", "chain", "species"):
                val = (row.get(key) or "").strip()
                if val:
                    meta.append(f"{key}={val}")
            seq = (row.get("sequence") or "").strip()
            records.append(f">{allele_id} {' '.join(meta)}\n{seq}")
        return "\n".join(records) + "\n"

    raise ValueError(f"Unsupported lookup format: {fmt!r}")


def cmd_lookup(args):
    dd = _cli_data_dir(create=False)
    find_csv_fn = _resolve("find_csv")

    # Locate built CSVs using the same search order as mhcseqs.lookup()
    csv_files: dict[str, Path] = {}
    for name in (_resolve("FULL_SEQS_CSV"), _resolve("RAW_CSV")):
        try:
            csv_files[name] = find_csv_fn(name, search_dir=args.output_dir, data_dir=dd)
        except FileNotFoundError:
            continue

    if not csv_files:
        print("No built CSVs found. Run 'mhcseqs data install catalog' or 'mhcseqs build' first.", file=sys.stderr)
        sys.exit(1)

    query = args.allele.strip()
    full_seqs_name = _resolve("FULL_SEQS_CSV")
    show_all = bool(getattr(args, "all", False))
    exact_cands, fallback_cands = _resolve("build_ranked_query_candidates")(query)
    match_row = _resolve("match_allele_row")

    matches: list[tuple[str, dict[str, str]]] = []
    for csv_name, csv_path in csv_files.items():
        if csv_name == full_seqs_name:
            catalog = _resolve("load_catalog")(csv_path)
            cat_entries = catalog.get_all(query)
            if not cat_entries:
                single = catalog.get(query)
                if single is not None:
                    cat_entries = [single]
            if not show_all:
                cat_entries = cat_entries[:1]
            for entry in cat_entries:
                row_dict = {k: ("" if v is None else str(v)) for k, v in entry.to_dict().items()}
                matches.append((csv_name, row_dict))
            continue

        exact_rows: list[dict[str, str]] = []
        fallback_rows: list[dict[str, str]] = []
        with open(csv_path, "r", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                if exact_cands and match_row(row, query, query_candidates=exact_cands):
                    exact_rows.append(row)
                    if not show_all:
                        break
                elif fallback_cands and not exact_rows and match_row(row, query, query_candidates=fallback_cands):
                    fallback_rows.append(row)
        chosen = exact_rows if exact_rows else (fallback_rows if show_all else fallback_rows[:1])
        for row in chosen:
            matches.append((csv_name, row))

    if not matches:
        print(f"No match found for '{query}'", file=sys.stderr)
        sys.exit(1)

    rendered = format_lookup_results(matches, fmt=getattr(args, "format", "text"))
    output_path: Path | None = getattr(args, "output", None)
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(rendered, encoding="utf-8")
    else:
        sys.stdout.write(rendered)


def _human_size(n: int) -> str:
    size = float(n)
    for unit in ("B", "KB", "MB", "GB"):
        if size < 1024 or unit == "GB":
            return f"{size:.0f} {unit}" if unit == "B" else f"{size:.1f} {unit}"
        size /= 1024
    return f"{size:.1f} GB"


def _human_age(mtime: float) -> str:
    import time

    secs = max(0.0, time.time() - mtime)
    days = secs / 86400
    if days >= 1:
        return f"{days:.0f}d ago"
    hours = secs / 3600
    if hours >= 1:
        return f"{hours:.0f}h ago"
    return f"{secs / 60:.0f}m ago"


def _print_file_group(title: str, items, *, details: bool) -> None:
    print(f"\n{title}")
    rows = [
        (
            item.path.name,
            _human_size(item.size) if item.exists else "—",
            _human_age(item.mtime) if item.exists else "—",
            "present" if item.exists else "missing",
        )
        for item in items
    ]
    headers = ("FILE", "SIZE", "UPDATED", "STATUS")
    widths = [max(len(headers[i]), *(len(row[i]) for row in rows)) for i in range(4)]
    header_line = "  ".join(header.ljust(widths[i]) for i, header in enumerate(headers)).rstrip()
    print(style_table_header(header_line, sys.stdout))
    for row in rows:
        cells = [value.ljust(widths[i]) for i, value in enumerate(row)]
        if row[3] == "missing":
            cells[3] = style_status(cells[3].rstrip(), sys.stdout, dim=True)
        print("  ".join(cells).rstrip())
    if details:
        for item in items:
            print(f"  {item.path.name}: {item.path}")
            if item.url:
                print(f"    Source: {item.url}")


@contextmanager
def _offline_override(offline: bool):
    if not offline:
        yield
        return
    previous = os.environ.get("DATACACHE_OFFLINE")
    os.environ["DATACACHE_OFFLINE"] = "1"
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop("DATACACHE_OFFLINE", None)
        else:
            os.environ["DATACACHE_OFFLINE"] = previous


def _dir_stats(path: Path) -> tuple[bool, int, int]:
    if not path.exists():
        return False, 0, 0
    total_bytes = 0
    file_count = 0
    for root, _dirs, files in os.walk(path, followlinks=False):
        for name in files:
            try:
                st = os.lstat(os.path.join(root, name))
            except OSError:
                continue
            total_bytes += st.st_size
            file_count += 1
    return True, total_bytes, file_count


def _cli_data_dir(*, create: bool) -> Path:
    from . import default_data_dir as _pkg_default_data_dir

    if "default_data_dir" in globals() and globals()["default_data_dir"] is not _pkg_default_data_dir:
        return Path(globals()["default_data_dir"]())
    if create:
        return Path(_pkg_default_data_dir())
    return _resolve("resolve_data_dir")()


def cmd_data(args):
    import datacache

    action = args.data_command
    read_only = action in ("dirs", "list", "verify", "path")
    dd = _cli_data_dir(create=not read_only)
    json_output = getattr(args, "json", False)

    if action == "dirs":
        loc = _resolve("resolve_data_location")()
        # Honor monkeypatched default_data_dir() in tests if it differs from loc.path
        effective_path = dd
        exists, total_bytes, file_count = _dir_stats(effective_path)
        offline = datacache.offline_source()
        entries = []
        if effective_path.is_dir():
            try:
                children = sorted(os.scandir(effective_path), key=lambda e: e.name)
            except OSError:
                children = []
            for entry in children:
                if not entry.is_dir(follow_symlinks=False):
                    continue
                _, sub_bytes, sub_files = _dir_stats(Path(entry.path))
                entries.append(
                    dict(
                        name=entry.name,
                        path=entry.path,
                        size_bytes=sub_bytes,
                        file_count=sub_files,
                    )
                )
        payload = dict(
            data_dir=str(effective_path),
            origin=loc.origin,
            detail=loc.detail,
            exists=exists,
            size_bytes=total_bytes,
            file_count=file_count,
            offline=offline is not None,
            offline_source=offline,
            subdirectories=entries,
        )
        if json_output:
            print(json.dumps(payload, indent=2))
            return
        print(f"Data directory: {effective_path}")
        print(f"Origin:         {loc.detail} ({loc.origin})")
        if exists:
            print(f"Size:           {datacache.format_bytes(total_bytes)} ({file_count} file(s))")
        else:
            print("Size:           not created yet")
        if offline:
            print(f"Offline:        enabled ({offline})")
        if entries:
            print()
            for entry in entries:
                print(f"  {entry['name']:<20} {datacache.format_bytes(entry['size_bytes']):>10}  ({entry['file_count']} file(s))")
        return

    if action == "verify":
        protein_error = _resolve("ProteinDatasetError")
        protein_not_installed = _resolve("ProteinDatasetNotInstalledError")
        validate_dataset = _resolve("validate_mhc_protein_dataset")
        catalog_error = _resolve("CatalogError")
        catalog_not_installed = _resolve("CatalogNotInstalledError")
        validate_catalog_fn = _resolve("validate_catalog")
        checks = []
        ok = True
        for item in _resolve("inventory")(dd):
            if not item.exists:
                continue
            status = "ok" if item.size > 0 else "corrupt"
            if status != "ok":
                ok = False
            checks.append(
                dict(
                    kind=item.kind,
                    name=item.key,
                    path=str(item.path),
                    status=status,
                    size_bytes=item.size,
                )
            )
        try:
            cpaths = validate_catalog_fn(data_dir=dd)
            checks.append(
                dict(
                    kind="dataset",
                    name=f"{CATALOG_DATASET_NAME}:{cpaths.version or 'local'}",
                    path=str(cpaths.sequences),
                    status="verified",
                )
            )
        except catalog_not_installed:
            pass
        except catalog_error as exc:
            ok = False
            checks.append(
                dict(
                    kind="dataset",
                    name=CATALOG_DATASET_NAME,
                    path=str(dd),
                    status="corrupt",
                    error=str(exc),
                )
            )
        for version in _resolve("available_mhc_protein_dataset_versions")():
            try:
                paths = validate_dataset(version, data_dir=dd)
                checks.append(
                    dict(
                        kind="dataset",
                        name=f"{MHC_PROTEIN_DATASET_NAME}:{version}",
                        path=str(paths.records),
                        status="verified",
                    )
                )
            except protein_not_installed:
                continue
            except protein_error as exc:
                ok = False
                checks.append(
                    dict(
                        kind="dataset",
                        name=f"{MHC_PROTEIN_DATASET_NAME}:{version}",
                        path=str(dd),
                        status="corrupt",
                        error=str(exc),
                    )
                )
        payload = dict(data_dir=str(dd), ok=ok, checks=checks)
        if json_output:
            print(json.dumps(payload, indent=2))
        else:
            if not checks:
                print(f"No downloaded files found under {dd}.")
            else:
                for check in checks:
                    extra = f" ({check['error']})" if check.get("error") else ""
                    status_label = f"{check['status']:<8}"
                    if check["status"] == "corrupt":
                        status_label = style_status(status_label, sys.stdout, warning=True)
                    print(f"  [{status_label}] {check['kind']}:{check['name']}{extra}")
        if not ok:
            sys.exit(1)
        return

    if action == "list":
        protein_error = _resolve("ProteinDatasetError")
        protein_not_installed = _resolve("ProteinDatasetNotInstalledError")
        validate_dataset = _resolve("validate_mhc_protein_dataset")
        items = _resolve("inventory")(dd)
        dataset_rows = []
        for version in _resolve("available_mhc_protein_dataset_versions")():
            try:
                paths = validate_dataset(version, data_dir=dd)
                dataset_rows.append(
                    dict(
                        dataset=MHC_PROTEIN_DATASET_NAME,
                        version=version,
                        status="installed; verified",
                        records=str(paths.records),
                        manifest=str(paths.manifest),
                    )
                )
            except protein_not_installed:
                dataset_rows.append(
                    dict(
                        dataset=MHC_PROTEIN_DATASET_NAME,
                        version=version,
                        status="not installed",
                    )
                )
            except protein_error:
                dataset_rows.append(
                    dict(
                        dataset=MHC_PROTEIN_DATASET_NAME,
                        version=version,
                        status="invalid; reinstall with --force",
                    )
                )
        if json_output:
            print(
                json.dumps(
                    dict(
                        data_dir=str(dd),
                        files=[
                            dict(
                                key=item.key,
                                kind=item.kind,
                                path=str(item.path),
                                exists=item.exists,
                                size_bytes=item.size,
                                mtime=item.mtime,
                                url=item.url,
                            )
                            for item in items
                        ],
                        datasets=dataset_rows,
                    ),
                    indent=2,
                )
            )
            return
        print(f"Data directory: {dd}")
        _print_file_group("Source FASTA files", [item for item in items if item.kind == "source"], details=args.details)
        _print_file_group("Built CSVs and reports", [item for item in items if item.kind == "built"], details=args.details)
        print("\nVersioned datasets")
        print(style_table_header("DATASET       VERSION             STATUS", sys.stdout))
        for row in dataset_rows:
            status_text = row["status"]
            if status_text == "not installed":
                styled_status = style_status(status_text, sys.stdout, dim=True)
            elif status_text.startswith("invalid"):
                styled_status = style_status(status_text, sys.stdout, warning=True)
            else:
                styled_status = status_text
            print(f"{row['dataset']:<13} {row['version']:<19} {styled_status}")
            if args.details and row["status"] == "installed; verified":
                print(f"  Records: {row['records']}")
                print(f"  Manifest: {row['manifest']}")
        if not args.details:
            print("\nUse 'mhcseqs data list --details' for full paths and source URLs.")
        return

    if action in ("install", "fetch"):
        if args.dataset == CATALOG_DATASET_NAME:
            paths = _resolve("install_catalog")(
                args.version,
                data_dir=dd,
                include_raw=getattr(args, "include_raw", False),
                force=args.force,
            )
            print(f"Installed {CATALOG_DATASET_NAME} v{paths.version}")
            print(f"  sequences: {paths.sequences}")
            if paths.raw is not None:
                print(f"  raw: {paths.raw}")
            if paths.manifest is not None:
                print(f"  manifest: {paths.manifest}")
            return
        paths = _resolve("install_mhc_protein_dataset")(args.version, data_dir=dd, force=args.force)
        print(f"Installed {MHC_PROTEIN_DATASET_NAME} {paths.version}")
        print(f"  records: {paths.records}")
        print(f"  manifest: {paths.manifest}")
        if args.with_sources:
            sources = _resolve("install_mhc_protein_source_bundle")(args.version, data_dir=dd, force=args.force)
            print(f"  source bundle: {sources.root}")
            print(f"  label curation: {sources.label_curation}")
        return

    if action == "path":
        if args.dataset == CATALOG_DATASET_NAME:
            catalog_error = _resolve("CatalogError")
            from .catalog import _normalize_release_version

            try:
                requested = _normalize_release_version(args.version) if args.version is not None else None
                cpaths = _resolve("validate_catalog")(data_dir=dd)
            except catalog_error as exc:
                print(
                    f"{CATALOG_DATASET_NAME} is missing or corrupt: {exc}\n"
                    f"Install it with 'mhcseqs data install {CATALOG_DATASET_NAME}' or build locally with 'mhcseqs build'.",
                    file=sys.stderr,
                )
                sys.exit(1)
            if requested is not None and cpaths.version != requested:
                installed = f"v{cpaths.version}" if cpaths.version else "an unversioned local build"
                print(f"Requested catalog v{requested}, but the cache contains {installed}.", file=sys.stderr)
                sys.exit(1)
            if json_output:
                print(
                    json.dumps(
                        dict(
                            dataset=CATALOG_DATASET_NAME,
                            version=cpaths.version,
                            sequences=str(cpaths.sequences),
                            raw=str(cpaths.raw) if cpaths.raw is not None else None,
                            manifest=str(cpaths.manifest) if cpaths.manifest is not None else None,
                        ),
                        indent=2,
                    )
                )
            else:
                print(cpaths.sequences)
            return
        protein_error = _resolve("ProteinDatasetError")
        try:
            paths = _resolve("validate_mhc_protein_dataset")(args.version, data_dir=dd)
        except protein_error as exc:
            version = args.version or _resolve("default_mhc_protein_dataset_version")()
            print(
                f"{MHC_PROTEIN_DATASET_NAME} {version} is missing or corrupt: {exc}\n"
                f"Reinstall it with 'mhcseqs data install {MHC_PROTEIN_DATASET_NAME} --version {version} --force'.",
                file=sys.stderr,
            )
            sys.exit(1)
        if json_output:
            print(
                json.dumps(
                    dict(
                        dataset=MHC_PROTEIN_DATASET_NAME,
                        version=paths.version,
                        records=str(paths.records),
                        manifest=str(paths.manifest),
                    ),
                    indent=2,
                )
            )
        else:
            print(paths.records)
        return

    if action == "refresh":
        from .download import download_fasta

        sources = _resolve("SOURCES")
        keys = [args.source] if args.source else list(sources)
        print(f"Refreshing source FASTA(s): {', '.join(keys)}", file=sys.stderr)
        for k in keys:
            download_fasta(k, _resolve("fasta_dir")(dd), force=True)
        print("Done.", file=sys.stderr)
        return

    if action == "clear":
        # Default: clear source FASTAs. --built also/only clears built CSVs.
        keys = [args.source] if args.source else None
        removed = _resolve("clear_data")(
            dd,
            sources=not args.built_only,
            built=args.built or args.built_only,
            source_keys=keys,
        )
        if removed:
            for p in removed:
                print(f"Removed {p}")
            print(f"Cleared {len(removed)} file(s).")
        else:
            print("Nothing to clear.")
        return


def build_parser() -> tuple[HelpArgumentParser, HelpArgumentParser]:
    """Construct the ``mhcseqs`` argument parser without importing heavy modules."""
    dataset_versions = _manifest_dataset_versions()

    parser = HelpArgumentParser(
        prog="mhcseqs",
        description="MHC sequence curation and binding groove extraction",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )
    subparsers = parser.add_subparsers(dest="command")

    # build
    build_parser_sub = subparsers.add_parser("build", help="Download sources and build CSVs")
    build_parser_sub.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory for output CSVs (default: resolved mhcseqs data dir)",
    )
    build_parser_sub.add_argument(
        "--data-dir",
        type=Path,
        default=None,
        help="Directory for downloaded FASTA files (default: <data dir>/fasta)",
    )
    build_parser_sub.add_argument(
        "--force-download",
        action="store_true",
        help="Re-download source FASTA files even when a cached copy exists",
    )
    build_parser_sub.add_argument(
        "--offline",
        action="store_true",
        help="Forbid remote downloads (equivalent to OPENVAX_OFFLINE=1)",
    )

    # lookup
    lookup_parser = subparsers.add_parser("lookup", help="Look up an allele from built CSVs")
    allele_arg = lookup_parser.add_argument("allele", help="Allele name to look up (e.g. HLA-A*02:01)")
    setattr(allele_arg, "completer", complete_lookup_allele)
    lookup_parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory searched first for built CSVs (before the resolved mhcseqs data dir)",
    )
    lookup_parser.add_argument(
        "--format",
        choices=LOOKUP_FORMATS,
        default="text",
        help="Output format (default: text). All formats emit full sequences.",
    )
    lookup_parser.add_argument(
        "--all",
        action="store_true",
        help="Emit every matching row instead of only the first match per CSV",
    )
    lookup_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Write lookup output to PATH instead of stdout",
    )

    # ectodomain
    ecto_parser = subparsers.add_parser(
        "ectodomain",
        help="Resolve a 4-domain MHC ectodomain (groove1, groove2, stalk1, stalk2)",
    )
    ecto_allele_arg = ecto_parser.add_argument(
        "allele",
        help="Class I allele (HLA-A*02:01), Class II pair (HLA-DQA1*01:02/DQB1*06:02), or Class II beta (HLA-DRB1*01:01)",
    )
    setattr(ecto_allele_arg, "completer", complete_lookup_allele)
    ecto_beta_arg = ecto_parser.add_argument(
        "beta",
        nargs="?",
        default=None,
        help="Optional Class II beta allele when alpha and beta are passed separately",
    )
    setattr(ecto_beta_arg, "completer", complete_lookup_allele)
    ecto_parser.add_argument(
        "--mutations",
        nargs="+",
        default=(),
        help="Point mutations to apply (e.g. K66A D77S)",
    )
    ecto_parser.add_argument(
        "--stalk-fallback",
        choices=STALK_FALLBACK_CHOICES,
        default="exact",
        help="Opt-in stalk completion policy for partial/mutant alleles (default: exact)",
    )
    ecto_parser.add_argument(
        "--stalk1",
        default=None,
        help="Chimeric stalk1 override (allele name such as H2-D*d or raw amino-acid sequence)",
    )
    ecto_parser.add_argument(
        "--stalk2",
        default=None,
        help="Chimeric stalk2 override (allele name, species B2M, or raw amino-acid sequence)",
    )
    ecto_parser.add_argument(
        "--b2m-species",
        default=None,
        help="Explicit species or alias for Class I B2M lookup (e.g. human, mouse)",
    )
    ecto_parser.add_argument(
        "--no-default-dra",
        action="store_true",
        help="Disable automatic pairing of DRB alleles with DRA*01:01",
    )
    ecto_parser.add_argument(
        "--no-b2m-genus-fallback",
        action="store_true",
        help="Disable same-genus B2M fallback when the exact species is absent",
    )
    ecto_parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory searched first for mhc-full-seqs.csv",
    )
    ecto_parser.add_argument(
        "--align",
        action="store_true",
        help="Include 401-slot pan-class IMGT ectodomain alignment (201 groove + 200 C-DOMAIN stalk)",
    )
    ecto_parser.add_argument(
        "--format",
        choices=RECORD_FORMATS,
        default="text",
        help="Output format (default: text)",
    )
    ecto_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Write output to PATH instead of stdout",
    )

    net = subparsers.add_parser(
        "netmhc",
        help="Export predictor-style 34-mers from Class I or paired Class II source proteins",
        description=(
            "Align source proteins with the predictor convention and write ID and 34-mer as two tab-separated columns. "
            "Gaps and unknown sites become X. For structural IMGT alignment use mhcseqs pseudoseq. "
            "Use --audit to check a historical named table."
        ),
    )
    net_names = net.add_argument("alleles", nargs="*", help="Class I alleles or Class II pairs (e.g. HLA-DQA1*05:01/DQB1*02:01)")
    setattr(net_names, "completer", complete_lookup_allele)
    net.add_argument(
        "--audit", type=Path, metavar="TABLE", help="Compare every local ID/34-mer row with both alignments and write a TSV with source accessions"
    )
    net.add_argument(
        "--require-complete",
        action="store_true",
        help="Reject nonfunctional chains, partial groove domains, and any 34-mer containing X (including internal deletions)",
    )
    net.add_argument("--input", type=Path, help="Additional queries, one unique ID per line")
    net.add_argument("--output-dir", type=Path, help="Directory containing mhc-full-seqs.csv")
    net.add_argument("-o", "--output", type=Path, help="Write to PATH instead of stdout")

    # pseudoseq — extract or inspect named MHC binding-groove pseudosequences
    ps_parser = subparsers.add_parser(
        "pseudoseq",
        help="Extract named structural IMGT pseudosequences (for predictor alignment use netmhc)",
        description=(
            "Select structural IMGT columns, including for --region netmhcpan or netmhciipan. "
            "Internal deletions use - and unaligned ends use X. For predictor alignment use mhcseqs netmhc. "
            "For HLA-DQA1*05:01/DQB1*02:01 the structural columns 6-7 are -R. "
            "Changing the gap character gives XR, while predictor alignment gives RX."
        ),
    )
    ps_alleles_arg = ps_parser.add_argument(
        "alleles",
        nargs="*",
        help="Allele or Class II pair queries (e.g. HLA-A*02:01 HLA-DRA*01:01/DRB1*04:01)",
    )
    setattr(ps_alleles_arg, "completer", complete_lookup_allele)
    ps_parser.add_argument(
        "--region",
        default="binding_groove",
        help="Groove region or baseline ID (default: binding_groove). Use --list to see all options.",
    )
    ps_parser.add_argument(
        "--scope",
        choices=ALIGN_SCOPES,
        default=None,
        help="Optional coordinate scope override for groove regions (pan_class, class_i, class_ii)",
    )
    ps_parser.add_argument(
        "--beta",
        default=None,
        help="Explicit Class II beta allele when passing a single alpha allele",
    )
    ps_parser.add_argument(
        "--mutation",
        dest="mutations",
        action="append",
        default=[],
        help="Point mutation such as K66A to apply before extraction (repeatable)",
    )
    ps_parser.add_argument(
        "--no-default-dra",
        action="store_true",
        help="Disable automatic pairing of monomorphic-alpha Class II beta chains (DRB->DRA, BLB->BLA)",
    )
    ps_parser.add_argument(
        "--table",
        action="store_true",
        help="Emit a full metadata + aliases + all-regions (+ baselines) table for the given alleles or filtered catalog",
    )
    ps_parser.add_argument(
        "--mhc-class",
        choices=("I", "II"),
        default=None,
        help="With --table (no explicit alleles), filter catalog by MHC class",
    )
    ps_parser.add_argument(
        "--species",
        default=None,
        help="With --table (no explicit alleles), filter catalog by species name",
    )
    ps_parser.add_argument(
        "--gene",
        default=None,
        help="With --table (no explicit alleles), filter catalog by gene name",
    )
    ps_parser.add_argument(
        "--functional-only",
        action="store_true",
        help="With --table (no explicit alleles), include only functional alleles",
    )
    ps_parser.add_argument(
        "--complete-only",
        action="store_true",
        help="With --table (no explicit alleles), include only complete grooves",
    )
    ps_parser.add_argument(
        "--list",
        action="store_true",
        help="List all available pseudosequence definitions",
    )
    ps_parser.add_argument(
        "--no-baselines",
        action="store_true",
        help="With --list or --table, emit only groove regions (omit published baselines)",
    )
    ps_parser.add_argument(
        "--info",
        default=None,
        metavar="REGION",
        help="Show per-position IMGT/mature coordinate metadata for a pseudosequence",
    )
    ps_parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory containing mhc-full-seqs.csv (default: resolved mhcseqs data dir)",
    )
    ps_parser.add_argument(
        "--format",
        choices=PSEUDOSEQ_FORMATS,
        default="text",
        help="Output format (default: text)",
    )
    ps_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Write output to PATH instead of stdout",
    )

    # align — batch IMGT alignment across the catalog
    align_parser = subparsers.add_parser(
        "align",
        help="Align the allele catalog (groove regions, 401-slot ectodomains, or per-chain) onto IMGT coordinates",
    )
    align_parser.add_argument(
        "--region",
        choices=ALIGN_REGIONS,
        default="groove",
        help="Structural region to align: pocket, groove_core, binding_groove, groove_surface, groove (default), ectodomain, or chain",
    )
    align_parser.add_argument(
        "--scope",
        choices=ALIGN_SCOPES,
        default="pan_class",
        help="Coordinate scope for groove regions: pan_class (default), class_i, or class_ii",
    )
    align_parser.add_argument(
        "--include-b2m",
        action="store_true",
        help="With --region chain, append curated vertebrate B2M chains not already present in the catalog",
    )
    align_parser.add_argument(
        "--mhc-class",
        choices=("I", "II"),
        default=None,
        help="Filter catalog entries by MHC class",
    )
    align_parser.add_argument(
        "--chain",
        choices=("alpha", "beta", "b2m"),
        default=None,
        help="Filter catalog entries by chain",
    )
    align_parser.add_argument(
        "--species",
        default=None,
        help="Filter catalog entries by canonical species name (e.g. 'Homo sapiens')",
    )
    align_parser.add_argument(
        "--species-category",
        default=None,
        help="Filter catalog entries by species category (e.g. human, murine, bird)",
    )
    align_parser.add_argument(
        "--source",
        default=None,
        help="Filter catalog entries by source database (e.g. imgt, ipd_mhc, uniprot)",
    )
    align_parser.add_argument(
        "--gene",
        default=None,
        help="Filter catalog entries by gene symbol",
    )
    align_parser.add_argument(
        "--functional-only",
        action="store_true",
        help="Keep only functional alleles",
    )
    align_parser.add_argument(
        "--complete-only",
        action="store_true",
        help="Keep only entries with complete grooves",
    )
    align_parser.add_argument(
        "--stalk-fallback",
        choices=STALK_FALLBACK_CHOICES,
        default="exact",
        help="Opt-in stalk fallback level for ectodomain mode (default: exact)",
    )
    align_parser.add_argument(
        "--no-b2m-genus-fallback",
        action="store_true",
        help="Disable same-genus B2M fallback for Class I ectodomains",
    )
    align_parser.add_argument(
        "--pair",
        dest="pairs",
        action="append",
        default=[],
        metavar="ALPHA/BETA",
        help="Explicit Class II alpha/beta pair to include in groove or ectodomain mode (repeatable)",
    )
    align_parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory containing mhc-full-seqs.csv (default: resolved mhcseqs data dir)",
    )
    align_parser.add_argument(
        "--format",
        choices=ALIGN_FORMATS,
        default="csv",
        help="Output format (default: csv)",
    )
    align_parser.add_argument(
        "--column",
        choices=ALIGN_FASTA_COLUMNS,
        default=None,
        help="Aligned column to emit when --format fasta is used",
    )
    align_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Write output to PATH instead of stdout",
    )

    # b2m
    b2m_parser = subparsers.add_parser(
        "b2m",
        help="Look up curated vertebrate beta-2-microglobulin (B2M) reference sequences",
    )
    b2m_sp_arg = b2m_parser.add_argument(
        "species",
        nargs="?",
        default=None,
        help="Species name, alias, MHC prefix (HLA, H2, BoLA, SLA, DLA, Mamu), or UniProt accession",
    )
    setattr(b2m_sp_arg, "completer", complete_b2m_species)
    b2m_parser.add_argument(
        "--full",
        action="store_true",
        help="Emit full precursor sequence instead of mature B2M in FASTA output",
    )
    b2m_parser.add_argument(
        "--genus-fallback",
        action="store_true",
        help="Allow same-genus fallback when the exact species is not in b2m_sequences.csv",
    )
    b2m_parser.add_argument(
        "--list",
        action="store_true",
        help="List all curated B2M reference entries",
    )
    b2m_parser.add_argument(
        "--category",
        default=None,
        help="Filter --list output by species_category (e.g. human, murine, fish)",
    )
    b2m_parser.add_argument(
        "--align",
        action="store_true",
        help="Include 100-slot IMGT C-DOMAIN alignment (aligned with MHC-II alpha2)",
    )
    b2m_parser.add_argument(
        "--format",
        choices=RECORD_FORMATS,
        default="text",
        help="Output format (default: text)",
    )
    b2m_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Write output to PATH instead of stdout",
    )

    # coreceptor
    corec_parser = subparsers.add_parser(
        "coreceptor",
        help="Look up curated MHC-docking coreceptor and innate-receptor ectodomains",
    )
    corec_q_arg = corec_parser.add_argument(
        "query",
        nargs="?",
        default=None,
        help="Category or receptor query (e.g. human_CD8ab, mouse_CD4, human_NKG2A_CD94, shark_CD8)",
    )
    setattr(corec_q_arg, "completer", complete_coreceptor_query)
    corec_parser.add_argument(
        "--species",
        default=None,
        help="Species name, alias, or MHC prefix (paired with bare receptor queries or --list)",
    )
    corec_parser.add_argument(
        "--receptor",
        default=None,
        help="Filter --list output by receptor gene (e.g. CD8A, CD4, KLRD1, KIR3DL1)",
    )
    corec_parser.add_argument(
        "--fallback",
        choices=CORECEPTOR_FALLBACK_CHOICES,
        default="exact",
        help="Opt-in taxonomic fallback for uncurated species (default: exact)",
    )
    corec_parser.add_argument(
        "--list",
        action="store_true",
        help="List curated coreceptor entries",
    )
    corec_parser.add_argument(
        "--format",
        choices=RECORD_FORMATS,
        default="text",
        help="Output format (default: text)",
    )
    corec_parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Write output to PATH instead of stdout",
    )

    # data — manage cached source FASTAs and built CSVs
    data_parser = subparsers.add_parser("data", help="Manage cached downloads and built CSVs")
    data_sub = data_parser.add_subparsers(dest="data_command")
    list_parser = data_sub.add_parser("list", help="List cached source and built data files")
    list_parser.add_argument("--details", action="store_true", help="Show full paths and source URLs")
    list_parser.add_argument("--json", action="store_true", help="Print machine-readable JSON")
    dirs_parser = data_sub.add_parser("dirs", help="Show where mhcseqs data lives, why it resolved there, and disk usage")
    dirs_parser.add_argument("--json", action="store_true", help="Print machine-readable JSON")
    verify_parser = data_sub.add_parser("verify", help="Verify cached source files and installed datasets offline")
    verify_parser.add_argument("--json", action="store_true", help="Print machine-readable JSON")

    def _complete_dataset_version(prefix: str, parsed_args: Any = None, **kwargs: Any) -> list[str]:
        dataset = getattr(parsed_args, "dataset", None) if parsed_args is not None else None
        candidates = [__version__] if dataset == CATALOG_DATASET_NAME else dataset_versions
        return [ver for ver in candidates if ver.startswith(prefix)]

    install_parser = data_sub.add_parser(
        "install",
        aliases=["fetch"],
        help="Install prebuilt catalog CSVs or an immutable versioned dataset",
    )
    install_parser.add_argument("dataset", choices=[CATALOG_DATASET_NAME, MHC_PROTEIN_DATASET_NAME])
    install_ver_arg = install_parser.add_argument(
        "--version",
        default=None,
        help="Release/dataset version (for catalog: defaults to installed mhcseqs version)",
    )
    setattr(install_ver_arg, "completer", _complete_dataset_version)
    install_parser.add_argument("--force", action="store_true", help="Re-download and replace this exact cached version")
    install_parser.add_argument(
        "--include-raw",
        action="store_true",
        help="Also install mhc-seqs-raw.csv when installing the prebuilt catalog",
    )
    install_parser.add_argument(
        "--with-sources",
        action="store_true",
        help="Also install the pinned source and curation artifacts needed for offline regeneration (mhc-proteins)",
    )
    install_parser.add_argument(
        "--offline",
        action="store_true",
        help="Forbid remote downloads (equivalent to OPENVAX_OFFLINE=1)",
    )
    path_parser = data_sub.add_parser("path", help="Print the path to an installed catalog or versioned dataset")
    path_parser.add_argument("dataset", choices=[CATALOG_DATASET_NAME, MHC_PROTEIN_DATASET_NAME])
    path_ver_arg = path_parser.add_argument("--version", default=None)
    setattr(path_ver_arg, "completer", _complete_dataset_version)
    path_parser.add_argument("--json", action="store_true", help="Print machine-readable JSON")
    refresh_parser = data_sub.add_parser("refresh", help="Re-download source FASTA(s)")
    refresh_parser.add_argument(
        "--source",
        choices=list(SOURCE_KEYS),
        default=None,
        help="Only refresh this source (default: all)",
    )
    refresh_parser.add_argument(
        "--offline",
        action="store_true",
        help="Forbid remote downloads (equivalent to OPENVAX_OFFLINE=1)",
    )
    clear_parser = data_sub.add_parser("clear", help="Delete cached source FASTA(s)")
    clear_parser.add_argument(
        "--source",
        choices=list(SOURCE_KEYS),
        default=None,
        help="Only clear this source FASTA (default: all sources)",
    )
    clear_parser.add_argument(
        "--built",
        action="store_true",
        help="Also delete built CSVs/reports (in addition to source FASTAs)",
    )
    clear_parser.add_argument(
        "--built-only",
        action="store_true",
        help="Delete only built CSVs/reports, keep source FASTAs",
    )

    return parser, data_parser


def main(argv: list[str] | None = None) -> None:
    """Run the ``mhcseqs`` command line.

    Parameters
    ----------
    argv : list of str, optional
        Arguments after the program name. Defaults to ``sys.argv[1:]``.

    Returns
    -------
    None

    Raises
    ------
    SystemExit
        With status 0 after ``--help``/``--version``, 2 on invalid
        arguments, and 1 when no command (or no ``data`` subcommand) is
        given, ``lookup`` finds no built CSV or no match, or ``data path``
        finds the dataset missing or corrupt. Other failures (for example a
        failed download) propagate as exceptions.
    """
    parser, data_parser = build_parser()
    argcomplete.autocomplete(parser)
    args = parser.parse_args(argv)

    import datacache

    with _offline_override(getattr(args, "offline", False)):
        try:
            if args.command == "build":
                cmd_build(args)
            elif args.command == "lookup":
                cmd_lookup(args)
            elif args.command == "ectodomain":
                cmd_ectodomain(args)
            elif args.command == "netmhc":
                cmd_netmhc(args)
            elif args.command == "pseudoseq":
                cmd_pseudoseq(args)
            elif args.command == "align":
                cmd_align(args)
            elif args.command == "b2m":
                cmd_b2m(args)
            elif args.command == "coreceptor":
                cmd_coreceptor(args)
            elif args.command == "data":
                if not args.data_command:
                    data_parser.print_help()
                    sys.exit(1)
                cmd_data(args)
            else:
                parser.print_help()
                sys.exit(1)
        except datacache.OfflineError as exc:
            print(f"error: {exc}", file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    main()
