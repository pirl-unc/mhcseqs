"""Main pipeline: parse FASTA → raw CSV → full-seqs CSV.

This module contains the core logic for building both output files.
"""

from __future__ import annotations

import csv
import hashlib
import re
from collections import Counter
from dataclasses import dataclass, replace
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Tuple

import mhcgnomes

from .alleles import (
    allele_suffix_flags,
    build_accessioned_allele,
    canonical_allele_name,
    canonical_species_prefix,
    infer_mhc_class,
    is_non_mhc_gene,
    normalize_allele_name,
    normalize_mhc_class,
    parse_allele_name,
    parse_gene_class,
)
from .datafiles import MERGE_REPORT, open_text_file
from .domain_grammar import MAMMAL_CATEGORIES, NON_MHC_ACCESSIONS
from .domain_parsing import (
    NON_GROOVE_GENES,
    AlleleRecord,
    SequenceFeatures,
    analyze_sequence,
    decompose_domains,
    is_class_ii_alpha_gene,
    refine_signal_peptide,
)
from .imgt import align_groove_to_imgt
from .species import extract_latin_binomial, full_species_name_alias, get_canonical_prefix, get_latin_name, normalize_mhc_species

# Minimum protein length to include (allows groove-bearing fragments)
MIN_MHC_SEQUENCE_LEN = 70

# Curated reference CSVs (shipped with this repo)
_B2M_CSV = Path(__file__).resolve().parent / "b2m_sequences.csv"
_MOUSE_H2_CSV = Path(__file__).resolve().parent / "mouse_h2_sequences.csv"
_RAT_RT1_CSV = Path(__file__).resolve().parent / "rat_rt1_sequences.csv"
# Legacy filename: this is the curated supplemental UniProt bundle for
# underrepresented taxa outside the IMGT/IPD downloads.
_DIVERSE_MHC_CSV = Path(__file__).resolve().parent / "diverse_mhc_sequences.csv.gz"
# Verified UniProt accession -> canonical allele name mappings (PDB/GenBank/literature).
CURATED_UNIPROT_ALLELES_CSV = Path(__file__).resolve().parent / "curated_uniprot_alleles.csv"
# Tasmanian devil SahaI alleles from GenBank (Siddle/Cheng et al. 2010-2015),
# including the DFT2-relevant alleles from Caldwell et al. 2018.
GENBANK_SAHA_CSV = Path(__file__).resolve().parent / "genbank_saha_sequences.csv"
# Curated primary-source GenBank/PDB MHC alleles missing from upstream IPD-MHC.
CURATED_GENBANK_CSV = Path(__file__).resolve().parent / "curated_genbank_sequences.csv"
# Complete translations of deposits explicitly linked by IPD-MHC 3.17.0.0 (#312).
IPD_MHC_TRANSLATIONS_CSV = Path(__file__).with_name("ipd_mhc_translations.csv")

# IPD-MHC 3.17.0.0 MHC.xml, NHP01927 (#306). Translation of the
# 1,098-nt cDNA through the terminal stop. Residues 26..298 match both
# EF112555.1 (ABL84448.1) and LR723102.1 (VWE29604.1). The published
# protein field starts two bases out of frame. Retain it in the raw CSV.
NHP01927_CDNA_TRANSLATION = (
    "MAIMAPRTLLLVLSGALALTQTRAGSHSMRYFYTSMSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWVEQEGPEYWDRETRNMKTATQNAPV"
    "ALRNLRGYYNQSEVGSHTFQRMVGCDLGPDGRLLRGYEQYAYDGRDYIALNEDLRSWTAADMAAQNTQRKWEAADVAERMRAYLEGECVEWLPRYLENGK"
    "ETLQRADPPKTHVTHHPVSDHEATLKCWALGFYPAEITLTWQRDGEEQTQDTELVETRPAGDGTFQKWAAVVVPSGEEQSYTCHVQHEGLPKPLTLRWEP"
    "SSQSTIPIVGIIAGLVLLGAVVTGAVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTACKV"
)
NHP01927_PROTEIN_SHA256 = "af161fbd6245b3c21027f63589d86c5b8ff2c018abeace9afd31aa8e5b5187a3"

# Curated source groups that provide a reliable broad taxonomy when the
# species-name normalizer has no entry for the organism's genus.
_DIVERSE_GROUP_TO_CATEGORY = {
    "reptile_lepidosauria": "other_vertebrate",
    "reptile_crocodylia": "other_vertebrate",
    "reptile_testudines": "other_vertebrate",
    "amphibian": "other_vertebrate",
    "bird_non_chicken": "bird",
    "chicken": "bird",
    "shark_ray": "fish",
    "bony_fish": "fish",
    "marsupial": "other_mammal",
    "monotreme": "other_mammal",
    "bat": "other_mammal",
    "cat": "carnivore",
    "other_mammal": "other_mammal",
}

_NUCLEOTIDE_LIKE_CHARS = set("ACGTUNWSMKRYBDHV")

# Statuses considered functional for groove extraction
FUNCTIONAL_GROOVE_STATUSES = {
    "ok",
    "inferred_from_alpha3",
    "alpha1_only",
    "alpha2_only",
    "beta1_only_fallback",
    "fragment_fallback",
}

# ---------------------------------------------------------------------------
# CSV field definitions
# ---------------------------------------------------------------------------

# UniProtKB release used to audit accession status. UniParc identifies the
# archived sequence even after UniProtKB withdraws the accession.
_UNIPROT_AUDIT_RELEASE = "2026_04"


@lru_cache(maxsize=1)
def _uniprot_audit() -> dict[str, dict[str, str]]:
    path = Path(__file__).with_name(f"uniprot_catalog_{_UNIPROT_AUDIT_RELEASE}.csv.gz")
    with open_text_file(path) as handle:
        return {row["accession"]: row for row in csv.DictReader(handle)}


def uniprot_provenance(source: str, accession: str, sequence: str) -> dict[str, str]:
    """Report the pinned source status and compare the actual exported sequence."""
    if source != "uniprot":
        return {}
    row = _uniprot_audit().get(accession)
    if row is None:
        return {}
    digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    successor_match = ""
    if row["successor"]:
        successor_match = "exact" if digest == row["successor_sha256"] else "different"
    return {
        "source_status_release": _UNIPROT_AUDIT_RELEASE,
        "source_status": row["status"],
        "source_uniparc_id": row["uniparc"],
        "source_successor": row["successor"],
        "source_sequence_match": "exact" if digest == row["sequence_sha256"] else "different",
        "source_successor_sequence_match": successor_match,
    }


RAW_FIELDS = [
    "allele_raw",
    "allele_normalized",
    "two_field_allele",
    "gene",
    "mhc_class",
    "chain",
    "species",
    "species_category",
    "species_prefix",
    "source",
    "source_id",
    "seq_len",
    "sequence",
    "has_signal_peptide",
    "signal_peptide_len",
    "signal_peptide_seq",
    "is_null",
    "is_questionable",
    "is_pseudogene",
    "source_status_release",
    "source_status",
    "source_uniparc_id",
    "source_successor",
    "source_sequence_match",
    "source_successor_sequence_match",
    "source_is_fragment",
    "source_signal_evidence",
    "source_signal_evidence_source",
]

FULL_FIELDS = [
    "two_field_allele",
    "representative_allele",
    "protein_seq_selection",
    "gene",
    "mhc_class",
    "chain",
    "species",
    "species_category",
    "species_prefix",
    "source",
    "source_id",
    "seq_len",
    "sequence",
    "mature_start",
    "mature_sequence",
    "groove1",
    "groove2",
    "groove_seq",
    "groove1_len",
    "groove2_len",
    "ig_domain",
    "ig_domain_len",
    "tail",
    "tail_len",
    "domain_architecture",
    "domain_spans",
    "groove_status",
    "groove_flags",
    "anchor_type",
    "is_null",
    "is_questionable",
    "is_pseudogene",
    "is_functional",
    "source_status_release",
    "source_status",
    "source_uniparc_id",
    "source_successor",
    "source_sequence_match",
    "source_successor_sequence_match",
    "source_is_fragment",
    "source_signal_evidence",
    "source_signal_evidence_source",
    "registry_id",
    "nucleotide_id",
]


# ---------------------------------------------------------------------------
# FASTA parsing
# ---------------------------------------------------------------------------


_AMBIGUOUS_AA_TRANSLATION = str.maketrans("?BZJUO", "XXXXXX")


def sanitize_protein_sequence(seq: str) -> str:
    """Normalize rare/ambiguous IUPAC amino acid codes (``?``, ``B``, ``Z``, ``J``, ``U``, ``O``) to ``X``."""
    return str(seq or "").strip().upper().translate(_AMBIGUOUS_AA_TRANSLATION)


def _iter_fasta_raw(path: Path) -> Iterator[Tuple[str, str]]:
    """Yield (header, raw_sequence) from a FASTA file before protein sanitization."""
    from biotite.sequence.io.fasta import FastaFile

    with open(path, "r", encoding="utf-8") as f:
        for header, seq in FastaFile.read_iter(f):
            yield header.strip(), str(seq).strip()


def _iter_fasta(path: Path) -> Iterator[Tuple[str, str]]:
    """Yield (header, sequence) from a FASTA file using biotite.

    Normalizes IPD-MHC unknown-residue ``?`` placeholders and IUPAC ambiguity
    codes (``B``, ``Z``, ``J``, ``U``, ``O``) to ``X``.
    """
    for header, raw_seq in _iter_fasta_raw(path):
        yield header, sanitize_protein_sequence(raw_seq)


def looks_like_nucleotide(sequence: str) -> bool:
    seq = re.sub(r"\s+", "", str(sequence or "").strip().upper())
    if not seq:
        return False
    chars = {ch for ch in seq if ch.isalpha()}
    nucleotide_chars = chars & set("ACGTU")
    return bool(chars) and chars <= _NUCLEOTIDE_LIKE_CHARS and len(nucleotide_chars) >= 3


def extract_source_id(header: str, source_label: str) -> str:
    """Extract database accession from a FASTA header.

    IMGT/HLA headers start with ``HLA:HLA00001``.
    IPD-MHC headers start with ``IPD-MHC:NHP00001``.
    Returns empty string if no accession is found.
    """
    if source_label == "imgt":
        # Format: "HLA:HLA00001 A*01:01:01:01 365 bp"
        m = re.match(r"HLA:(HLA\d+)", header)
        return m.group(1) if m else ""
    if source_label == "ipd_mhc":
        # Format: "IPD-MHC:NHP00001 Aona-DQA1*27:01 73 bp"
        m = re.match(r"IPD-MHC:(\w+)", header)
        return m.group(1) if m else ""
    return ""


@dataclass(frozen=True)
class ResolvedHeaderAllele:
    """Parsed MHC allele metadata resolved from a FASTA header via mhcgnomes."""

    parsed: Any
    allele_raw: str
    allele_normalized: str
    two_field_allele: str
    gene: str
    mhc_class: str
    species: str
    species_prefix: str
    is_null: bool
    is_questionable: bool
    is_pseudogene: bool


def header_tokens(header: str) -> List[str]:
    """Split a FASTA header into candidate allele tokens."""
    cleaned = header.replace("|", " ").replace(";", " ")
    return [t.strip() for t in cleaned.split() if t.strip()]


def _parsed_token_rank(parsed: Any, index: int) -> Tuple[int, int, int]:
    """Rank parsed mhcgnomes results by molecule specificity (higher is better)."""
    if isinstance(parsed, (mhcgnomes.Allele, mhcgnomes.AccessionedAllele, mhcgnomes.Pair)):
        type_rank = 3
    elif isinstance(parsed, mhcgnomes.AlleleWithoutGene):
        type_rank = 2
    else:
        type_rank = 1
    species_source = getattr(parsed, "species_source", None)
    if species_source == "explicit":
        source_rank = 3
    elif species_source == "inferred":
        source_rank = 2
    else:
        source_rank = 1
    return (type_rank, source_rank, -index)


def resolve_header_allele(header: str) -> ResolvedHeaderAllele:
    """Parse allele metadata from a FASTA header using mhcgnomes.

    Tries :func:`mhcseqs.alleles.parse_allele_name` on each token in *header*
    and selects the most specific parsed molecule result without prefix hacks.

    Raises
    ------
    ValueError
        If no token in *header* parses as an MHC molecule in mhcgnomes.
    """
    best: Optional[Tuple[Tuple[int, int, int], Any, str]] = None
    for index, token in enumerate(header_tokens(header)):
        parsed = parse_allele_name(token)
        if parsed is None:
            continue
        rank = _parsed_token_rank(parsed, index)
        if best is None or rank > best[0]:
            best = (rank, parsed, token)

    if best is None:
        raise ValueError(f"Failed to parse allele from FASTA header: {header!r}.")

    _, parsed, allele_token = best
    normalized = canonical_allele_name(parsed)
    two_field = canonical_allele_name(parsed, allele_fields=2)
    gene_obj = getattr(parsed, "gene", None)
    gene = str(gene_obj.name) if gene_obj is not None and gene_obj.name else ""
    species_obj = getattr(parsed, "species", None)
    species = str(species_obj.name).strip() if species_obj is not None and species_obj.name else ""
    mhc_class = normalize_mhc_class(getattr(parsed, "mhc_class", None))
    if not mhc_class:
        mhc_class = infer_mhc_class(normalized, species=species or None) or ""
    species_prefix = canonical_species_prefix(species_obj) if species_obj is not None else full_species_name_alias(species)
    flags = allele_suffix_flags(parsed)
    return ResolvedHeaderAllele(
        parsed=parsed,
        allele_raw=allele_token,
        allele_normalized=normalized,
        two_field_allele=two_field,
        gene=gene,
        mhc_class=mhc_class,
        species=species,
        species_prefix=species_prefix,
        is_null=flags["is_null"],
        is_questionable=flags["is_questionable"],
        is_pseudogene=flags["is_pseudogene"],
    )


def source_fragment_flag(row: dict) -> str:
    """Read the curated source field without turning missing evidence into False."""
    value = row.get("is_fragment") or ""
    if value not in ("", "True", "False"):
        accession = row.get("source_id") or row.get("uniprot_accession") or row.get("accession")
        raise ValueError(f"Invalid is_fragment={value!r} for {accession}")
    return value


def load_b2m_references() -> List[dict]:
    """Load curated B2M reference sequences from data/b2m_sequences.csv."""
    from .species import get_canonical_prefix

    if not _B2M_CSV.exists():
        return []
    rows = []
    with open(_B2M_CSV, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            species_key = row["species_key"]
            seq = row["sequence"]
            accession = row.get("uniprot_accession", "")
            allele_name = f"B2M_{species_key}"
            organism = row.get("organism", "") or species_key
            latin = get_latin_name(organism)
            category = row.get("species_category", "") or normalize_mhc_species(organism) or ""
            prefix = get_canonical_prefix(latin)
            signal_end = row["signal_end"]
            source_is_fragment = source_fragment_flag(row)
            source_signal_evidence = row.get("signal_evidence", "") if signal_end else ""
            source_signal_evidence_source = row.get("signal_evidence_source", "") if signal_end else ""
            rows.append(
                {
                    "allele_raw": accession or allele_name,
                    "allele_normalized": allele_name,
                    "two_field_allele": allele_name,
                    "gene": "B2M",
                    "mhc_class": "I",
                    "chain": "B2M",
                    "species": latin,
                    "species_category": category,
                    "species_prefix": prefix,
                    "source": "uniprot",
                    "source_id": accession,
                    "seq_len": str(len(seq)),
                    "sequence": seq,
                    "has_signal_peptide": "True" if signal_end else "",
                    "signal_peptide_len": signal_end,
                    "signal_peptide_seq": seq[: int(signal_end)] if signal_end else "",
                    "is_null": "False",
                    "is_questionable": "False",
                    "is_pseudogene": "False",
                    "source_is_fragment": source_is_fragment,
                    "source_signal_evidence": source_signal_evidence,
                    "source_signal_evidence_source": source_signal_evidence_source,
                }
            )
    return rows


def load_mouse_h2_references() -> List[dict]:
    """Load curated mouse H-2 sequences from mouse_h2_sequences.csv.

    These are SwissProt-reviewed reference sequences covering the major
    H-2 loci (K, D, L class I; Aa, Ab1, Ea, Eb1 class II) across
    common inbred mouse haplotypes (b, d, k, q, s, etc.).
    """
    if not _MOUSE_H2_CSV.exists():
        return []
    rows = []
    with open(_MOUSE_H2_CSV, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            allele_name = row["allele_name"]
            gene = row["gene"]
            mhc_class = row["mhc_class"]
            chain = row["chain"]
            accession = row["source_id"]
            seq = row["sequence"]
            fragment = source_fragment_flag(row)

            # Groove parse to infer signal peptide / mature start
            features = analyze_sequence(seq)
            groove = parse_domain_record(
                seq,
                mhc_class=mhc_class,
                gene=gene,
                allele=allele_name,
                chain=chain,
                species="Mus musculus",
                features=features,
            )
            mature_start = groove.mature_start if groove and groove.ok and groove.mature_start > 0 else 0
            mature_start, has_sp, sp_seq = _signal_peptide_fields(
                seq,
                mature_start,
                "murine",
                mhc_class,
                features=features,
            )

            rows.append(
                {
                    "allele_raw": accession or allele_name,
                    "allele_normalized": allele_name,
                    "two_field_allele": allele_name,
                    "gene": gene,
                    "mhc_class": mhc_class,
                    "chain": chain,
                    "species": "Mus musculus",
                    "species_category": "murine",
                    "species_prefix": "H2",
                    "source": row["source"],
                    "source_id": accession,
                    "seq_len": str(len(seq)),
                    "sequence": seq,
                    "has_signal_peptide": str(has_sp),
                    "signal_peptide_len": str(mature_start),
                    "signal_peptide_seq": sp_seq,
                    "is_null": "False",
                    "is_questionable": str(fragment == "True"),
                    "source_is_fragment": fragment,
                    "is_pseudogene": "False",
                }
            )
    return rows


def load_rat_rt1_references() -> List[dict]:
    """Load curated rat RT1 sequences from rat_rt1_sequences.csv.

    Primary-source full-length rat MHC class Ia (RT1-A1/A2) and class II
    (RT1-Ba, RT1-Bb, RT1-Da, RT1-Db1) sequences across standard laboratory rat
    haplotypes (a, b, c, d, k, l, n, u) from PMID 15517241 (GenBank
    AY626180-AY626218), Joly et al. 1996 (PMID 8759738), and Walter & Gunther
    2000 (PMID 10970097).
    """
    if not _RAT_RT1_CSV.exists():
        return []

    rows = []
    species_prefix = get_canonical_prefix("Rattus norvegicus") or "Rano"
    with open(_RAT_RT1_CSV, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            raw_allele_name = row["allele_name"]
            if raw_allele_name.startswith("RT1-"):
                candidate_name = f"{species_prefix}-{raw_allele_name[4:]}"
            else:
                candidate_name = raw_allele_name
            parsed = parse_allele_name(candidate_name, species="Rattus norvegicus")
            allele_name = canonical_allele_name(parsed, allele_fields=2) if parsed is not None else candidate_name
            gene = row["gene"]
            mhc_class = row["mhc_class"]
            chain = row["chain"]
            source_id = row.get("source_id", "")
            seq = row["sequence"]
            fragment = source_fragment_flag(row)

            features = analyze_sequence(seq)
            groove = parse_domain_record(
                seq,
                mhc_class=mhc_class,
                gene=gene,
                allele=allele_name,
                chain=chain,
                species="Rattus norvegicus",
                features=features,
            )
            mature_start = groove.mature_start if groove and groove.ok and groove.mature_start > 0 else 0
            mature_start, has_sp, sp_seq = _signal_peptide_fields(
                seq,
                mature_start,
                "murine",
                mhc_class,
                features=features,
            )
            source = "uniprot" if re.match(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$", source_id) else "genbank"

            rows.append(
                {
                    "allele_raw": source_id or raw_allele_name,
                    "allele_normalized": allele_name,
                    "two_field_allele": allele_name,
                    "gene": gene,
                    "mhc_class": mhc_class,
                    "chain": chain,
                    "species": "Rattus norvegicus",
                    "species_category": "murine",
                    "species_prefix": species_prefix,
                    "source": source,
                    "source_id": source_id,
                    "seq_len": str(len(seq)),
                    "sequence": seq,
                    "has_signal_peptide": str(has_sp),
                    "signal_peptide_len": str(mature_start),
                    "signal_peptide_seq": sp_seq,
                    "is_null": "False",
                    "is_questionable": str(fragment == "True"),
                    "source_is_fragment": fragment,
                    "is_pseudogene": "False",
                }
            )
    return rows


def infer_chain(gene: str, mhc_class: str) -> str:
    """Infer chain type from gene name and MHC class."""
    mc = normalize_mhc_class(mhc_class)
    if mc == "I":
        return "alpha"
    if mc == "II":
        if is_class_ii_alpha_gene(gene):
            return "alpha"
        return "beta"
    return ""


# Mature-chain motif anchors for SP refinement.
# The refiner is species/class-category driven and can miss strong, conserved
# N-terminal motifs of accessory and non-classical genes. Each anchor is a
# tight regex that over-rides the refiner when it matches and disagrees by
# ≥3aa. Apertures differ per anchor because canonical leader lengths differ.

# Class I mammal α1 start: G-{P,S}-H-S-{L,M}. HLA/BoLA/SLA classical use
# GPHSL/M; mouse H-2, SLA-6, marsupials use GSHSL/M. 50aa aperture covers
# classical 21/24aa SPs and SLA-6's extended 49aa leader without drifting
# into the α1 body. Validated against the α1-α2 disulfide geometry (C1 at
# motif + 101 ± 5) to reject interior false matches.
_CLASS_I_MAMMAL_A1_MOTIF = re.compile(r"G[SP]HS[LM]")
_MOTIF_APERTURE = 50
_CANONICAL_C1_OFFSET = 101
_C1_OFFSET_TOLERANCE = 5

# Class II DMB β1 start: F[VLMI][VLMIFAT]H[VLMIF][AE]S. Mammalian DMB is
# FVAHVESTCL-family; avian DMB is FV[VL]HM[AE]S-family. The motif is
# DMB-specific across the full class II corpus (β and α chains): verified
# zero false positives against 3,045 α chains and 6,903 non-DMB β chains.
# 35aa aperture suffices — DMB SPs top out at ~27aa; tighter than the class
# I aperture because DMB has no known extended-leader variants.
_CLASS_II_DMB_MOTIF = re.compile(r"F[VLMI][VLMIFAT]H[VLMIF][AE]S")
_DMB_MOTIF_APERTURE = 35

# Class II DOB β1 start: D[SP]PEDFV[IT]Q. The DO accessory β chain has a
# tight, super-conserved mature N-terminus starting with DSPEDFVIQ
# (mammalian consensus). One pig variant uses DPPED. The motif is
# DOB-specific across the full class II corpus: verified zero false
# positives against all non-DOB class II entries. 50aa aperture covers
# pig SLA-DOB1 which carries a 13aa 5'-UTR-derived prefix before the
# true M, pushing the motif to position 40.
_CLASS_II_DOB_MOTIF = re.compile(r"D[SP]PEDFV[IT]Q")
_DOB_MOTIF_APERTURE = 50


def _class1_mammal_motif_anchor(
    seq: str,
    features: Optional[SequenceFeatures],
) -> int:
    """Locate the canonical class I mammal α1 start motif.

    Returns the motif position (mature_start candidate) when either:
    (a) Cys-pair geometry is consistent with it (C1 at motif + 101 ± 5), or
    (b) no Cys pairs are present (null / truncated alleles — the motif is
        the only anchor available).

    Returns 0 if no motif is found or if Cys geometry rejects it.
    """
    m = _CLASS_I_MAMMAL_A1_MOTIF.search(seq[:_MOTIF_APERTURE])
    if not m:
        return 0
    candidate = m.start()
    pairs = list(features.cys_pairs) if features is not None else []
    if not pairs:
        return candidate
    c1 = pairs[0][0]
    if abs(c1 - (candidate + _CANONICAL_C1_OFFSET)) <= _C1_OFFSET_TOLERANCE:
        return candidate
    return 0


def _dmb_motif_anchor(seq: str) -> int:
    """Locate the canonical DMB class II β1 start motif.

    DMB is the accessory class II β chain that stabilises empty HLA-DM
    heterodimers. Unlike classical DRB/DPB/DQB (which start with D or R
    after SP cleavage), DMB mature chains begin with F[VLMI]...H...[AE]S —
    e.g. mammalian `FVAHVESTCL`, avian `FVVHVASSCP`. The motif is
    gene-agnostic (no reliance on the `DMB` gene token being parsed) and
    specific: it does not match any non-DMB class II β entry in the IPD
    + UniProt corpus.

    Returns the motif position, or 0 if no match.
    """
    m = _CLASS_II_DMB_MOTIF.search(seq[:_DMB_MOTIF_APERTURE])
    return m.start() if m else 0


def _dob_motif_anchor(seq: str) -> int:
    """Locate the canonical DOB class II β1 start motif.

    DOB is the other accessory class II β chain (pairs with DOA to
    negatively regulate DM peptide loading). Mature DOB starts with
    D[SP]PEDFV[IT]Q — a much tighter motif than DMB's. Covers mammalian
    DSPEDFVIQ consensus and the rare pig DPPEDFVIQ variant. Specific:
    zero false positives across all non-DOB class II entries.

    Returns the motif position, or 0 if no match.
    """
    m = _CLASS_II_DOB_MOTIF.search(seq[:_DOB_MOTIF_APERTURE])
    return m.start() if m else 0


# Margin by which a motif anchor must beat the refiner's call before overriding.
_MOTIF_OVERRIDE_MIN_DIFF = 3


def _apply_motif_anchor(refined_start: int, motif_start: int) -> int:
    """Override `refined_start` with `motif_start` when the motif anchor
    disagrees with the refiner by at least ``_MOTIF_OVERRIDE_MIN_DIFF`` aa.

    Called once per matching motif; the caller picks which motif to use
    based on MHC class / species. Returning ``refined_start`` unchanged
    when `motif_start` is 0 (no motif found) or within the tolerance
    window lets motif anchors be additive without bespoke guard code.
    """
    if motif_start > 0 and abs(motif_start - refined_start) >= _MOTIF_OVERRIDE_MIN_DIFF:
        return motif_start
    return refined_start


def _signal_peptide_fields(
    seq: str,
    mature_start: int,
    species_category: str = "",
    mhc_class: str = "",
    *,
    features: Optional[SequenceFeatures] = None,
) -> Tuple[int, bool, str]:
    """Return refined signal peptide metadata for a raw sequence row."""
    refined_start = refine_signal_peptide(
        seq,
        mature_start,
        species_category,
        mhc_class,
        features=features,
    )
    # Motif anchors override the refiner when a gene-specific conserved
    # mature N-terminal motif is present. Each anchor is no-op when its
    # motif doesn't match — α chains, classical DRB/DPB/DQB, etc. pass
    # through unchanged. Class I and class II are mutually exclusive so
    # only one branch runs per row.
    if mhc_class == "I" and species_category in MAMMAL_CATEGORIES:
        # G[SP]HS[LM] α1 motif, validated by α1-α2 disulfide geometry.
        refined_start = _apply_motif_anchor(refined_start, _class1_mammal_motif_anchor(seq, features))
    elif mhc_class == "II":
        # DMB F[VLMI]..H..[AE]S β1 motif (accessory class II β).
        refined_start = _apply_motif_anchor(refined_start, _dmb_motif_anchor(seq))
        # DOB D[SP]PEDFV[IT]Q β1 motif (accessory class II β).
        refined_start = _apply_motif_anchor(refined_start, _dob_motif_anchor(seq))
    has_sp = refined_start >= 15 and seq[:1].upper() == "M"
    sp_seq = seq[:refined_start] if has_sp else ""
    return refined_start, has_sp, sp_seq


def load_curated_uniprot_allele_map() -> Dict[str, dict]:
    """Load verified UniProt accession -> canonical allele metadata mappings."""
    if not CURATED_UNIPROT_ALLELES_CSV.exists():
        return {}
    mapping: Dict[str, dict] = {}
    with open(CURATED_UNIPROT_ALLELES_CSV, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            acc = (row.get("uniprot_accession") or "").strip()
            if acc:
                mapping[acc] = row
    return mapping


def _resolve_uniprot_species_prefix(organism: str) -> str:
    """Resolve canonical parseable ``species_prefix`` for a UniProt organism string.

    Uses ``mhcgnomes.Species.get`` on the extracted Latin binomial when
    available so synonyms/subspecies map to mhcgnomes' canonical species
    prefix, falling back to :func:`full_species_name_alias` for taxa not yet
    in mhcgnomes.
    """
    latin = extract_latin_binomial(organism)
    sp_obj = mhcgnomes.Species.get(latin) if latin else None
    if sp_obj is not None and sp_obj.name:
        return canonical_species_prefix(sp_obj)
    return full_species_name_alias(latin or organism)


def load_genbank_saha_references() -> List[dict]:
    """Load Tasmanian devil SahaI alleles from NCBI GenBank.

    These are partial class I alpha-chain sequences (mostly alpha-1 domain)
    deposited outside IPD-MHC, including the alleles discussed in Caldwell
    et al. 2018 (DFT2). Allele identifiers follow the GenBank convention
    ``SahaI*N`` and are normalized through mhcgnomes to canonical two-field
    names (e.g. ``Saha-I*27``) so ``mhcseqs.lookup()`` resolves
    ``SahaI*27``, ``Saha-I*27``, and ``SarcophilusHarrisii-I*27``.
    """
    if not GENBANK_SAHA_CSV.exists():
        return []
    rows = []
    with open(GENBANK_SAHA_CSV, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            seq = row.get("sequence", "")
            if not seq or len(seq) < MIN_MHC_SEQUENCE_LEN:
                continue
            allele_raw = row["allele_name"]
            gene = row.get("gene", "SahaI")
            accession = row["accession"]
            is_pseudogene = row.get("is_pseudogene", "False") == "True"
            # alpha-1-only or partial-CDS fragments: mark questionable
            note = row.get("note", "").lower()
            is_fragment = "alpha-1" in note or "alpha 1" in note or len(seq) < 180

            parsed = parse_allele_name(allele_raw, species="Sarcophilus harrisii")
            if parsed is not None:
                allele_normalized = canonical_allele_name(parsed, allele_fields=2)
                two_field = allele_normalized
                gene_obj = getattr(parsed, "gene", None)
                if gene_obj is not None and gene_obj.name:
                    gene = str(gene_obj.name)
            else:
                allele_normalized = allele_raw
                two_field = allele_raw

            features = analyze_sequence(seq)
            mature_start, has_sp, sp_seq = _signal_peptide_fields(
                seq,
                0,
                "other_mammal",
                "I",
                features=features,
            )
            rows.append(
                {
                    "allele_raw": allele_raw,
                    "allele_normalized": allele_normalized,
                    "two_field_allele": two_field,
                    "gene": gene,
                    "mhc_class": "I",
                    "chain": "alpha",
                    "species": "Sarcophilus harrisii",
                    "species_category": "other_mammal",
                    "species_prefix": canonical_species_prefix(parsed.species) if parsed is not None else "Saha",
                    "source": "genbank",
                    "source_id": accession,
                    "seq_len": str(len(seq)),
                    "sequence": seq,
                    "has_signal_peptide": str(has_sp),
                    "signal_peptide_len": str(mature_start),
                    "signal_peptide_seq": sp_seq,
                    "is_null": "False",
                    "is_questionable": str(is_fragment),
                    "is_pseudogene": str(is_pseudogene),
                }
            )
    return rows


def load_curated_genbank_references() -> List[dict]:
    """Load curated primary-source GenBank/PDB MHC alleles missing from IPD-MHC."""
    if not CURATED_GENBANK_CSV.exists():
        return []
    rows = []
    with open(CURATED_GENBANK_CSV, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            seq = sanitize_protein_sequence(row.get("sequence", ""))
            if not seq or len(seq) < MIN_MHC_SEQUENCE_LEN:
                continue
            allele_raw = row["allele_name"].strip()
            gene = row.get("gene", "").strip()
            mhc_class = row.get("mhc_class", "").strip()
            chain = row.get("chain", "").strip()
            species = row.get("species", "").strip()
            species_category = row.get("species_category", "").strip()
            species_prefix = row.get("species_prefix", "").strip()
            source = row.get("source", "genbank").strip() or "genbank"
            accession = row.get("accession", "").strip()
            fragment = source_fragment_flag(row)

            parsed = parse_allele_name(allele_raw)
            if parsed is not None:
                allele_normalized = canonical_allele_name(parsed, allele_fields=2)
                two_field = allele_normalized
                gene_obj = getattr(parsed, "gene", None)
                if gene_obj is not None and gene_obj.name:
                    gene = str(gene_obj.name)
                sp_obj = getattr(parsed, "species", None)
                if sp_obj is not None:
                    species_prefix = canonical_species_prefix(sp_obj) or species_prefix
                    # Provisional accessions share a nomenclature prefix across
                    # taxa. Keep the deposited organism, including hybrid cattle.
                    if sp_obj.name and not isinstance(parsed, mhcgnomes.AccessionedAllele):
                        species = sp_obj.name
            else:
                allele_normalized = allele_raw
                two_field = allele_raw

            features = analyze_sequence(seq)
            groove = parse_domain_record(
                seq,
                mhc_class=mhc_class,
                gene=gene,
                allele=allele_normalized,
                chain=chain,
                species=species,
                features=features,
            )
            mature_start = groove.mature_start if groove and groove.ok and groove.mature_start > 0 else 0
            mature_start, has_sp, sp_seq = _signal_peptide_fields(
                seq,
                mature_start,
                species_category,
                mhc_class,
                features=features,
            )
            rows.append(
                {
                    "allele_raw": allele_raw,
                    "allele_normalized": allele_normalized,
                    "two_field_allele": two_field,
                    "gene": gene,
                    "mhc_class": mhc_class,
                    "chain": chain,
                    "species": species,
                    "species_category": species_category,
                    "species_prefix": species_prefix,
                    "source": source,
                    "source_id": accession,
                    "seq_len": str(len(seq)),
                    "sequence": seq,
                    "has_signal_peptide": str(has_sp),
                    "signal_peptide_len": str(mature_start),
                    "signal_peptide_seq": sp_seq,
                    "is_null": "False",
                    "is_questionable": str(fragment == "True"),
                    "is_pseudogene": "False",
                    "source_is_fragment": fragment,
                }
            )
    return rows


def parse_diverse_gene_class(gene: str, *, species: str) -> Optional[dict]:
    """Resolve MHC class and chain for a diverse-bundle gene label.

    Unwraps synthetic ``~ortho:Species|Prefix:Gene`` and
    ``~ref:Species|Acc:Token`` tags before delegating to :func:`parse_gene_class`.
    For unwrapped synthetic tags, requires an explicit ``chain`` (``"alpha"`` or
    ``"beta"``) and skips ``*-like`` labels to avoid heuristic false positives.
    """
    token = (gene or "").strip()
    if not token:
        return None
    if token.startswith("~ortho:") and "|" in token:
        mid = token.split("|", 1)[1]
        if ":" in mid:
            prefix, gene_part = mid.split(":", 1)
            prefix = prefix.strip()
            gene_part = gene_part.strip()
            if not gene_part or gene_part.lower().endswith("-like"):
                return None
            candidate = gene_part if gene_part.upper().startswith(f"{prefix.upper()}-") else f"{prefix}-{gene_part}"
            pgc = parse_gene_class(candidate) or parse_gene_class(gene_part, species=species)
            if pgc and not pgc.get("non_mhc") and pgc.get("mhc_class") in ("I", "II") and pgc.get("chain") in ("alpha", "beta"):
                return pgc
        return None
    if token.startswith("~ref:") and ":" in token:
        tail = token.rsplit(":", 1)[-1].strip()
        if not tail or len(tail) < 2 or tail.lower().endswith("-like") or tail.upper() in ("I", "II", "MHC", "MHC-I", "MHC-II", "UNKNOWN", "B2M"):
            return None
        pgc = parse_gene_class(tail, species=species)
        if pgc and not pgc.get("non_mhc") and pgc.get("mhc_class") in ("I", "II") and pgc.get("chain") in ("alpha", "beta"):
            return pgc
        return None
    if token.startswith("~"):
        return None
    return parse_gene_class(token, species=species)


def load_diverse_mhc_references() -> List[dict]:
    """Load curated supplemental UniProt MHC sequences.

    The CSV keeps its historical ``diverse_mhc_sequences.csv`` filename, but
    today it serves as the curated supplemental UniProt bundle for taxa
    underrepresented in IMGT/HLA and IPD-MHC: reptiles, amphibians, birds,
    fish, sharks, marsupials, monotremes, bats, and cats (FLA).

    Verified UniProt accessions listed in ``curated_uniprot_alleles.csv`` are
    assigned their canonical allele names (e.g. ``TrichosurusVulpecula-UB*01:01``,
    ``Ptal-N*01:01``, ``AnasPlatyrhynchos-UAA*01``, ``FLA-E*003:01``).
    All other UniProt entries receive canonical ``mhcgnomes.AccessionedAllele``
    identifiers (``<SpeciesPrefix>-<Gene>*uniprot:<ACC>`` when a canonical gene
    resolves, or ``<SpeciesPrefix>-uniprot:<ACC>`` otherwise) while
    retaining the bare UniProt accession in ``allele_raw`` and ``source_id``.
    Every row receives a populated ``species_prefix``.
    """
    if not _DIVERSE_MHC_CSV.exists():
        return []
    curated_alleles = load_curated_uniprot_allele_map()
    species_prefix_cache: Dict[str, str] = {}
    rows = []
    from .datafiles import open_text_file

    with open_text_file(_DIVERSE_MHC_CSV, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            accession = row.get("uniprot_accession", "")
            gene = row.get("gene", "")
            mhc_class = row.get("mhc_class", "")
            chain = row.get("chain", "")
            organism = row.get("organism", "")
            source_group = row.get("source_group", "")
            seq = sanitize_protein_sequence(row.get("sequence", ""))
            fragment = source_fragment_flag(row)
            length = len(seq)

            if not seq or length < MIN_MHC_SEQUENCE_LEN:
                continue

            # Skip known non-MHC contaminants (by accession or gene symbol,
            # including ~ref:Species|Acc:Gene labels) unless explicitly curated.
            if accession in NON_MHC_ACCESSIONS:
                continue
            curated_entry = curated_alleles.get(accession)
            if curated_entry is None and gene and is_non_mhc_gene(gene, species=extract_latin_binomial(organism)):
                continue

            # Default: retain raw UniProt accession while promoting allele_name
            # to a curated allele or canonical mhcgnomes AccessionedAllele below.
            allele_raw = accession
            allele_name = accession
            species_out = organism

            # Source groups are authoritative for broad vertebrate taxonomy.
            # Within the catch-all mammal group, retain finer categories when
            # the organism itself is recognized (for example, ungulates).
            species_category = _DIVERSE_GROUP_TO_CATEGORY.get(source_group, "")
            if source_group == "other_mammal" or not species_category:
                species_category = normalize_mhc_species(organism) or species_category

            # Apply curated UniProt -> canonical allele mapping when verified.
            curated_resolved = False
            if curated_entry is not None:
                curated_allele_raw = (curated_entry.get("allele_name") or "").strip()
                curated_species = (curated_entry.get("species") or "").strip() or extract_latin_binomial(organism)
                parsed_curated = parse_allele_name(curated_allele_raw, species=curated_species) if curated_allele_raw else None
                if parsed_curated is not None:
                    curated_resolved = True
                    allele_raw = curated_allele_raw
                    allele_name = canonical_allele_name(parsed_curated, allele_fields=2)
                    gene_obj = getattr(parsed_curated, "gene", None)
                    if gene_obj is not None and gene_obj.name:
                        gene = str(gene_obj.name)
                    elif curated_entry.get("gene"):
                        gene = curated_entry["gene"].strip()
                    if curated_entry.get("mhc_class"):
                        mhc_class = curated_entry["mhc_class"].strip()
                    if curated_entry.get("chain"):
                        chain = curated_entry["chain"].strip()
                    species_out = curated_species
                    species_category = normalize_mhc_species(curated_species) or species_category
            elif gene:
                # Override mhc_class from mhcgnomes when the CSV value is
                # wrong or unknown — UniProt annotations frequently misclassify
                # RT1/H-2 class II genes (DOb, Ba, Eb, DQA, etc.) as class I.
                pgc = parse_diverse_gene_class(gene, species=extract_latin_binomial(organism))
                if pgc and pgc.get("mhc_class") in ("I", "II"):
                    mhc_class = pgc["mhc_class"]
                    if pgc.get("chain"):
                        chain = pgc["chain"]

            # Fix chain for class II unknowns: try class_ii_alpha_gene check
            if mhc_class == "II" and chain in ("unknown", ""):
                if gene and is_class_ii_alpha_gene(gene):
                    chain = "alpha"
                elif gene:
                    chain = "beta"

            # Emit canonical mhcgnomes-parseable AccessionedAllele identifiers
            # for uncurated UniProt rows (#150) while preserving the bare
            # accession in allele_raw and source_id.
            if not curated_resolved and accession:
                latin_species = extract_latin_binomial(species_out) or species_out
                accessioned = build_accessioned_allele(
                    species=latin_species,
                    accession_source="uniprot",
                    accession=accession,
                    gene=gene,
                    mhc_class=mhc_class,
                )
                if accessioned is not None:
                    allele_name = canonical_allele_name(accessioned)
                    gene = str(accessioned.gene.name) if accessioned.gene is not None and accessioned.gene.name else ""
                    if not mhc_class and accessioned.mhc_class:
                        mhc_class = normalize_mhc_class(accessioned.mhc_class) or mhc_class
                elif gene.startswith("~ref:"):
                    gene = ""

            species_prefix = species_prefix_cache.get(species_out)
            if species_prefix is None:
                species_prefix = _resolve_uniprot_species_prefix(species_out)
                species_prefix_cache[species_out] = species_prefix

            # This curated file is large (~20k rows), so keep the light-weight
            # SP-only path here, but run it through the same cached SP feature
            # bundle and refinement logic used elsewhere in the pipeline.
            features = analyze_sequence(seq)
            mature_start, has_sp, sp_seq = _signal_peptide_fields(
                seq,
                features.sp_estimate,
                species_category,
                mhc_class,
                features=features,
            )

            rows.append(
                {
                    "allele_raw": allele_raw,
                    "allele_normalized": allele_name,
                    "two_field_allele": allele_name,
                    "gene": gene,
                    "mhc_class": mhc_class,
                    "chain": chain,
                    "species": species_out,
                    "species_category": species_category,
                    "species_prefix": species_prefix,
                    "source": "uniprot",
                    "source_id": accession,
                    "seq_len": str(length),
                    "sequence": seq,
                    "has_signal_peptide": str(has_sp),
                    "signal_peptide_len": str(mature_start),
                    "signal_peptide_seq": sp_seq,
                    "is_null": "False",
                    "is_questionable": str(fragment == "True"),
                    "source_is_fragment": fragment,
                    "is_pseudogene": "False",
                }
            )
    return rows


# ---------------------------------------------------------------------------
# Step 1: Raw index
# ---------------------------------------------------------------------------


def build_raw_index(
    fasta_paths: List[Tuple[Path, str]],
    out_csv: Path,
) -> Dict[str, int]:
    """Parse all FASTA files into the raw index CSV.

    Returns stats dict.
    """
    records: Dict[str, dict] = {}
    stats = Counter(
        total=0,
        parsed=0,
        skipped=0,
        skipped_non_mhc=0,
        skipped_nucleotide=0,
        skipped_short=0,
        domain_parse_errors=0,
        duplicates=0,
        replaced=0,
    )

    for path, source_label in fasta_paths:
        for header, raw_seq in _iter_fasta_raw(path):
            stats["total"] += 1
            if looks_like_nucleotide(raw_seq):
                stats["skipped_nucleotide"] += 1
                continue
            seq = sanitize_protein_sequence(raw_seq)
            # Allow even very short/empty for the raw CSV — but skip nucleotide
            source_id = extract_source_id(header, source_label)
            try:
                resolved = resolve_header_allele(header)
            except (ValueError, mhcgnomes.ParseError):
                stats["skipped"] += 1
                continue

            normalized = resolved.allele_normalized
            two_field = resolved.two_field_allele
            gene = resolved.gene
            mhc_class = resolved.mhc_class
            species_raw = resolved.species
            allele_token = resolved.allele_raw

            # Skip non-MHC genes in IMGT/IPD FASTAs (e.g. TAP1, TAP2)
            if gene and is_non_mhc_gene(gene, species=species_raw or None):
                stats["skipped_non_mhc"] += 1
                continue

            chain = infer_chain(gene, mhc_class)
            species_fine = species_raw
            species_category = normalize_mhc_species(species_fine) or ""
            species_prefix = resolved.species_prefix

            # Groove parse to infer mature protein start.
            # signal_peptide_len stores the mature_start offset from the
            # groove parser (useful for alignment even when no true SP is
            # present).  has_signal_peptide is only True when the sequence
            # actually begins with Met and the offset is plausible.
            features = analyze_sequence(seq)
            groove = parse_domain_record(
                seq,
                mhc_class=mhc_class,
                gene=gene,
                allele=normalized,
                chain=chain,
                species=species_raw,
                features=features,
                stats=stats,
            )
            mature_start = groove.mature_start if groove and groove.ok and groove.mature_start > 0 else 0
            mature_start, has_sp, sp_seq = _signal_peptide_fields(
                seq,
                mature_start,
                species_category,
                mhc_class,
                features=features,
            )

            row = {
                "allele_raw": allele_token,
                "allele_normalized": normalized,
                "two_field_allele": two_field,
                "gene": gene,
                "mhc_class": mhc_class,
                "chain": chain,
                "species": species_fine,
                "species_category": species_category,
                "species_prefix": species_prefix,
                "source": source_label,
                "source_id": source_id,
                "seq_len": str(len(seq)),
                "sequence": seq,
                "has_signal_peptide": str(has_sp),
                "signal_peptide_len": str(mature_start),
                "signal_peptide_seq": sp_seq,
                "is_null": str(resolved.is_null),
                "is_questionable": str(resolved.is_questionable),
                "is_pseudogene": str(resolved.is_pseudogene),
            }

            # Dedup: prefer IMGT, prefer protein, prefer longer
            if normalized in records:
                existing = records[normalized]
                if looks_like_nucleotide(existing["sequence"]):
                    records[normalized] = row
                    stats["replaced"] += 1
                elif existing["source"] != "imgt" and source_label == "imgt":
                    records[normalized] = row
                    stats["replaced"] += 1
                elif (existing["source"] == source_label or (existing["source"] != "imgt" and source_label != "imgt")) and len(seq) > len(
                    existing["sequence"]
                ):
                    records[normalized] = row
                    stats["replaced"] += 1
                else:
                    stats["duplicates"] += 1
                continue

            records[normalized] = row
            stats["parsed"] += 1

    # Inject curated B2M reference sequences
    b2m_rows = load_b2m_references()
    for b2m in b2m_rows:
        key = b2m["allele_normalized"]
        if key not in records:
            records[key] = b2m
            stats["parsed"] += 1
            stats["b2m_references"] = stats.get("b2m_references", 0) + 1

    # Inject curated mouse H-2 reference sequences
    h2_rows = load_mouse_h2_references()
    for h2 in h2_rows:
        key = h2["allele_normalized"]
        if key not in records:
            records[key] = h2
            stats["parsed"] += 1
            stats["h2_references"] = stats.get("h2_references", 0) + 1
        elif len(h2["sequence"]) > len(records[key]["sequence"]):
            records[key] = h2
            stats["replaced"] += 1

    # Inject curated rat RT1 reference sequences (replace shorter/empty IPD fragments)
    rt1_rows = load_rat_rt1_references()
    for rt1 in rt1_rows:
        key = rt1["allele_normalized"]
        if key not in records:
            records[key] = rt1
            stats["parsed"] += 1
            stats["rt1_references"] = stats.get("rt1_references", 0) + 1
        elif len(rt1["sequence"]) > len(records[key]["sequence"]):
            records[key] = rt1
            stats["replaced"] += 1

    # Inject curated supplemental UniProt MHC sequences for underrepresented taxa.
    diverse_rows = load_diverse_mhc_references()
    for dr in diverse_rows:
        key = dr["allele_normalized"]
        if key not in records:
            records[key] = dr
            stats["parsed"] += 1
            stats["diverse_references"] = stats.get("diverse_references", 0) + 1

    # Inject Tasmanian devil SahaI alleles from GenBank (non-IPD).
    saha_rows = load_genbank_saha_references()
    for sr in saha_rows:
        key = sr["allele_normalized"]
        if key not in records:
            records[key] = sr
            stats["parsed"] += 1
            stats["genbank_saha_references"] = stats.get("genbank_saha_references", 0) + 1
        elif records[key].get("source") == "genbank" and len(sr["sequence"]) > len(records[key]["sequence"]):
            records[key] = sr
            stats["replaced"] += 1

    # Inject curated primary-source GenBank/PDB alleles missing from IPD-MHC.
    curated_gb_rows = load_curated_genbank_references()
    for gr in curated_gb_rows:
        key = gr["allele_normalized"]
        if key not in records:
            records[key] = gr
            stats["parsed"] += 1
            stats["curated_genbank_references"] = stats.get("curated_genbank_references", 0) + 1
        elif len(gr["sequence"]) > len(records[key]["sequence"]):
            records[key] = gr
            stats["replaced"] += 1

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=RAW_FIELDS)
        writer.writeheader()
        for key in sorted(records.keys()):
            row = records[key]
            writer.writerow({**row, **uniprot_provenance(row["source"], row["source_id"], row["sequence"])})

    return dict(stats)


def parse_domain_record(
    seq: str,
    *,
    mhc_class: str,
    gene: str,
    allele: str,
    chain: str = "",
    species: str = "",
    features: Optional[SequenceFeatures] = None,
    stats: Optional[Counter] = None,
) -> Optional[AlleleRecord]:
    """Run :func:`decompose_domains` for a pipeline record, skipping B2M/unknown class.

    Expected per-record ``ValueError`` / ``mhcgnomes.ParseError`` failures are
    counted in ``stats["domain_parse_errors"]`` when *stats* is provided;
    unexpected exceptions propagate.
    """
    gene_upper = (gene or "").strip().upper()
    if gene_upper in ("B2M", "BETA-2-MICROGLOBULIN"):
        return None
    nc = normalize_mhc_class(mhc_class)
    if nc not in {"I", "II"}:
        return None
    try:
        if features is None:
            features = analyze_sequence(seq)
        chain_token = str(chain or "").strip().lower()
        chain_hint = None if chain_token in {"", "unknown"} else chain
        return decompose_domains(
            seq,
            mhc_class=nc,
            chain=chain_hint,
            allele=allele,
            gene=gene,
            species=species or None,
            features=features,
        )
    except (ValueError, mhcgnomes.ParseError):
        if stats is not None:
            stats["domain_parse_errors"] += 1
        return None


# ---------------------------------------------------------------------------
# Step 2: Full sequences (two-field representative selection)
# ---------------------------------------------------------------------------


def _unique_by_sequence(members: List[dict]) -> List[dict]:
    """Deduplicate by sequence content, keeping the longest normalized name."""
    chosen: Dict[str, dict] = {}
    for m in members:
        seq = m["sequence"]
        cur = chosen.get(seq)
        if cur is None:
            chosen[seq] = m
        elif len(m["allele_normalized"]) > len(cur["allele_normalized"]):
            chosen[seq] = m
    return list(chosen.values())


def _merge_sequences_with_exact_overlap(
    left: str,
    right: str,
    *,
    min_overlap: int,
) -> Optional[str]:
    """Try to merge two sequences that share an exact overlap region."""
    left_seq = left.strip().upper()
    right_seq = right.strip().upper()
    if not left_seq or not right_seq:
        return None
    if right_seq in left_seq:
        return left_seq
    if left_seq in right_seq:
        return right_seq

    candidates: List[Tuple[int, int, str]] = []
    min_offset = -(len(right_seq) - min_overlap)
    max_offset = len(left_seq) - min_overlap
    for offset in range(min_offset, max_offset + 1):
        left_start = max(0, offset)
        right_start = max(0, -offset)
        overlap_len = min(
            len(left_seq) - left_start,
            len(right_seq) - right_start,
        )
        if overlap_len < min_overlap:
            continue
        if left_seq[left_start : left_start + overlap_len] != right_seq[right_start : right_start + overlap_len]:
            continue
        merged_start = min(0, offset)
        merged_end = max(len(left_seq), offset + len(right_seq))
        merged_chars: List[str] = []
        conflict = False
        for pos in range(merged_start, merged_end):
            left_char = left_seq[pos] if 0 <= pos < len(left_seq) else ""
            right_pos = pos - offset
            right_char = right_seq[right_pos] if 0 <= right_pos < len(right_seq) else ""
            if left_char and right_char and left_char != right_char:
                conflict = True
                break
            merged_chars.append(left_char or right_char)
        if conflict:
            continue
        candidates.append((overlap_len, len(merged_chars), "".join(merged_chars)))

    if not candidates:
        return None
    candidates.sort(key=lambda item: (-item[0], item[1], item[2]))
    best_overlap, best_len, best_seq = candidates[0]
    tied = [s for o, ln, s in candidates if o == best_overlap and ln == best_len]
    if len(set(tied)) != 1:
        return None
    return best_seq


def _try_assemble_overlap(
    unique_records: List[dict],
    group_key: str,
    *,
    min_overlap: int = 80,
) -> Optional[Tuple[str, dict]]:
    """Try to assemble a full-length sequence from overlapping fragments.

    Returns (assembled_sequence, anchor_record) or None.
    """
    sorted_recs = sorted(unique_records, key=lambda r: (-len(r["sequence"]), r["allele_normalized"]))
    if len(sorted_recs) <= 1:
        return None

    anchor = sorted_recs[0]
    consensus = anchor["sequence"].strip().upper()
    if not consensus:
        return None

    min_seq_len = min(len(r["sequence"].strip()) for r in sorted_recs)
    effective_min_overlap = min(min_overlap, max(50, int(0.8 * min_seq_len)))

    for rec in sorted_recs[1:]:
        seq = rec["sequence"].strip().upper()
        if not seq:
            return None
        merged = _merge_sequences_with_exact_overlap(consensus, seq, min_overlap=effective_min_overlap)
        if merged is None:
            return None
        consensus = merged

    # Verify the assembled sequence produces a valid groove
    groove = parse_domain_record(
        consensus,
        mhc_class=anchor.get("mhc_class", ""),
        gene=anchor.get("gene", ""),
        allele=group_key,
        chain=anchor.get("chain", ""),
        species=anchor.get("species", ""),
    )
    if groove is None or not groove.ok:
        return None

    return consensus, anchor


def _has_parsed_groove(groove: Optional[AlleleRecord]) -> bool:
    """Return True if *groove* carries at least one parsed groove segment."""
    return groove is not None and groove.status != "missing_groove" and bool(groove.groove1 or groove.groove2)


def _imgt_grooves_equivalent(
    parsed_members: List[Tuple[dict, AlleleRecord]],
) -> bool:
    """Return True when all groove-bearing members share an identical canonical IMGT core.

    Ignores N-terminal overhangs upstream of IMGT pos 1 (SP-boundary indels),
    C-terminal overhangs downstream of the canonical domain (exon-edge partial
    codon ``X`` stubs), and ambiguous ``X`` residues, while preserving any real
    coding substitution inside canonical IMGT groove positions as a conflict.
    """
    if len(parsed_members) < 2:
        return False

    aligned = []
    for _, groove in parsed_members:
        aln = align_groove_to_imgt(groove.groove1, groove.groove2, mhc_class=groove.mhc_class)
        domains = [d for d in (aln.alpha1, aln.alpha2) if d is not None]
        if not domains:
            return False
        if any(d.score <= 0.0 or len(d.imgt_to_aa) < 40 for d in domains):
            return False
        aligned.append(aln)

    anchor = aligned[0]
    for other in aligned[1:]:
        for d0, d1 in ((anchor.alpha1, other.alpha1), (anchor.alpha2, other.alpha2)):
            if d1 is None:
                continue
            if d0 is None:
                return False
            shared = set(d0.imgt_to_aa) & set(d1.imgt_to_aa)
            if len(shared) < 30:
                return False
            for pos in shared:
                v0 = d0.imgt_to_aa[pos]
                v1 = d1.imgt_to_aa[pos]
                if v0 != v1 and v0 != "X" and v1 != "X":
                    return False

    return True


def _sp_len_from_row(row: dict) -> int:
    """Get signal peptide length (= mature start offset) from a raw CSV row."""
    try:
        return int(row.get("signal_peptide_len", "0") or "0")
    except (ValueError, TypeError):
        return 0


def _classify_group(
    group_key: str,
    members: List[dict],
) -> Tuple[Optional[dict], Optional[str], str, Optional[dict]]:
    """Classify a two-field allele group and select a representative.

    Returns (representative_row_or_None, assembled_seq_or_None, policy, details).
    Policy is one of: unique, curated_cdna_translation, nested_longest, nested_longest_mature,
    assembled_overlap, groove_equivalent, conflict_same_length, conflict_non_nested.
    """
    unique = _unique_by_sequence(members)

    # 1. All map to one protein → trivial
    if len(unique) <= 1:
        rep = unique[0] if unique else members[0]
        policy = "curated_cdna_translation" if rep.get("source") == "ipd_mhc_cdna" else "unique"
        return rep, None, policy, None

    # 2. Check nested containment: does the longest contain all others?
    sorted_by_len = sorted(unique, key=lambda r: (-len(r["sequence"]), r["allele_normalized"]))
    longest = sorted_by_len[0]
    longest_seq = longest["sequence"]
    all_nested = all(r["sequence"] in longest_seq for r in sorted_by_len[1:])
    if all_nested:
        return longest, None, "nested_longest", None

    # 2b. Mature-protein alignment: sequences may differ only in signal peptide.
    #     Strip signal peptides and re-check nesting on the mature portions.
    mature_data = []
    has_any_sp = False
    for r in sorted_by_len:
        ms = _sp_len_from_row(r)
        if ms > 0:
            has_any_sp = True
        mature = r["sequence"][ms:].upper()
        mature_data.append((r, mature, ms))

    if has_any_sp:
        mature_sorted = sorted(
            mature_data,
            key=lambda x: (-len(x[1]), x[0]["allele_normalized"]),
        )
        longest_mature_seq = mature_sorted[0][1]

        if longest_mature_seq:
            all_nested_mature = all(m_seq in longest_mature_seq for _, m_seq, _ in mature_sorted[1:] if m_seq)
            if all_nested_mature:
                details = {
                    "type": "mature_aligned",
                    "alleles": [(r["allele_normalized"], len(r["sequence"]), ms) for r, _, ms in mature_data],
                }
                return mature_sorted[0][0], None, "nested_longest_mature", details

    # 3. Try overlap assembly
    assembled = _try_assemble_overlap(unique, group_key)
    if assembled is not None:
        assembled_seq, anchor = assembled
        return anchor, assembled_seq, "assembled_overlap", None

    # 4. Groove equivalence: parse domains for unique members.
    #    If a group mixes valid groove-bearing alleles with non-groove /
    #    out-of-frame (`missing_groove`) deposits, discard the non-groove
    #    members and resolve on the groove-bearing subset.
    parsed_members: List[Tuple[dict, Optional[AlleleRecord]]] = []
    for rec in sorted_by_len:
        groove = parse_domain_record(
            rec["sequence"],
            mhc_class=rec.get("mhc_class", ""),
            gene=rec.get("gene", ""),
            allele=rec.get("allele_normalized", ""),
            chain=rec.get("chain", ""),
            species=rec.get("species", ""),
        )
        parsed_members.append((rec, groove))

    with_groove = [(rec, g) for rec, g in parsed_members if _has_parsed_groove(g)]
    if with_groove and len(with_groove) < len(parsed_members):
        if len(with_groove) == 1:
            return with_groove[0][0], None, "groove_equivalent", None
        return _classify_group(group_key, [rec for rec, _ in with_groove])

    ok_members: List[Tuple[dict, AlleleRecord]] = [(rec, g) for rec, g in parsed_members if g is not None and g.ok]
    all_have_sig = len(ok_members) == len(parsed_members) and bool(ok_members)

    if all_have_sig:
        signatures: Dict[Tuple[str, str], List[dict]] = {}
        rec_sigs: List[Tuple[dict, Tuple[str, str]]] = []
        for rec, g in ok_members:
            sig = (g.groove1.upper(), g.groove2.upper())
            signatures.setdefault(sig, []).append(rec)
            rec_sigs.append((rec, sig))

        if len(signatures) == 1:
            # All produce the exact same groove — pick the longest
            return sorted_by_len[0], None, "groove_equivalent", None

        # Shorter exon fragments can trim 1-4 aa off a groove boundary while
        # full-length alleles differ only outside the groove (e.g., cytoplasmic tail).
        # If every member's groove halves nest identically inside the longest
        # member's groove halves, the group is groove-equivalent.
        anchor_g1, anchor_g2 = rec_sigs[0][1]
        if (anchor_g1 or anchor_g2) and all(((not g1) or (g1 in anchor_g1)) and ((not g2) or (g2 in anchor_g2)) for _, (g1, g2) in rec_sigs[1:]):
            return sorted_by_len[0], None, "groove_equivalent", None

        # Canonical IMGT groove-core equivalence: members that differ only in
        # N-terminal overhangs upstream of IMGT pos 1 or C-terminal partial-codon
        # overhangs downstream of the canonical domain share the exact same
        # binding groove.
        if _imgt_grooves_equivalent(ok_members):
            return sorted_by_len[0], None, "groove_equivalent", None

    # 5. Conflict — cannot resolve.  Collect details for the merge report.
    conflict_alleles = []
    for r in sorted_by_len:
        try:
            two_field_check = normalize_allele_name(r["allele_normalized"])
        except (ValueError, mhcgnomes.ParseError):
            two_field_check = r.get("two_field_allele", "")
        conflict_alleles.append(
            {
                "allele": r["allele_normalized"],
                "length": len(r["sequence"]),
                "mature_start": _sp_len_from_row(r),
                "two_field_check": two_field_check,
            }
        )
    # Find the first non-nesting pair (mature-aligned) for the report
    mature_mismatches = []
    mm_pair = ("", "")
    mm_offset = 0
    if len(mature_data) >= 2:
        mature_sorted_for_mm = sorted(
            mature_data,
            key=lambda x: (-len(x[1]), x[0]["allele_normalized"]),
        )
        m1_rec, m1, _ = mature_sorted_for_mm[0]
        # Find the first member that doesn't nest in the longest
        m2_rec = None
        m2 = ""
        for rec, mat, _ in mature_sorted_for_mm[1:]:
            if mat and mat not in m1:
                m2_rec = rec
                m2 = mat
                break
        if m2_rec is None:
            # All nest — shouldn't happen for conflicts, but just compare top two
            m2_rec = mature_sorted_for_mm[1][0]
            m2 = mature_sorted_for_mm[1][1]
        if m2:
            mm_pair = (m1_rec["allele_normalized"], m2_rec["allele_normalized"])
            # Try substring alignment — find best offset
            best_offset = 0
            best_count = sum(1 for i in range(min(len(m1), len(m2))) if m1[i] != m2[i])
            for off in range(1, max(1, len(m1) - len(m2) + 1)):
                count = sum(1 for i in range(len(m2)) if m1[off + i] != m2[i])
                if count < best_count:
                    best_count = count
                    best_offset = off
            mm_offset = best_offset
            for i in range(min(len(m2), len(m1) - best_offset)):
                if m1[best_offset + i] != m2[i]:
                    mature_mismatches.append((best_offset + i, m1[best_offset + i], m2[i]))

    details = {
        "type": "conflict",
        "alleles": conflict_alleles,
        "n_unique": len(unique),
        "unique_lengths": sorted([len(r["sequence"]) for r in unique], reverse=True),
        "mature_mismatches": mature_mismatches[:30],
        "mature_mismatch_pair": mm_pair,
        "mature_mismatch_offset": mm_offset,
        "two_field_consistent": all(a["two_field_check"] == group_key for a in conflict_alleles),
    }

    lengths = sorted({len(r["sequence"]) for r in unique})
    if len(lengths) == 1:
        return None, None, "conflict_same_length", details
    return None, None, "conflict_non_nested", details


def emit_full_row(
    group_key: str,
    representative: dict,
    policy: str,
    seq: str,
    groove: Optional[AlleleRecord],
) -> dict:
    """Build a row for mhc-full-seqs.csv (includes groove decomposition)."""

    def _realign_domains_to_refined_start(record: AlleleRecord, refined_start: int) -> AlleleRecord:
        """Keep emitted domain slices aligned when SP refinement shifts mature_start."""
        if not record.ok or refined_start == record.mature_start:
            return record

        if record.status == "alpha2_only":
            return replace(record, mature_start=refined_start)

        if any(
            flag in record.flags
            for flag in (
                "imgt_trimmed_n_overhang",
                "imgt_recovered_upstream_alpha1",
                "imgt_recovered_class_ii_groove",
                "imgt_recovered_class_i_groove",
                "imgt_realigned_shifted_groove",
            )
        ):
            return replace(record, mature_start=refined_start)

        old_start = record.mature_start
        if refined_start < 0 or refined_start > len(seq) or old_start < 0 or old_start > len(seq):
            return record

        if record.mhc_class == "I":
            groove1_end = old_start + record.groove1_len
            groove2_end = groove1_end + record.groove2_len
            ig_end = groove2_end + record.ig_domain_len
            groove1 = seq[refined_start:groove1_end]
            groove2 = seq[groove1_end:groove2_end]
            ig_domain = seq[groove2_end:ig_end]
            tail = seq[ig_end:]
            return replace(
                record,
                mature_start=refined_start,
                groove_seq=groove1 + groove2,
                groove1=groove1,
                groove2=groove2,
                groove1_len=len(groove1),
                groove2_len=len(groove2),
                ig_domain=ig_domain,
                ig_domain_len=len(ig_domain),
                tail=tail,
                tail_len=len(tail),
            )

        if record.chain == "alpha":
            groove1_end = old_start + record.groove1_len
            ig_end = groove1_end + record.ig_domain_len
            groove1 = seq[refined_start:groove1_end]
            ig_domain = seq[groove1_end:ig_end]
            tail = seq[ig_end:]
            return replace(
                record,
                mature_start=refined_start,
                groove_seq=groove1,
                groove1=groove1,
                groove2="",
                groove1_len=len(groove1),
                groove2_len=0,
                ig_domain=ig_domain,
                ig_domain_len=len(ig_domain),
                tail=tail,
                tail_len=len(tail),
            )

        if record.chain == "beta":
            groove2_end = old_start + record.groove2_len
            ig_end = groove2_end + record.ig_domain_len
            groove2 = seq[refined_start:groove2_end]
            ig_domain = seq[groove2_end:ig_end]
            tail = seq[ig_end:]
            return replace(
                record,
                mature_start=refined_start,
                groove_seq=groove2,
                groove1="",
                groove2=groove2,
                groove1_len=0,
                groove2_len=len(groove2),
                ig_domain=ig_domain,
                ig_domain_len=len(ig_domain),
                tail=tail,
                tail_len=len(tail),
            )

        return record

    raw_mature_start = groove.mature_start if groove and groove.ok else 0
    if representative.get("chain") == "B2M":
        mature_start = int(representative.get("signal_peptide_len") or 0)
    else:
        sp_features = analyze_sequence(seq) if seq else None
        mature_start, _, _ = _signal_peptide_fields(
            seq,
            raw_mature_start,
            representative.get("species_category", ""),
            groove.mhc_class if groove else representative.get("mhc_class", ""),
            features=sp_features,
        )
    # Never let SP refinement push the N-terminal groove segment further outside
    # its canonical domain length bounds than decompose_domains() already placed
    # it (e.g. resetting a valid non-Met/vertebrate mature_start back to 0 and
    # gluing the leader onto the groove, or shifting cleavage past the domain
    # boundary). When decompose_domains() over-predicted an SP on a mature-only
    # protein, raw_len is too short while refined_len=raw_len+raw_mature_start
    # lands inside [lo, hi], so resetting to 0 is still allowed.
    if groove and groove.ok and raw_mature_start > 0 and mature_start != raw_mature_start:
        if any(
            flag in groove.flags
            for flag in (
                "imgt_trimmed_n_overhang",
                "imgt_recovered_upstream_alpha1",
                "imgt_recovered_class_ii_groove",
                "imgt_recovered_class_i_groove",
                "imgt_realigned_shifted_groove",
            )
        ):
            if mature_start == 0:
                mature_start = raw_mature_start
        else:
            if groove.mhc_class == "I":
                raw_len, lo, hi = groove.groove1_len, 80, 100
            elif groove.mhc_class == "II" and groove.chain == "alpha":
                raw_len, lo, hi = groove.groove1_len, 70, 98
            elif groove.mhc_class == "II" and groove.chain == "beta":
                raw_len, lo, hi = groove.groove2_len, 80, 105
            else:
                raw_len, lo, hi = 0, 0, 0

            if raw_len > 0:
                refined_len = raw_len + (raw_mature_start - mature_start)

                def _dist_to_range(val: int, low: int, high: int) -> int:
                    if val < low:
                        return low - val
                    if val > high:
                        return val - high
                    return 0

                if _dist_to_range(refined_len, lo, hi) > _dist_to_range(raw_len, lo, hi):
                    mature_start = raw_mature_start
    if groove and groove.status == "alpha2_only" and mature_start > raw_mature_start:
        # Refinement cannot move cleavage inside the retained alpha2 fragment.
        first_residue = seq.find(groove.groove2, raw_mature_start)
        if raw_mature_start <= first_residue < mature_start:
            mature_start = raw_mature_start
    aligned_groove = _realign_domains_to_refined_start(groove, mature_start) if groove else None
    mature_seq = aligned_groove.mature_sequence if aligned_groove and aligned_groove.ok else (seq[mature_start:] if mature_start > 0 else seq)

    gene = representative.get("gene", "")
    gene_upper = gene.strip().upper()
    is_non_groove = gene_upper in NON_GROOVE_GENES or gene_upper in ("B2M", "BETA-2-MICROGLOBULIN")

    if aligned_groove:
        groove_status = aligned_groove.status
    elif is_non_groove:
        groove_status = "not_applicable"
    else:
        groove_status = ""

    suffix = allele_suffix_flags(representative.get("allele_normalized", ""))
    is_null = suffix["is_null"] or representative.get("is_null") == "True"
    is_questionable = suffix["is_questionable"] or representative.get("is_questionable") == "True"
    is_pseudogene = suffix["is_pseudogene"] or representative.get("is_pseudogene") == "True"
    is_functional = groove_status in FUNCTIONAL_GROOVE_STATUSES and not is_null and not is_pseudogene
    return {
        "two_field_allele": group_key,
        "representative_allele": representative.get("allele_normalized", ""),
        "protein_seq_selection": policy,
        "gene": gene,
        "mhc_class": representative.get("mhc_class", ""),
        "chain": representative.get("chain", ""),
        "species": representative.get("species", ""),
        "species_category": representative.get("species_category", ""),
        "species_prefix": representative.get("species_prefix", ""),
        "source": representative.get("source", ""),
        "source_id": representative.get("source_id", ""),
        "registry_id": representative.get("registry_id", ""),
        "nucleotide_id": representative.get("nucleotide_id", ""),
        "seq_len": str(len(seq)),
        "sequence": seq,
        "mature_start": str(mature_start),
        "mature_sequence": mature_seq,
        "groove1": aligned_groove.groove1 if aligned_groove else "",
        "groove2": aligned_groove.groove2 if aligned_groove else "",
        "groove_seq": aligned_groove.groove_seq if aligned_groove else "",
        "groove1_len": str(aligned_groove.groove1_len) if aligned_groove else "0",
        "groove2_len": str(aligned_groove.groove2_len) if aligned_groove else "0",
        "ig_domain": aligned_groove.ig_domain if aligned_groove else "",
        "ig_domain_len": str(aligned_groove.ig_domain_len) if aligned_groove else "0",
        "tail": aligned_groove.tail if aligned_groove else "",
        "tail_len": str(aligned_groove.tail_len) if aligned_groove else "0",
        "domain_architecture": aligned_groove.domain_architecture if aligned_groove else "",
        "domain_spans": aligned_groove.domain_spans if aligned_groove else "",
        "groove_status": groove_status,
        "groove_flags": ",".join(aligned_groove.flags) if aligned_groove and aligned_groove.flags else "",
        "anchor_type": aligned_groove.anchor_type if aligned_groove else "",
        "is_null": str(is_null),
        "is_questionable": str(is_questionable),
        "is_pseudogene": str(is_pseudogene),
        "is_functional": str(is_functional),
        "source_is_fragment": representative.get("source_is_fragment", ""),
        "source_signal_evidence": representative.get("source_signal_evidence", ""),
        "source_signal_evidence_source": representative.get("source_signal_evidence_source", ""),
        **uniprot_provenance(representative.get("source", ""), representative.get("source_id", ""), seq),
    }


def _write_merge_report(
    report_path: Path,
    stats: Counter,
    mature_aligned_entries: List[Tuple[str, dict]],
    conflict_entries: List[Tuple[str, dict]],
) -> None:
    """Write a human-readable merge report alongside the full-seqs CSV."""
    from datetime import date

    lines: List[str] = []
    lines.append("mhcseqs Merge Report")
    lines.append("=" * 60)
    lines.append(f"Generated: {date.today().isoformat()}")
    lines.append("")

    lines.append("Summary")
    lines.append("-" * 40)
    lines.append(f"Total two-field groups processed:     {stats['total_groups']}")
    lines.append(f"  unique:                             {stats['policy_unique']}")
    if stats.get("policy_curated_cdna_translation"):
        lines.append(f"  curated cDNA translation:           {stats['policy_curated_cdna_translation']}")
    if stats.get("policy_deposited_translation"):
        lines.append(f"  deposited translation:              {stats['policy_deposited_translation']}")
    lines.append(f"  nested_longest:                     {stats['policy_nested_longest']}")
    lines.append(f"  nested_longest [mature-aligned]:    {stats['policy_nested_longest_mature']}")
    lines.append(f"  assembled_overlap:                  {stats['policy_assembled_overlap']}")
    lines.append(f"  groove_equivalent:                  {stats['policy_groove_equivalent']}")
    n_conflict = stats["policy_conflict_same_length"] + stats["policy_conflict_non_nested"]
    lines.append(f"  conflict (unresolved):              {n_conflict}")
    lines.append(f"  longest_no_groove:                  {stats['policy_longest_no_groove']}")
    lines.append(f"  excluded_all_null:                  {stats['excluded_all_null']}")
    lines.append(f"  excluded_all_short (<{MIN_MHC_SEQUENCE_LEN} aa):       {stats['excluded_all_short']}")
    lines.append(f"  domain_parse_errors:                {stats['domain_parse_errors']}")
    lines.append(f"  with_representative:                {stats['with_representative']}")
    lines.append("")

    # Mature-aligned groups
    if mature_aligned_entries:
        lines.append(f"Mature-aligned groups ({len(mature_aligned_entries)} signal peptide offset conflicts resolved)")
        lines.append("-" * 60)
        for group_key, details in mature_aligned_entries:
            lines.append(f"  {group_key}:")
            for allele, raw_len, sp_len in details.get("alleles", []):
                mature_len = raw_len - sp_len
                lines.append(f"    {allele} — {raw_len} aa (signal: {sp_len}, mature: {mature_len})")
        lines.append("")

    # Conflict groups
    if conflict_entries:
        lines.append(f"Conflict groups ({len(conflict_entries)} remaining)")
        lines.append("-" * 60)
        for group_key, details in conflict_entries:
            n_unique = details.get("n_unique", "?")
            lengths = details.get("unique_lengths", [])
            consistent = details.get("two_field_consistent", True)
            lines.append(f"  {group_key}:")
            lines.append(f"    {n_unique} unique sequences (lengths: {', '.join(str(x) for x in lengths)})")
            if not consistent:
                lines.append("    *** TWO-FIELD NORMALIZATION MISMATCH — alleles may not belong to this group ***")
            for a in details.get("alleles", []):
                flag = ""
                if a["two_field_check"] != group_key:
                    flag = f"  *** normalizes to {a['two_field_check']} ***"
                lines.append(f"    {a['allele']} — {a['length']} aa (mature_start={a['mature_start']}){flag}")
            mismatches = details.get("mature_mismatches", [])
            mm_offset = details.get("mature_mismatch_offset", 0)
            mm_pair = details.get("mature_mismatch_pair", ("", ""))
            if mismatches:
                offset_note = f", offset {mm_offset}" if mm_offset else ""
                pair_note = f" ({mm_pair[0]} vs {mm_pair[1]})" if mm_pair[0] else ""
                lines.append(f"    Mature-aligned mismatches{pair_note}{offset_note}: {len(mismatches)} positions")
                for pos, c1, c2 in mismatches[:10]:
                    lines.append(f"      mature pos {pos}: {c1} vs {c2}")
                if len(mismatches) > 10:
                    lines.append(f"      ... and {len(mismatches) - 10} more")
            lines.append("")

    report_path.parent.mkdir(parents=True, exist_ok=True)
    with open(report_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


def load_ipd_mhc_translations() -> dict[str, dict[str, str]]:
    """Read reviewed complete GenBank translations keyed by the IPD-MHC accession."""
    translations = {}
    with IPD_MHC_TRANSLATIONS_CSV.open(encoding="utf-8") as handle:
        for record in csv.DictReader(handle):
            accession = record["registry_id"]
            if accession in translations or not all(record.values()):
                raise ValueError(f"Duplicate or incomplete IPD-MHC translation for {accession}")
            translations[accession] = record
    return translations


def deposited_translation(representative: dict, translations: dict[str, dict[str, str]]) -> dict | None:
    """Complete a reviewed IPD-MHC fragment only while its original identity and sequence match."""
    if representative.get("source") != "ipd_mhc":
        return None
    record = translations.get(representative["source_id"])
    if not record or representative["allele_normalized"] != record["allele"]:
        return None
    original = representative["sequence"]
    if hashlib.sha256(original.encode("ascii")).hexdigest() != record["registry_sha256"]:
        return None  # A new IPD revision takes precedence over the curated snapshot.
    sequence = record["sequence"]
    if len(sequence) <= len(original) or sequence.count(original) != 1:
        raise ValueError(f"Invalid deposit overlap for {record['registry_id']} and {record['protein_id']}")
    return dict(
        representative,
        sequence=sequence,
        seq_len=str(len(sequence)),
        species=record["species"],
        source="genbank",
        source_id=record["protein_id"],
        registry_id=record["registry_id"],
        nucleotide_id=record["nucleotide_id"],
        source_is_fragment="False",
    )


def build_full_seqs(
    raw_csv: Path,
    out_csv: Path,
    report_path: Optional[Path] = None,
    min_seq_len: int = MIN_MHC_SEQUENCE_LEN,
) -> Dict[str, int]:
    """Select the best two-field representative for each allele group.

    Selection cascade:
    1. Filter out null alleles (suffix N)
    2. Deduplicate by sequence content
    3. If all map to one protein → unique, with reviewed deposit translations for exact IPD fragments
    4. If the longest contains all shorter seqs → nested_longest
    4b. If nested after stripping signal peptides → nested_longest_mature
    5. Try assembling overlapping fragments → assembled_overlap
    6. If all produce the same binding groove → groove_equivalent
    7. Otherwise → conflict (recorded but still uses longest as fallback)

    Writes a merge report to report_path if provided.
    Returns stats dict.
    """
    raw_records: List[dict] = []
    with open(raw_csv, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            raw_records.append(row)

    # Group by two-field allele
    groups: Dict[str, List[dict]] = {}
    for row in raw_records:
        seq = row.get("sequence", "")
        # Only correct this exact, source-identified mistranslation. The raw
        # catalog remains an audit record and a future IPD revision wins.
        if (
            row.get("source") == "ipd_mhc"
            and row.get("source_id") == "NHP01927"
            and row.get("allele_normalized") == "Mamu-A3*13:08:01:01"
            and hashlib.sha256(seq.encode("ascii")).hexdigest() == NHP01927_PROTEIN_SHA256
        ):
            seq = NHP01927_CDNA_TRANSLATION
            row = dict(row, sequence=seq, seq_len=str(len(seq)), source="ipd_mhc_cdna", source_is_fragment="False")
        if len(seq) < min_seq_len:
            continue
        if looks_like_nucleotide(seq):
            continue
        key = row.get("two_field_allele", "")
        if not key:
            continue
        groups.setdefault(key, []).append(row)

    full_rows: List[dict] = []
    stats = Counter(
        total_groups=0,
        with_representative=0,
        no_representative=0,
        excluded_all_null=0,
        excluded_all_short=0,
        policy_unique=0,
        policy_nested_longest=0,
        policy_nested_longest_mature=0,
        policy_assembled_overlap=0,
        policy_groove_equivalent=0,
        policy_conflict_same_length=0,
        policy_conflict_non_nested=0,
        policy_longest_no_groove=0,
        domain_parse_errors=0,
    )

    # Report data
    mature_aligned_entries: List[Tuple[str, dict]] = []
    conflict_entries: List[Tuple[str, dict]] = []

    translations = load_ipd_mhc_translations()
    for group_key, all_members in sorted(groups.items()):
        stats["total_groups"] += 1

        # Filter out null alleles — they should not be representatives
        members = [m for m in all_members if m.get("is_null") != "True"]
        if not members:
            stats["excluded_all_null"] += 1
            continue

        rep, assembled_seq, policy, details = _classify_group(group_key, members)
        if rep is not None and policy == "unique":
            translated = deposited_translation(rep, translations)
            if translated is not None:
                rep, policy = translated, "deposited_translation"

        # Collect report data
        if details:
            if details.get("type") == "mature_aligned":
                mature_aligned_entries.append((group_key, details))
            elif details.get("type") == "conflict":
                conflict_entries.append((group_key, details))

        if rep is not None:
            # Use the assembled sequence if available, otherwise the rep's own
            seq = assembled_seq if assembled_seq else rep["sequence"]
            groove = parse_domain_record(
                seq,
                mhc_class=rep.get("mhc_class", ""),
                gene=rep.get("gene", ""),
                allele=rep.get("allele_normalized", ""),
                chain=rep.get("chain", ""),
                species=rep.get("species", ""),
                stats=stats,
            )
            stats["with_representative"] += 1
            stats[f"policy_{policy}"] += 1
            full_rows.append(emit_full_row(group_key, rep, policy, seq, groove))
        else:
            # Conflict — use longest as fallback anyway
            sorted_members = sorted(members, key=lambda r: -len(r["sequence"]))
            fallback = sorted_members[0]
            seq = fallback["sequence"]
            groove = parse_domain_record(
                seq,
                mhc_class=fallback.get("mhc_class", ""),
                gene=fallback.get("gene", ""),
                allele=fallback.get("allele_normalized", ""),
                chain=fallback.get("chain", ""),
                species=fallback.get("species", ""),
                stats=stats,
            )
            if groove and groove.ok:
                stats["with_representative"] += 1
                stats[f"policy_{policy}"] += 1
                full_rows.append(emit_full_row(group_key, fallback, policy, seq, groove))
            else:
                # True failure: no valid groove even on longest
                stats["with_representative"] += 1
                stats["policy_longest_no_groove"] += 1
                full_rows.append(emit_full_row(group_key, fallback, "longest_no_groove", seq, groove))

    # Count groups excluded because all entries were too short
    all_keys_in_raw = set()
    for row in raw_records:
        key = row.get("two_field_allele", "")
        if key:
            all_keys_in_raw.add(key)
    short_excluded = all_keys_in_raw - set(groups.keys())
    stats["excluded_all_short"] = len(short_excluded)

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FULL_FIELDS)
        writer.writeheader()
        writer.writerows(full_rows)

    # Write merge report
    if report_path is None:
        report_path = out_csv.parent / MERGE_REPORT
    _write_merge_report(report_path, stats, mature_aligned_entries, conflict_entries)

    return dict(stats)
