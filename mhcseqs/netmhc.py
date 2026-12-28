"""Reference-based extraction for NetMHCpan 4.2c and NetMHCIIpan 4.3e.

The structural IMGT frame is independent of the local reference alignment
used here. Positions come from the same published baseline definitions.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING

import mhcgnomes

from .catalog import AlleleCatalog, CatalogEntry, load_catalog
from .pseudosequences import get_pseudoseq

if TYPE_CHECKING:
    import pandas as pd

# Public IPD-IMGT/HLA proteins from the 2.63.1 catalog. The heavy-chain
# reference includes its 24-residue leader. DRA ends at mature residue 181.
# HLA-B*07:02:01:100 HLA33179
HEAVY_REFERENCE = (
    "MLVMAPRTVLLLLSAALALTETWAGSHSMRYFYTSVSRPGRGEPRFISVGYVDDTQFVRFDSDAASPREEPRAPWIEQEGPEYWDRNTQIYKAQA"
    "QTDRESLRNLRGYYNQSEAGSHTLQSMYGCDVGPDGRLLRGHDQYAYDGKDYIALNEDLRSWTAADTAAQITQRKWEAAREAEQRRAYLEGECVE"
    "WLRRYLENGKDKLERADPPKTHVTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDQTQDTELVETRPAGDRTFQKWAAVVVPSGEEQRYTCHV"
    "QHEGLPKPLTLRWEPSSQSTVPIVGIVAGLAVLAVVVIGAVVAAVMCRRKSSGGKGGSYSQAACSDSAQGSDVSLTA"
)
# HLA-DRA*01:01:01:01 HLA00662
ALPHA_REFERENCE = (
    "IKEEHVIIQAEFYLNPDQSGEFMFDFDGDEIFHVDMAKKETVWRLEEFGRFASFEAQGALANIAVDKANLEIMTKRSNYTPITNVPPEVTVLTNS"
    "PVELREPNVLICFIDKFTPPVVNVTWLRNGKPVTTGVSETVFLPREDHLFRKFHYLPFLPSTEDVYDCRVEHWGLDEPLLKHWEFD"
)
# HLA-DRB1*01:01:01:01 HLA00664
BETA_REFERENCE = (
    "GDTRPRFLWQLKFECHFFNGTERVRLLERCIYNQEESVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLEQRRAAVDTYCRHNYGVGESFTVQRRV"
    "EPKVTVYPSKTQPLQHHNLLVCSVSGFYPGSIEVRWFRNGQEEKAGVVSTGLIQNGDWTFQTLVMLETVPRSGEVYTCQVEHPSVTSPLTVEWRA"
    "RSESAQSKMLSGVGGFVLGLLFLGAGLFIYFRNQKGHSGLQPTGFLS"
)


@lru_cache(maxsize=3)
def reference_alignment_inputs(chain: str):
    """Return reversed reference, ordered one-based columns, matrix and gap costs."""
    from biotite.sequence import ProteinSequence
    from biotite.sequence.align import SubstitutionMatrix

    if chain == "heavy":
        reference = HEAVY_REFERENCE
        positions = [p.class_i_mature_pos + 24 for p in get_pseudoseq("netmhcpan").positions if p.class_i_mature_pos is not None]
        matrix, gap = "BLOSUM50", (-11, -1)
    elif chain in ("alpha", "beta"):
        reference = ALPHA_REFERENCE if chain == "alpha" else BETA_REFERENCE
        sites = get_pseudoseq("netmhciipan").positions
        coordinates = (p.class_ii_alpha_mature_pos if chain == "alpha" else p.class_ii_beta_mature_pos for p in sites)
        positions = [i for i in coordinates if i is not None]
        matrix, gap = "BLOSUM30", (-14, -1)
    else:
        raise ValueError("chain must be 'heavy' (Class I), 'alpha' or 'beta' (Class II)")
    alphabet = ProteinSequence("X").alphabet
    return ProteinSequence(reference[::-1]), tuple(positions), SubstitutionMatrix(alphabet, alphabet, matrix), gap


@lru_cache(maxsize=4096)
def netmhc_chain(sequence: str, chain: str) -> str:
    """Project an ungapped source protein onto the predictor reference.

    Parameters
    ----------
    sequence : str
        Mature protein in one-letter codes. Keep all available flanking
        sequence. A fragment can leave terminal positions unassigned.
    chain : str
        "heavy" for Class I, "alpha" or "beta" for Class II.

    Returns
    -------
    str
        The 34, 15 or 19 selected residues, respectively. Internal deletions
        are "-", unaligned ends and unknown source residues are "X".
    """
    from biotite.sequence import ProteinSequence, align

    # Biotite 1.6 re-exports this Cython function without type stubs.
    if not hasattr(align, "align_optimal"):
        raise ImportError("Biotite's pairwise alignment extension is unavailable")

    reference, positions, matrix, gap = reference_alignment_inputs(chain)
    if not sequence or set(sequence) - set("ACDEFGHIKLMNPQRSTVWYX"):
        raise ValueError("Expected an ungapped uppercase protein sequence (20 amino acids or X)")
    # Reverse both inputs so Biotite traces equal-scoring paths starting
    # at the N terminus. This matters for DQA1 52/53 and SLA-3 150/151.
    source = ProteinSequence(sequence[::-1])
    alignments = align.align_optimal(reference, source, matrix, gap_penalty=gap, local=True, max_number=1)
    if not alignments or not len(alignments[0].trace):
        raise ValueError(f"No local alignment to the {chain} reference")
    mapped = {len(reference) - i: sequence[-1 - j] if j >= 0 else "-" for i, j in alignments[0].trace if i >= 0}
    return "".join(mapped.get(i, "X") for i in positions)


def netmhc_pseudoseq(allele: str, *, catalog: AlleleCatalog | None = None) -> str:
    """Extract a NetMHCpan or NetMHCIIpan 34-mer from catalog proteins.

    Parameters
    ----------
    allele : str
        Class I allele or Class II pair. Standard catalog pairing rules
        apply. Ambiguous single Class II chains require an explicit pair.
    catalog : AlleleCatalog, optional
        Preloaded catalog. Defaults to the installed catalog.

    Returns
    -------
    str
        Predictor-style 34-mer with "X" for gaps and missing sites.
        This is a new extraction. Historical named rows can differ.
    """
    return resolve_netmhc(allele, catalog=catalog).sequence


@dataclass(frozen=True, slots=True)
class NetMHCProjection:
    """Resolved proteins and raw projection, with aligned deletions preserved.

    The catalog entries carry the mature sequences, accession IDs, groove
    status and functional annotations used for the extraction.
    """

    alpha: CatalogEntry
    beta: CatalogEntry | None
    raw: str

    @property
    def sequence(self) -> str:
        """Return the table-style 34-mer, including X for internal deletions."""
        return self.raw.replace("-", "X")

    @property
    def structural(self) -> str:
        """Return the corresponding structural baseline on the same proteins."""
        if self.beta is None:
            return get_pseudoseq("netmhcpan").extract(self.alpha.groove1, self.alpha.groove2, mhc_class="I")
        return get_pseudoseq("netmhciipan").extract(self.alpha.groove1, self.beta.groove2, mhc_class="II")


def resolve_netmhc(allele: str, *, catalog: AlleleCatalog | None = None) -> NetMHCProjection:
    """Resolve a molecule and retain the sources for predictor-style extraction.

    Parameters
    ----------
    allele : str
        Class I allele or Class II pair query, including catalog aliases.
    catalog : AlleleCatalog, optional
        Loaded catalog. Defaults to the installed catalog.

    Returns
    -------
    NetMHCProjection
        Source chains, raw alignment projection, table-style sequence and
        structural baseline. The latter is evaluated only when requested.
    """
    if catalog is None:
        catalog = load_catalog()
    primary, beta, cls, _ = catalog.resolve_groove_entries(allele)
    if cls == "I":
        raw = netmhc_chain(primary.mature_sequence, "heavy")
    elif cls == "II" and beta is not None:
        raw = netmhc_chain(primary.mature_sequence, "alpha") + netmhc_chain(beta.mature_sequence, "beta")
    else:
        raise ValueError(f"{allele!r} requires a Class I heavy chain or a complete Class II alpha/beta pair")
    return NetMHCProjection(primary, beta, raw)


def read_netmhc_table(path: str | Path) -> dict[str, str]:
    """Read a local predictor reference without collapsing identifier aliases.

    Parameters
    ----------
    path : str or Path
        Headerless file with one ID and one 34-mer per nonblank line.

    Returns
    -------
    dict of str to str
        Original IDs in file order mapped to the supplied sequences.
    """
    table = {}
    with Path(path).open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 2 or len(fields[1]) != 34 or set(fields[1]) - set("ACDEFGHIKLMNPQRSTVWYX"):
                raise ValueError(f"{path}:{number}: expected ID and one 34-mer (20 amino acids or X)")
            name, sequence = fields
            if name in table:
                raise ValueError(f"{path}:{number}: duplicate ID {name!r}")
            table[name] = sequence
    if not table:
        raise ValueError(f"{path}: empty reference table")
    return table


def column_differences(reference: str, observed: str) -> str:
    """Describe one-based changes from a named row to a computed sequence."""
    return ",".join(f"{i}{a}>{b}" for i, (a, b) in enumerate(zip(reference, observed, strict=True), 1) if a != b)


def audit_netmhc(path: str | Path, *, catalog: AlleleCatalog | None = None) -> pd.DataFrame:
    """Compare structural and predictor projections with local named rows.

    Parameters
    ----------
    path : str or Path
        A two-column NetMHCpan or NetMHCIIpan pseudosequence table.
    catalog : AlleleCatalog, optional
        Loaded catalog. Defaults to the installed catalog.

    Returns
    -------
    pandas.DataFrame
        One row per original identifier, with source accessions and mature
        sequence hashes in alpha/beta order. The match column records
        "both", "structural", "extraction", "neither" or "unresolved".
        Changes are one-based and run from the table to each projection.
    """
    import pandas as pd

    table = read_netmhc_table(path)
    if catalog is None:
        catalog = load_catalog()
    match_label = {
        (True, True): "both",
        (True, False): "structural",
        (False, True): "extraction",
        (False, False): "neither",
    }
    rows = []
    for name, reference in table.items():
        parsed = mhcgnomes.parse(name, raise_on_error=False)
        query = parsed.to_string() if parsed is not None else name
        row = dict(predictor_id=name, query=query, reference=reference, match="unresolved", error="")
        rows.append(row)
        try:
            projection = resolve_netmhc(query, catalog=catalog)
        except (KeyError, ValueError) as exc:
            row["error"] = str(exc)
            continue
        chains = [projection.alpha]
        if projection.beta is not None:
            chains.append(projection.beta)
        sequence = projection.sequence
        structural = projection.structural
        row.update(
            match=match_label[structural == reference, sequence == reference],
            mhc_class=projection.alpha.mhc_class,
            allele="/".join(c.two_field_allele for c in chains),
            representative="/".join(c.representative_allele for c in chains),
            source="/".join(c.source for c in chains),
            accession="/".join(c.source_id for c in chains),
            mature_length="/".join(str(len(c.mature_sequence)) for c in chains),
            mature_sha256="/".join(sha256(c.mature_sequence.encode("ascii")).hexdigest() for c in chains),
            structural=structural,
            raw=projection.raw,
            extraction=sequence,
            structural_changes=column_differences(reference, structural),
            extraction_changes=column_differences(reference, sequence),
        )
    columns = [
        "predictor_id",
        "query",
        "match",
        "error",
        "mhc_class",
        "allele",
        "representative",
        "source",
        "accession",
        "mature_length",
        "mature_sha256",
        "reference",
        "structural",
        "raw",
        "extraction",
        "structural_changes",
        "extraction_changes",
    ]
    return pd.DataFrame(rows, columns=columns, dtype="str").fillna("")
