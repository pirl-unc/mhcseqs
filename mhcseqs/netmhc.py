"""Reference-based extraction for NetMHCpan 4.2c and NetMHCIIpan 4.3e.

The structural IMGT frame is independent of the local reference alignment
used here. Positions come from the same published baseline definitions.
"""

from __future__ import annotations

from functools import lru_cache

from .catalog import AlleleCatalog, load_catalog
from .pseudosequences import get_pseudoseq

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
    if catalog is None:
        catalog = load_catalog()
    primary, beta, cls, _ = catalog.resolve_groove_entries(allele)
    if cls == "I":
        raw = netmhc_chain(primary.mature_sequence, "heavy")
    elif cls == "II" and beta is not None:
        raw = netmhc_chain(primary.mature_sequence, "alpha") + netmhc_chain(beta.mature_sequence, "beta")
    else:
        raise ValueError(f"{allele!r} requires a Class I heavy chain or a complete Class II alpha/beta pair")
    return raw.replace("-", "X")
