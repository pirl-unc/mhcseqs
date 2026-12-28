"""Measure structural baseline contacts in four experimental complexes.

Fixtures are ATOM lines from https://files.rcsb.org/download/{id}.pdb.
Keep non-hydrogen atoms with blank or A alternate location, chain C (peptide),
and either A through residue 182 (2GTW), or A through 82 and B through 93
(Class II). Author numbering and Cartesian coordinates are unchanged.
"""

import gzip
from pathlib import Path

import numpy as np
import pytest
from biotite.sequence import ProteinSequence
from biotite.structure import residue_iter
from biotite.structure.io.pdb import PDBFile

from mhcseqs import AlleleCatalog, align_groove_to_imgt, get_pseudoseq
from mhcseqs.pipeline import emit_full_row, load_mouse_h2_references, parse_domain_record


def complex_atoms(pdb):
    with gzip.open(Path(__file__).parent / "fixtures" / "peptide_contacts" / f"{pdb}.pdb.gz", "rt") as handle:
        return PDBFile.read(handle).get_structure(model=1)


def test_dq2_arg_corresponds_to_dq8_second_arg():
    """Fit the conserved backbone independently of the disputed loop (#295)."""
    dq2, dq8 = (complex_atoms(pdb) for pdb in ("1S9V", "1JK8"))

    def core(atoms):
        return atoms.coord[
            (atoms.chain_id == "A") & np.isin(atoms.atom_name, ["N", "CA", "C"]) & np.isin(atoms.res_id, [*range(11, 44), *range(60, 79)])
        ]

    def arginine(atoms, number):
        return atoms.coord[(atoms.chain_id == "A") & (atoms.res_id == number) & (atoms.res_name == "ARG") & (atoms.atom_name == "CA")]

    mobile, target = core(dq2), core(dq8)
    x, y = mobile.mean(axis=0), target.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile - x).T @ (target - y))
    u[:, -1] *= np.sign(np.linalg.det(u @ vt))
    aligned = (arginine(dq2, 52) - x) @ u @ vt + y
    assert np.linalg.norm(aligned - arginine(dq8, 52)) == pytest.approx(4.71, abs=0.02)
    assert np.linalg.norm(aligned - arginine(dq8, 53)) == pytest.approx(1.14, abs=0.02)


@pytest.mark.parametrize(
    "pdb,controls",
    [
        ("2GTW", {8: ("K", 2.95), 18: ("Y", 2.72), 24: ("Y", 7.74), 27: ("A", 3.87)}),
        ("1S9V", {7: ("R", 3.09), 24: ("I", 3.73)}),
        ("1JK8", {6: ("R", 2.63), 7: ("R", 3.03)}),
        ("4P2R", {19: ("L", 3.46), 20: ("V", 5.16), 24: ("F", 4.36), 25: ("Q", 4.99), 27: ("E", 3.04), 29: ("V", 3.56)}),
    ],
)
def test_structural_pseudoseq_peptide_distances(pdb, controls):
    """Trace extracted columns through the alignment to observed heavy atoms."""
    atoms = complex_atoms(pdb)
    peptide = atoms.coord[atoms.chain_id == "C"]
    alpha = list(residue_iter(atoms[atoms.chain_id == "A"]))
    if pdb == "2GTW":
        domains = [alpha[:90], alpha[90:]]
        spec = get_pseudoseq("netmhcpan")
        cls = "I"
    else:
        domains = [alpha, list(residue_iter(atoms[atoms.chain_id == "B"]))]
        spec = get_pseudoseq("netmhciipan")
        cls = "II"
    sequences = ["".join(ProteinSequence.convert_letter_3to1(r.res_name[0]) for r in domain) for domain in domains]
    alignment = align_groove_to_imgt(sequences[0], sequences[1], mhc_class=cls)
    sequence = spec.extract(alignment)
    if pdb == "1S9V":
        assert sequence[5:7] == "-R"  # Author Arg52 maps to DRA 53.
    contacts = set()
    measured = set()
    for pos, aa in zip(spec.positions, sequence, strict=True):
        if aa == "-":
            continue
        domain = int(pos.domain in ("G-ALPHA2", "G-BETA"))
        reference = pos.class_i_mature_pos if cls == "I" else pos.class_ii_alpha_mature_pos or pos.class_ii_beta_mature_pos
        aligned = (alignment.alpha1, alignment.alpha2)[domain]
        assert reference is not None and aligned is not None
        idx = aligned.mature_to_query_index[reference]
        residue = domains[domain][idx]
        assert sequences[domain][idx] == aa
        distance = np.linalg.norm(residue.coord[:, None, :] - peptide, axis=-1).min()
        column = pos.index + 1
        if distance < 4.0:
            contacts.add(column)
        if column in controls:
            measured.add(column)
            expected_aa, expected_distance = controls[column]
            assert aa == expected_aa
            assert distance == pytest.approx(expected_distance, abs=0.02)
    # The panel pools structures. Individual complexes need not contact all 34 sites.
    assert len(contacts) >= 18
    assert measured == controls.keys()


def test_iek_catalog_uses_k_haplotype_beta_chain():
    rows = []
    for raw in load_mouse_h2_references():
        allele = raw["two_field_allele"]
        if allele in {"H2-Ea*k", "H2-Eb1*k"}:
            groove = parse_domain_record(raw["sequence"], mhc_class="II", gene=raw["gene"], allele=allele, chain=raw["chain"], species=raw["species"])
            rows.append(emit_full_row(allele, raw, "curated", raw["sequence"], groove))
    catalog = AlleleCatalog.from_rows(rows)
    beta = catalog.get("H2-Eb1*k")
    assert beta.source_id == "Q31163"
    assert len(beta.sequence) == 263
    atoms = complex_atoms("4P2R")
    observed = "".join(ProteinSequence.convert_letter_3to1(r.res_name[0]) for r in residue_iter(atoms[atoms.chain_id == "B"]))
    assert beta.mature_sequence[3:94] == observed
    for name in ("H-2-IEk", "H2-Ea*k/H2-Eb1*k"):
        assert catalog.pseudoseq(name, "netmhciipan") == "QEFFIASGAAVDAVMECSLVYFDFQKETVHIFFL"
