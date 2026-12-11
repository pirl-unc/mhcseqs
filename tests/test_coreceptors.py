"""Tests for curated MHC-docking coreceptor and innate-receptor reference table (issue #259)."""

from __future__ import annotations

import pytest

import mhcseqs
from mhcseqs.coreceptors import (
    CoreceptorComplex,
    CoreceptorRecord,
    available_coreceptor_categories,
    get_coreceptor_sequences,
    list_coreceptors,
    load_coreceptor_table,
    lookup_coreceptor,
    resolve_coreceptor,
)
from mhcseqs.validate import VALID_AA


def test_coreceptor_table_integrity():
    records = load_coreceptor_table()
    assert len(records) >= 70

    seen_pairs: set[tuple[str, str]] = set()
    for rec in records:
        assert isinstance(rec, CoreceptorRecord)
        pair = (rec.species_key, rec.receptor)
        assert pair not in seen_pairs, f"Duplicate coreceptor entry: {pair}"
        seen_pairs.add(pair)

        assert rec.full_sequence.startswith("M")
        assert set(rec.full_sequence).issubset(VALID_AA)
        assert 0 <= rec.ectodomain_start < rec.ectodomain_end <= len(rec.full_sequence)
        assert rec.ectodomain_sequence == rec.full_sequence[rec.ectodomain_start : rec.ectodomain_end]
        assert rec.sequence == rec.ectodomain_sequence
        assert rec.ectodomain_sequence.count("C") >= 2

        if rec.topology == "type_I":
            assert rec.ectodomain_start > 0
            assert rec.ectodomain_end < len(rec.full_sequence)
        elif rec.topology == "type_II":
            assert rec.ectodomain_start > 0
            assert rec.ectodomain_end == len(rec.full_sequence)
        else:
            pytest.fail(f"Unexpected topology {rec.topology!r} for {pair}")


def test_coreceptor_covers_requested_receptors_and_species():
    records = load_coreceptor_table()
    receptors = {r.receptor for r in records}
    aliases = {r.receptor_alias for r in records}
    species = {r.species for r in records}

    expected_receptors = {"CD8A", "CD8B", "CD4", "LAG3", "KLRD1", "KLRC1", "KLRC2", "KIR3DL1", "KIR3DS1", "LILRB1"}
    assert expected_receptors.issubset(receptors)
    assert {"CD94", "NKG2A", "NKG2C"}.issubset(aliases)

    expected_species = {
        "Homo sapiens",
        "Mus musculus",
        "Rattus norvegicus",
        "Macaca mulatta",
        "Pan troglodytes",
        "Sus scrofa",
        "Bos taurus",
        "Canis lupus familiaris",
        "Gallus gallus",
        "Xenopus laevis",
        "Danio rerio",
        "Gadus morhua",
        "Ginglymostoma cirratum",
        "Scyliorhinus canicula",
    }
    assert expected_species.issubset(species)


@pytest.mark.parametrize(
    ("query", "expected_species", "expected_chains", "expected_accs"),
    [
        ("human_CD8ab", "Homo sapiens", ("CD8A", "CD8B"), ("P01732", "P10966")),
        ("human_CD8", "Homo sapiens", ("CD8A", "CD8B"), ("P01732", "P10966")),
        ("human_CD8aa", "Homo sapiens", ("CD8A", "CD8A"), ("P01732", "P01732")),
        ("mouse_CD4", "Mus musculus", ("CD4",), ("P06332",)),
        ("rat_CD4", "Rattus norvegicus", ("CD4",), ("P05540",)),
        ("human_LAG3", "Homo sapiens", ("LAG3",), ("P18627",)),
        ("mouse_LAG3", "Mus musculus", ("LAG3",), ("Q61790",)),
        ("human_NKG2A_CD94", "Homo sapiens", ("NKG2A", "CD94"), ("P26715", "Q13241")),
        ("human_CD94_NKG2A", "Homo sapiens", ("NKG2A", "CD94"), ("P26715", "Q13241")),
        ("human_KLRC1_KLRD1", "Homo sapiens", ("NKG2A", "CD94"), ("P26715", "Q13241")),
        ("mouse_NKG2A_CD94", "Mus musculus", ("NKG2A", "CD94"), ("Q9Z202", "O54707")),
        ("human_NKG2C_CD94", "Homo sapiens", ("NKG2C", "CD94"), ("P26717", "Q13241")),
        ("human_KIR3DL1", "Homo sapiens", ("KIR3DL1",), ("P43629",)),
        ("human_KIR3DS1", "Homo sapiens", ("KIR3DS1",), ("Q14943",)),
        ("human_LILRB1", "Homo sapiens", ("LILRB1",), ("Q8NHL6",)),
        ("macaque_LILRB1", "Macaca mulatta", ("LILRB1",), ("F7H3G7",)),
        ("shark_CD8", "Ginglymostoma cirratum", ("CD8A", "CD8B"), ("V9NEI4", "V9NJM5")),
        ("catshark_CD8", "Scyliorhinus canicula", ("CD8A", "CD8B"), ("A0A8A5LLJ8", "A0A8K1YI10")),
        ("zebrafish_CD8", "Danio rerio", ("CD8A", "CD8B"), ("Q24JW8", "A0AC58ICK3")),
        ("cod_CD8B", "Gadus morhua", ("CD8B",), ("A0A8C4Z8M7",)),
        ("chicken_CD4", "Gallus gallus", ("CD4",), ("A0A8V0ZMH6",)),
        ("xenopus_CD8", "Xenopus laevis", ("CD8A", "CD8B"), ("A0A8J0QFR2", "A0A8J1LVH3")),
        ("xenopus_CD4", "Xenopus laevis", ("CD4",), ("A0A8J1L998",)),
        # MHC prefix resolution via mhcgnomes
        ("HLA_CD8ab", "Homo sapiens", ("CD8A", "CD8B"), ("P01732", "P10966")),
        ("H2_CD4", "Mus musculus", ("CD4",), ("P06332",)),
        ("BoLA_CD8ab", "Bos taurus", ("CD8A", "CD8B"), ("P31783", "A7YW30")),
        ("SLA_CD8ab", "Sus scrofa", ("CD8A", "CD8B"), ("A0A287A9Y5", "Q764N0")),
        ("DLA_CD8ab", "Canis lupus familiaris", ("CD8A", "CD8B"), ("P33706", "A0A8I3NRH8")),
        ("Gaga_CD8ab", "Gallus gallus", ("CD8A", "CD8B"), ("B1PMA2", "Q90769")),
    ],
)
def test_resolve_coreceptor_categories(
    query: str,
    expected_species: str,
    expected_chains: tuple[str, ...],
    expected_accs: tuple[str, ...],
):
    c = resolve_coreceptor(query)
    assert isinstance(c, CoreceptorComplex)
    assert c.species == expected_species
    assert c.chain_names == expected_chains
    assert tuple(ch.uniprot_accession for ch in c.chains) == expected_accs
    assert len(c.sequences) == len(expected_chains)
    assert all(len(s) >= 130 for s in c.sequences)
    assert get_coreceptor_sequences(query) == c.sequences


def test_coreceptor_dimer_properties_and_explicit_species():
    cd8ab = resolve_coreceptor("CD8ab", species="Homo sapiens")
    assert cd8ab.is_heterodimer and not cd8ab.is_homodimer
    assert cd8ab.chain1 and cd8ab.chain2 and cd8ab.chain1 != cd8ab.chain2
    assert cd8ab.to_dict()["is_heterodimer"] is True

    cd8aa = resolve_coreceptor("CD8aa", species="Homo sapiens")
    assert cd8aa.is_homodimer and not cd8aa.is_heterodimer
    assert cd8aa.chain1 == cd8aa.chain2

    cd4 = resolve_coreceptor("CD4", species="mouse")
    assert not cd4.is_heterodimer and not cd4.is_homodimer
    assert cd4.chain1 and cd4.chain2 == ""

    rec = lookup_coreceptor("CD94", "human")
    assert rec is not None and rec.uniprot_accession == "Q13241" and rec.topology == "type_II"
    assert lookup_coreceptor("human_NKG2A") is not None


def test_coreceptor_filters_and_missing_orthologs():
    human_list = list_coreceptors(species="human")
    assert len(human_list) == 10
    cd8a_list = list_coreceptors(receptor="CD8A")
    assert len(cd8a_list) >= 14
    cats = available_coreceptor_categories()
    assert "human" in cats and "nurse_shark" in cats

    # Atlantic cod biologically lost CD4/MHC-II; mice lack KIR3DL1
    with pytest.raises(KeyError):
        resolve_coreceptor("cod_CD4")
    with pytest.raises(KeyError):
        resolve_coreceptor("mouse_KIR3DL1")
    with pytest.raises(KeyError):
        resolve_coreceptor("CD8ab")  # missing species

    assert mhcseqs.resolve_coreceptor is resolve_coreceptor
    assert mhcseqs.lookup_coreceptor is lookup_coreceptor
