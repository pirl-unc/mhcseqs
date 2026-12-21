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
    assert len(records) >= 440
    assert len({r.species for r in records}) >= 150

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


@pytest.mark.parametrize(
    ("gene", "accession", "residue16", "residue45"),
    [
        ("KIR2DL2", "P43627", "R", "F"),
        ("KIR2DL3", "P43628", "P", "F"),
        ("KIR2DS2", "P43631", "P", "Y"),
    ],
)
def test_human_kir2d_ectodomains(gene, accession, residue16, residue45):
    """The three HLA-C receptors have distinct mature sequences (UniProt 22–245)."""
    receptor = resolve_coreceptor(f"human_{gene}")
    assert receptor.match_source == "exact"
    assert receptor.chain_names == (gene,)
    (chain,) = receptor.chains
    assert chain.uniprot_accession == accession
    assert chain.is_reviewed and chain.topology == "type_I"
    assert (chain.ectodomain_start, chain.ectodomain_end) == (21, 245)
    assert receptor.chain1 == chain.full_sequence[21:245]
    assert (receptor.chain1[15], receptor.chain1[44]) == (residue16, residue45)
    assert get_coreceptor_sequences(gene, species="Homo sapiens") == (receptor.chain1,)
    with pytest.raises(KeyError):
        resolve_coreceptor(gene, species="mouse", fallback="clade")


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
    assert all(rec.species == "Homo sapiens" for rec in human_list)
    cd8a_list = list_coreceptors(receptor="CD8A")
    assert len(cd8a_list) >= 14
    cats = available_coreceptor_categories()
    assert "human" in cats and "nurse_shark" in cats
    assert {"KIR2DL2", "KIR2DL3", "KIR2DS2", "KIR3DL1", "KIR3DS1"}.issubset(cats["human"])
    assert {rec.receptor_alias for rec in human_list} == set(cats["human"])

    # Atlantic cod biologically lost CD4/MHC-II; mice lack KIR3DL1
    with pytest.raises(KeyError):
        resolve_coreceptor("cod_CD4")
    with pytest.raises(KeyError):
        resolve_coreceptor("mouse_KIR3DL1")
    with pytest.raises(KeyError):
        resolve_coreceptor("CD8ab")  # missing species

    assert mhcseqs.resolve_coreceptor is resolve_coreceptor
    assert mhcseqs.lookup_coreceptor is lookup_coreceptor


def test_coreceptor_expanded_species_coverage():
    """v2.51.0: expanded UniProt curation covers major non-model MHC catalog species across vertebrate clades."""
    records = load_coreceptor_table()
    species_present = {r.species for r in records}
    for sp in (
        "Macaca fascicularis",
        "Gorilla gorilla",
        "Equus caballus",
        "Ovis aries",
        "Felis catus",
        "Oryctolagus cuniculus",
        "Monodelphis domestica",
        "Sarcophilus harrisii",
        "Salmo salar",
        "Pogona vitticeps",
        "Chelonia mydas",
        "Ornithorhynchus anatinus",
    ):
        assert sp in species_present, f"Expected expanded coreceptor coverage for {sp}"

    # No ambiguous X residues in curated ectodomains
    assert all("X" not in r.ectodomain_sequence for r in records)

    # Verify exact lookup on newly added corpus species
    cyno_cd4 = resolve_coreceptor("CD4", species="Macaca fascicularis")
    assert cyno_cd4.match_source == "exact"
    assert cyno_cd4.species == "Macaca fascicularis"
    assert cyno_cd4.chain_match_sources == ("exact",)


def test_coreceptor_opt_in_genus_and_clade_fallback():
    """v2.51.0: opt-in genus and vertebrate-clade fallback with explicit match_source provenance."""
    # Strict default (fallback=False) rejects uncurated species
    with pytest.raises(KeyError):
        resolve_coreceptor("CD8ab", species="Macaca sylvanus")
    with pytest.raises(KeyError):
        resolve_coreceptor("CD8ab", species="Acrocephalus schoenobaenus")
    assert lookup_coreceptor("CD8A", "Macaca sylvanus") is None

    # Genus fallback resolves within the same biological genus
    mac_genus = resolve_coreceptor("CD8ab", species="Macaca sylvanus", fallback="genus")
    assert mac_genus.match_source == "genus_fallback"
    assert mac_genus.chain_match_sources == ("genus_fallback", "genus_fallback")
    assert mac_genus.species.startswith("Macaca ")
    assert mac_genus.queried_species == "Macaca sylvanus"
    assert lookup_coreceptor("CD8A", "Macaca sylvanus", fallback="genus") is not None

    # Genus-only fallback does not jump clades when genus is uncurated
    with pytest.raises(KeyError):
        resolve_coreceptor("CD8ab", species="Acrocephalus schoenobaenus", fallback="genus")

    # Clade fallback resolves wild bird to canonical avian representative (Gallus gallus)
    bird = resolve_coreceptor("Acrocephalus schoenobaenus CD8ab", fallback="clade")
    assert bird.match_source == "clade_fallback"
    assert bird.species == "Gallus gallus"
    assert bird.chain_names == ("CD8A", "CD8B")
    assert bird.to_dict()["match_source"] == "clade_fallback"

    # Mixed provenance: monotreme Ornithorhynchus anatinus has exact CD8A + clade-fallback CD8B
    platypus = resolve_coreceptor("CD8ab", species="Ornithorhynchus anatinus", fallback=True)
    assert platypus.chain_match_sources == ("exact", "clade_fallback")
    assert platypus.match_source == "clade_fallback"
    assert platypus.chains[0].species == "Ornithorhynchus anatinus"
    assert platypus.chains[1].species == "Monodelphis domestica"


def test_coreceptor_fallback_enforces_orthology_guardrails():
    """Taxonomic fallback must not invent biologically absent orthologs."""
    # Gadiformes (Atlantic cod, haddock) lost CD4/MHC-II biologically
    with pytest.raises(KeyError):
        resolve_coreceptor("cod_CD4", fallback=True)
    with pytest.raises(KeyError):
        resolve_coreceptor("CD4", species="Melanogrammus aeglefinus", fallback="clade")

    # KIR3DL1 / KIR3DS1 / LILRB1 are primate-restricted
    with pytest.raises(KeyError):
        resolve_coreceptor("mouse_KIR3DL1", fallback=True)
    with pytest.raises(KeyError):
        resolve_coreceptor("chicken_LILRB1", fallback=True)

    # CD94 / NKG2A / NKG2C are eutherian-mammal-restricted (excluded in non-mammals,
    # monotremes, and marsupials; Belov et al. 2007, Wong et al. 2009)
    with pytest.raises(KeyError):
        resolve_coreceptor("chicken_NKG2A_CD94", fallback=True)
    with pytest.raises(KeyError):
        resolve_coreceptor("zebrafish_CD94", fallback=True)
    with pytest.raises(KeyError):
        resolve_coreceptor("KLRD1", species="Ornithorhynchus anatinus", fallback=True)
    with pytest.raises(KeyError):
        resolve_coreceptor("NKG2A_CD94", species="Monodelphis domestica", fallback=True)
    with pytest.raises(KeyError):
        resolve_coreceptor("KLRD1", species="Sarcophilus harrisii", fallback="clade")

    # Invalid fallback mode raises ValueError
    with pytest.raises(ValueError, match="Unsupported coreceptor fallback"):
        resolve_coreceptor("human_CD8ab", fallback="bogus")


def test_coreceptor_immunological_topology_and_motif_invariants():
    """Verify receptor-specific structural landmarks across all curated NK and KIR entries."""
    import re

    records = load_coreceptor_table()
    for rec in records:
        full = rec.full_sequence
        s = rec.ectodomain_start
        e = rec.ectodomain_end
        if rec.receptor == "KLRD1":
            # Canonical CD94 has a short cytoplasmic+TM N-terminus (25-45 aa), unlike NKG2A/C (~85-100 aa)
            assert s <= 50, f"KLRD1 {rec.species} ({rec.uniprot_accession}) has unusually long N-term ({s} aa)"
        elif rec.receptor == "KLRC1":
            # Inhibitory NKG2A carries a cytoplasmic ITIM motif (I/V/L/S-x-Y-x-x-L/V/I)
            cyto = full[: max(0, s - 22)]
            assert re.search(r"[IVLS].Y..[LVI]", cyto), f"KLRC1 {rec.species} ({rec.uniprot_accession}) lacks cytoplasmic ITIM"
        elif rec.receptor == "KLRC2":
            # Activating NKG2C lacks an inhibitory ITIM and carries a basic K/R in its TM helix for DAP12
            cyto = full[: max(0, s - 22)]
            tm = full[max(0, s - 25) : s]
            assert not re.search(r"[IVL].Y..[LV]", cyto), f"KLRC2 {rec.species} ({rec.uniprot_accession}) carries NKG2A-like ITIM"
            assert ("K" in tm) or ("R" in tm), f"KLRC2 {rec.species} ({rec.uniprot_accession}) lacks TM basic residue for DAP12"
        elif rec.receptor in {"KIR2DL2", "KIR2DL3", "KIR3DL1"}:
            assert len(full) - e >= 70, f"{rec.receptor} {rec.species} ({rec.uniprot_accession}) tail too short"
        elif rec.receptor in {"KIR2DS2", "KIR3DS1"}:
            assert len(full) - e <= 75, f"{rec.receptor} {rec.species} ({rec.uniprot_accession}) tail too long"


def test_coreceptor_lir1_hyphenated_alias():
    comp = resolve_coreceptor("human_LIR-1")
    assert comp.chain_names == ("LILRB1",)
    assert comp.species == "Homo sapiens"
    assert resolve_coreceptor("LIR-1", species="human").chains[0].uniprot_accession == comp.chains[0].uniprot_accession
    assert lookup_coreceptor("LIR-1", "human") is not None
    assert len(list_coreceptors(receptor="LIR-1", species="human")) == 1


def test_coreceptor_hyphenated_species_and_mixed_fallback_metadata():
    """Issue #283: hyphenated multi-word species preserve hyphens; mixed-fallback heterodimer prefers exact chain species."""
    comp = resolve_coreceptor("pig-tailed macaque CD4", fallback="clade")
    assert comp.chains[0].receptor == "CD4"
    assert comp.species.startswith("Macaca")
    assert comp.species_category == "nhp"

    # Mixed-fallback heterodimer where one chain is exact and one falls back
    mixed = resolve_coreceptor("Macaca nemestrina CD8ab", fallback="genus")
    if "exact" in mixed.chain_match_sources and mixed.match_source != "exact":
        exact_chain = next(c for c, src in zip(mixed.chains, mixed.chain_match_sources) if src == "exact")
        assert mixed.species_key == exact_chain.species_key
        assert mixed.species == exact_chain.species
