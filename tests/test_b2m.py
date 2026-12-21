"""Tests for curated B2M species coverage and alias resolution (issue #259)."""

from __future__ import annotations

import pytest

import mhcseqs
from mhcseqs.b2m import (
    B2MRecord,
    get_b2m_sequence,
    load_b2m_table,
    lookup_b2m,
    normalize_b2m_species,
)
from mhcseqs.validate import VALID_AA


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("Sus sp.", "Sus scrofa"),
        ("Bos sp.", "Bos taurus"),
        ("Canis sp.", "Canis lupus familiaris"),
        ("Mus musculus (Mouse)", "Mus musculus"),
        ("Gallus gallus (Chicken)", "Gallus gallus"),
        ("Rattus norvegicus (Norway rat)", "Rattus norvegicus"),
        ("Canis lupus", "Canis lupus familiaris"),
        ("Gorilla gorilla gorilla", "Gorilla gorilla"),
        ("HLA", "Homo sapiens"),
        ("H2", "Mus musculus"),
        ("BoLA", "Bos taurus"),
        ("SLA", "Sus scrofa"),
        ("DLA", "Canis lupus familiaris"),
        ("Gaga", "Gallus gallus"),
        ("Mamu", "Macaca mulatta"),
        ("Mafa", "Macaca fascicularis"),
        ("Patr", "Pan troglodytes"),
        ("Gogo", "Gorilla gorilla"),
        ("Ptal", "Pteropus alecto"),
        ("B2M_human", "Homo sapiens"),
        ("B2M_danio_rerio", "Danio rerio"),
    ],
)
def test_normalize_b2m_species_aliases(raw: str, expected: str):
    assert normalize_b2m_species(raw) == expected


@pytest.mark.parametrize(
    ("query", "expected_key", "expected_acc"),
    [
        # Genus & UniProt parenthetical aliases
        ("Sus sp.", "pig", "Q07717"),
        ("Bos sp.", "cattle", "P01888"),
        ("Canis sp.", "dog", "E2RN10"),
        ("Mus musculus (Mouse)", "mouse", "P01887"),
        ("Gallus gallus (Chicken)", "chicken", "P21611"),
        # Newly curated corpus & evolutionary-reference species (#259)
        ("Pan troglodytes", "pan_troglodytes", "P61770"),
        ("Gorilla gorilla", "gorilla_gorilla", "P61771"),
        ("Macaca mulatta", "macaca_mulatta", "Q6V7J5"),
        ("Macaca fascicularis", "macaca_fascicularis", "Q8SPW0"),
        ("Ailuropoda melanoleuca", "ailuropoda_melanoleuca", "A0A7N5K2L4"),
        ("Pteropus alecto", "pteropus_alecto", "8HT9_B"),
        ("Gadus morhua", "gadus_morhua", "Q9YGI3"),
        ("Danio rerio", "danio_rerio", "E7F1G6"),
        ("Ginglymostoma cirratum", "ginglymostoma_cirratum", "F4ZE04"),
        ("Scyliorhinus torazame", "scyliorhinus_torazame", "A0A401QAU5"),
        ("Callorhinchus milii", "callorhinchus_milii", "V9LEK8"),
        # Common names and MHC prefixes
        ("human", "human", "P61769"),
        ("mouse", "mouse", "P01887"),
        ("rhesus", "macaca_mulatta", "Q6V7J5"),
        ("cynomolgus", "macaca_fascicularis", "Q8SPW0"),
        ("chimp", "pan_troglodytes", "P61770"),
        ("giant panda", "ailuropoda_melanoleuca", "A0A7N5K2L4"),
        ("atlantic cod", "gadus_morhua", "Q9YGI3"),
        ("zebrafish", "danio_rerio", "E7F1G6"),
        ("nurse shark", "ginglymostoma_cirratum", "F4ZE04"),
        ("catshark", "scyliorhinus_torazame", "A0A401QAU5"),
        ("elephant shark", "callorhinchus_milii", "V9LEK8"),
        ("BoLA", "cattle", "P01888"),
        ("SLA", "pig", "Q07717"),
        ("DLA", "dog", "E2RN10"),
        ("Mamu", "macaca_mulatta", "Q6V7J5"),
        ("Mafa", "macaca_fascicularis", "Q8SPW0"),
        ("Patr", "pan_troglodytes", "P61770"),
        ("Gogo", "gorilla_gorilla", "P61771"),
        ("Ptal", "pteropus_alecto", "8HT9_B"),
        # Direct allele key and accession lookups
        ("B2M_human", "human", "P61769"),
        ("P61770", "pan_troglodytes", "P61770"),
    ],
)
def test_lookup_b2m_coverage_and_aliases(query: str, expected_key: str, expected_acc: str):
    rec = lookup_b2m(query)
    assert isinstance(rec, B2MRecord)
    assert rec.species_key == expected_key
    assert rec.uniprot_accession == expected_acc
    assert 90 <= len(rec.mature_sequence) <= 108


def test_b2m_mature_vs_full_sequence():
    human_full = get_b2m_sequence("Homo sapiens", mature=False)
    human_mature = get_b2m_sequence("Homo sapiens", mature=True)
    assert human_full is not None and human_mature is not None
    assert len(human_full) == 119
    assert len(human_mature) == 99
    assert human_mature.startswith("IQRTPKIQVY")
    assert human_full.endswith(human_mature)

    # Mature-only curated crystal sequence (Pteropus alecto PDB 8HT9_B)
    bat_rec = lookup_b2m("Pteropus alecto")
    assert bat_rec is not None
    assert bat_rec.signal_end == 0
    assert bat_rec.mature_sequence == bat_rec.sequence
    assert bat_rec.mature_sequence.startswith("EPRTPKIQVY")


def test_b2m_genus_fallback_is_opt_in():
    assert lookup_b2m("Scyliorhinus canicula", allow_genus_fallback=False) is None
    hit = lookup_b2m("Scyliorhinus canicula", allow_genus_fallback=True)
    assert hit is not None
    assert hit.species_key == "scyliorhinus_torazame"
    assert lookup_b2m("Nonexistent species", allow_genus_fallback=True) is None
    assert lookup_b2m("") is None
    assert lookup_b2m(None) is None


def test_b2m_table_integrity_and_package_exports():
    table = load_b2m_table()
    assert len(table) >= 285
    for key, rec in table.items():
        assert rec.species_key == key
        assert rec.sequence and set(rec.sequence).issubset(VALID_AA)
        assert rec.mature_sequence and set(rec.mature_sequence).issubset(VALID_AA)
        assert rec.mature_sequence.count("C") >= 2

    assert mhcseqs.lookup_b2m is lookup_b2m
    assert mhcseqs.get_b2m_sequence is get_b2m_sequence
    assert mhcseqs.normalize_b2m_species is normalize_b2m_species


def test_b2m_exact_species_not_shadowed_by_subspecies_and_common_names():
    """Issue #283: exact Anas platyrhynchos beats subspecies row; multi-word common names resolve cleanly."""
    mallard = lookup_b2m("Anas platyrhynchos")
    assert mallard is not None
    assert mallard.species_key == "anas_platyrhynchos"

    assert normalize_b2m_species("House mouse") == "Mus musculus"
    assert normalize_b2m_species("pig tailed macaque") == "Macaca nemestrina"
    assert normalize_b2m_species("pig-tailed macaque") == "Macaca nemestrina"
    mouse_hit = lookup_b2m("House mouse")
    assert mouse_hit is not None and mouse_hit.species == "Mus musculus"
