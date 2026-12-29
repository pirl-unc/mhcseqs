"""Source-identity controls for #298, #305 and #306, independent of DTU files."""

import csv
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import pytest

from mhcseqs import AlleleCatalog, audit_netmhc, resolve_netmhc
from mhcseqs.pipeline import RAW_FIELDS, build_full_seqs, extract_source_id, load_curated_genbank_references, resolve_header_allele

FIXTURES = Path(__file__).parent / "fixtures"
with (FIXTURES / "netmhc-deposits.csv").open() as f:
    DEPOSITS = list(csv.DictReader(f))


@pytest.fixture(scope="module")
def historical():
    # Subset of the 2.67.0 release. Only equivalence checks need whole proteins.
    return AlleleCatalog.from_csv(FIXTURES / "netmhc-historical.csv")


def nhp01927_record():
    header, *lines = (FIXTURES / "NHP01927.fasta").read_text().splitlines()
    header = header.removeprefix(">")
    allele = resolve_header_allele(header)
    sequence = "".join(lines)
    return dict(
        allele_raw=allele.allele_raw,
        allele_normalized=allele.allele_normalized,
        two_field_allele=allele.two_field_allele,
        gene=allele.gene,
        species=allele.species,
        species_prefix=allele.species_prefix,
        species_category="nhp",
        mhc_class=allele.mhc_class,
        chain="alpha",
        source="ipd_mhc",
        source_id=extract_source_id(header, "ipd_mhc"),
        sequence=sequence,
        seq_len=str(len(sequence)),
    )


def build_subset(directory, rows):
    raw = directory / "raw.csv"
    full = directory / "full.csv"
    with raw.open("w") as output:
        writer = csv.DictWriter(output, fieldnames=RAW_FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    before = raw.read_bytes()
    build_full_seqs(raw, full, directory / "report.txt")
    assert raw.read_bytes() == before
    return AlleleCatalog.from_csv(full)


@pytest.fixture(scope="module")
def deposits(tmp_path_factory):
    accessions = {row["accession"] for row in DEPOSITS}
    rows = [r for r in load_curated_genbank_references() if r["source_id"] in accessions]
    assert len(rows) == 11
    return build_subset(tmp_path_factory.mktemp("deposits"), [*rows, nhp01927_record()])


@pytest.mark.parametrize("record", DEPOSITS, ids=[r["label"] for r in DEPOSITS])
def test_deposited_protein_and_projection(deposits, record):
    projection = resolve_netmhc(record["label"], catalog=deposits)
    entry = projection.alpha
    assert entry is deposits.get(record["accession"])
    assert len(entry.sequence) == int(record["length"])
    assert sha256(entry.sequence.encode()).hexdigest() == record["protein_sha256"]
    assert sha256(projection.sequence.encode()).hexdigest() == record["projection_sha256"]
    assert projection.is_complete_groove and projection.is_complete_pseudoseq


def test_accession_scope_and_coverage(deposits):
    assert deposits.get("BoLA-T5").species == "Bos indicus"
    assert deposits.get("BoLA-T7").species == "Bos indicus x Bos taurus"
    assert deposits.get("SLA-2-LWH") is deposits.get("SLA-2:LWH.AA")
    fragment = deposits.get("Mamu A2*0547")
    assert fragment is deposits.get("BAI44723.1")
    assert fragment.source_is_fragment == "True" and fragment.is_questionable
    assert fragment.two_field_allele == "Mamu-A2*genbank:BAI44723.1"
    for label in ("Mamu-A2*05:47", "SLA-1-HB02", "Mamu-A1:11301"):
        assert deposits.get(label) is None


def test_nhp01927_preserves_both_partial_submissions(deposits):
    original = nhp01927_record()
    assert len(original["sequence"]) == 137
    corrected = deposits.get("NHP01927")
    assert corrected.source == "ipd_mhc_cdna"
    assert corrected.protein_seq_selection == "curated_cdna_translation"
    # EF112555.1 / ABL84448.1 and LR723102.1 / VWE29604.1
    assert sha256(corrected.sequence[25:298].encode()).hexdigest() == "332498f252a2664d89e071db48ef6ce9df20819f8b3e7db20743fd222ba8f859"


@pytest.mark.parametrize("change", ["sequence", "source_id", "source", "allele_normalized"])
def test_nhp01927_only_corrects_the_known_record(tmp_path, change):
    row = nhp01927_record()
    row[change] = {"sequence": row["sequence"][:-1] + "A", "source_id": "NHP10848", "source": "genbank", "allele_normalized": "Mamu-A3*13:08"}[change]
    entry = build_subset(tmp_path, [row]).get("Mamu-A3*13:08")
    assert entry.sequence == row["sequence"]
    assert entry.source == row["source"]


def test_audit_keeps_historical_spelling_until_lookup(tmp_path, historical):
    expected = {
        "HLA-A9201": "HLA02538",
        "BoLA-N:00901": "BOLA03177",
        "Mamu-A2:0501": "NHP01891",
        "Eqca-1600101": "ELA04963",
        "Patr-A2301": "NHP01096",
        "Patr-A23:01": "NHP01096",
        "HLA-A03:260": "HLA28002",
        "HLA-A3014": "HLA02116",
        "Mamu-AG:02012": "NHP11048",
        "SLA-2:CDY.AA": "SLA06176",
        "SLA-3-HB01": "SLA06202",
    }
    # With no residue information the labels must still select the same proteins.
    table = tmp_path / "names.dat"
    table.write_text("".join(f"{name} {'X' * 34}\n" for name in expected))
    frame = audit_netmhc(table, catalog=historical)
    assert dict(zip(frame.predictor_id, frame.accession, strict=True)) == expected
    assert set(frame.match) == {"neither"}


def test_protein_equivalence_is_conditional_and_predictor_only(historical):
    label = "SLA-2:CDY.AA"
    assert historical.get(label) is None
    entry = historical.get("SLA06176")
    changed = AlleleCatalog([replace(entry, sequence=entry.sequence[:-1])])
    with pytest.raises(ValueError, match="complete protein"):
        resolve_netmhc(label, catalog=changed)


def test_reused_predictor_names_require_explicit_identity(historical):
    for label in ("Patr-C0303", "Patr-C03:03", "SLA-6:0102", "Mamu-A2:0505"):
        with pytest.raises(ValueError, match="Reused"):
            resolve_netmhc(label, catalog=historical)
    assert resolve_netmhc("Mamu-A2*05:05", catalog=historical).alpha.source_id == "NHP10848"
