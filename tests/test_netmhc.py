"""Reference-extraction controls from the public mhcseqs 2.63.1 catalog.

The fixture retains the named mature protein, groove domains, identifiers
and source metadata. No predictor tables or binaries are needed.
"""

import shutil
from pathlib import Path

import pytest

from mhcseqs import AlleleCatalog, netmhc_chain, netmhc_pseudoseq
from mhcseqs.__main__ import main

FIXTURE = Path(__file__).parent / "fixtures" / "netmhc.csv"


@pytest.fixture(scope="module")
def catalog():
    return AlleleCatalog.from_csv(FIXTURE)


@pytest.mark.parametrize(
    "allele,start,structural,predictor",
    [
        ("HLA-A*24:164", 16, "IP", "PL"),
        ("HLA-A*24:399", 16, "IE", "EL"),
        ("HLA-A*32:80", 16, "FA", "AL"),
        ("HLA-B*51:50", 16, "IG", "GL"),
        ("SLA-3*04:02", 27, "-", "D"),
        # Even a historical table that agrees with IMGT can differ on replay.
        ("HLA-B*51:12", 16, "IAD", "ALY"),
    ],
)
def test_class_i_local_register(catalog, allele, start, structural, predictor):
    baseline = catalog.pseudoseq(allele, "netmhcpan")
    offset = start - 1
    assert baseline[offset : offset + len(structural)] == structural
    assert netmhc_pseudoseq(allele, catalog=catalog) == baseline[:offset] + predictor + baseline[offset + len(structural) :]


@pytest.mark.parametrize("alpha,expected", [("05:01", "R-"), ("05:100", "RC"), ("05:105", "CR")])
def test_dq_extraction_requires_the_protein(catalog, alpha, expected):
    chain = f"HLA-DQA1*{alpha}"
    pair = f"{chain}/DQB1*02:01"
    assert catalog.pseudoseq(pair, "netmhciipan") == "YNYHQ-RFATVLHSLYFGLSSFAIRKARVHLETT"
    assert netmhc_chain(catalog.get(chain).mature_sequence, "alpha")[5:7] == expected
    assert netmhc_pseudoseq(pair, catalog=catalog) == "YNYHQ" + expected.replace("-", "X") + "FATVLHSLYFGLSSFAIRKARVHLETT"


@pytest.mark.parametrize(
    "pair,expected",
    [
        ("HLA-DQA1*01:02/DQB1*06:02", "CNYHQGGGARVAHIMFFGLTYYDVGTETVHVAGI"),
        ("HLA-DPA1*01:03/DPB1*04:01", "YAFFMFSGGAILNTLFGQFEYFAIEKVRMHLGMT"),
    ],
)
def test_unaffected_dq_and_dp(catalog, pair, expected):
    assert catalog.pseudoseq(pair, "netmhciipan") == expected
    assert netmhc_pseudoseq(pair, catalog=catalog) == expected


def test_clipped_terminal_sites_are_unknown(catalog):
    assert netmhc_chain(catalog.get("H2-Aa*u").mature_sequence, "alpha") == "XXYFLRSGGQTGHVL"
    assert netmhc_chain(catalog.get("BoLA-DRB3*002:02").mature_sequence, "beta") == "XXXFDYYDIRAATYHGVFT"


def test_unambiguous_controls(catalog):
    assert netmhc_pseudoseq("HLA-A*02:01", catalog=catalog) == "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    assert netmhc_pseudoseq("HLA-DRB1*01:01", catalog=catalog) == "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT"
    alpha = netmhc_chain(catalog.get("H2-Ea*k").mature_sequence, "alpha")
    beta = netmhc_chain(catalog.get("H2-EB*uniprot:Q31163").mature_sequence, "beta")
    assert alpha + beta == "QEFFIASGAAVDAVMECSLVYFDFQKETVHIFFL"


def test_netmhc_rejects_incomplete_pairs_and_invalid_sources(catalog):
    with pytest.raises(ValueError, match="complete Class II"):
        netmhc_pseudoseq("HLA-DQA1*05:01", catalog=catalog)
    with pytest.raises(ValueError, match="ungapped"):
        netmhc_chain("YNYHQ-R", "alpha")
    with pytest.raises(ValueError, match="No local alignment"):
        netmhc_chain("XXXXX", "heavy")
    with pytest.raises(ValueError, match="chain must"):
        netmhc_chain("MKL", "other")


def test_netmhc_batch_cli(tmp_path):
    shutil.copyfile(FIXTURE, tmp_path / "mhc-full-seqs.csv")
    source = tmp_path / "queries.txt"
    source.write_text("HLA-DQA1*05:01/DQB1*02:01\n")
    output = tmp_path / "projections.tsv"
    args = ["netmhc", "HLA-A*02:01", "--input", str(source), "--output-dir", str(tmp_path), "-o", str(output)]
    main(args)
    result = output.read_text()
    assert result.splitlines() == [
        "HLA-A*02:01\tYFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY",
        "HLA-DQA1*05:01/DQB1*02:01\tYNYHQRXFATVLHSLYFGLSSFAIRKARVHLETT",
    ]
    for invalid in ("HLA-A*02:01", "HLA-A*02:01 more", "HLA-DQA1*05:01"):
        source.write_text(invalid)
        with pytest.raises(SystemExit) as exc:
            main(args)
        assert exc.value.code == 2
        assert output.read_text() == result
