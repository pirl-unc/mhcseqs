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


def test_resolved_netmhc_sources_and_projections(catalog):
    from mhcseqs import resolve_netmhc

    dq = resolve_netmhc("HLA-DQA1*05:01/DQB1*02:01", catalog=catalog)
    assert (dq.alpha.source_id, dq.beta.source_id) == ("HLA00613", "HLA00622")
    assert (dq.structural[5:7], dq.raw[5:7], dq.sequence[5:7]) == ("-R", "R-", "RX")
    heavy = resolve_netmhc("HLA-A*24:164", catalog=catalog)
    assert heavy.beta is None
    assert heavy.alpha.source_id == "HLA06119"
    assert (heavy.structural[15:17], heavy.sequence[15:17]) == ("IP", "PL")


def test_audit_keeps_aliases_and_compares_each_method(tmp_path, catalog):
    from hashlib import sha256

    from mhcseqs import audit_netmhc

    table = tmp_path / "reference.dat"
    table.write_text(
        "HLA-A02:01 YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY\n"
        "HLA-DQA10501-DQB10201 YNYHQRXFATVLHSLYFGLSSFAIRKARVHLETT\n"
        "HLA-B51:12 YYATYRNIFTNTYENIADWTYNYYTWAELAYLWH\n"
        "HLA-B5112 YYATYRNIFTNTYENIADWTYNYYTWAELAYLWH\n"
        "HLA-DPA10103-DPB111301 YAFFMFSGGAILNTLHLQFEYFDIEEVRMHLGMT\n"
        "HLA-A*02:01 XFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY\n"
        "HLA-A*01:01 YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY\n"
    )
    frame = audit_netmhc(table, catalog=catalog)
    assert frame["match"].tolist() == ["both", "extraction", "structural", "structural", "structural", "neither", "unresolved"]
    assert frame.loc[1, "structural_changes"] == "6R>-,7X>R"
    assert frame.loc[1, "extraction_changes"] == ""
    assert frame.loc[1, "accession"] == "HLA00613/HLA00622"
    assert frame.loc[1, "mature_length"] == "231/229"
    assert frame.loc[2:3, "predictor_id"].tolist() == ["HLA-B51:12", "HLA-B5112"]
    assert frame.loc[2:3, "allele"].tolist() == ["HLA-B*51:12"] * 2
    assert frame.loc[2, "extraction_changes"] == "16I>A,17A>L,18D>Y"
    assert frame.loc[2, "mature_sha256"] == sha256(catalog.get("HLA-B*51:12").mature_sequence.encode()).hexdigest()
    assert frame.loc[4, "extraction_changes"] == "16H>X"
    assert frame.loc[5, "structural_changes"] == frame.loc[5, "extraction_changes"] == "1X>Y"
    assert frame.loc[6, "error"] and not frame.loc[6, "extraction"]


@pytest.mark.parametrize("text", ["", "id", "id AAA", "id " + "-" * 34, ("id " + "A" * 34 + "\n") * 2, "id " + "A" * 34 + " extra"])
def test_bad_netmhc_table_is_rejected(tmp_path, text):
    from mhcseqs import read_netmhc_table

    table = tmp_path / "bad.dat"
    table.write_text(text)
    with pytest.raises(ValueError, match="bad.dat"):
        read_netmhc_table(table)


def test_netmhc_audit_cli_preserves_unresolved_rows(tmp_path):
    import csv

    shutil.copyfile(FIXTURE, tmp_path / "mhc-full-seqs.csv")
    table = tmp_path / "source.dat"
    table.write_text("HLA-A*01:01 YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY\n")
    out = tmp_path / "audit.tsv"
    args = ["netmhc", "--audit", str(table), "--output-dir", str(tmp_path)]
    main([*args, "-o", str(out)])
    with out.open() as handle:
        (row,) = csv.DictReader(handle, delimiter="\t")
    assert row["predictor_id"] == "HLA-A*01:01"
    assert row["match"] == "unresolved"
    assert row["error"] and row["structural"] == row["extraction"] == ""
    for invalid in (["--input", str(table)], ["HLA-A*02:01"], ["-o", str(table)]):
        with pytest.raises(SystemExit):
            main([*args, *invalid])
