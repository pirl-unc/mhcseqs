"""Tests for the unified pseudosequence registry, extraction API, catalog batching, and CLI."""

from __future__ import annotations

import csv
import io
import json
from pathlib import Path

import pytest

import mhcseqs
from mhcseqs.alleles import allele_aliases
from mhcseqs.catalog import AlleleCatalog, CatalogEntry
from mhcseqs.imgt import (
    HLA_A0201_G_ALPHA1,
    HLA_A0201_G_ALPHA2,
    HLA_DRA0101_G_ALPHA,
    HLA_DRB1_0101_G_BETA,
    IMGT_PAN_CLASS_GROOVE_SLOTS,
    align_groove_to_imgt,
)
from mhcseqs.imgt_c_domain import HLA_A0201_C_ALPHA3, HLA_DRA0101_C_ALPHA2, HLA_DRB1_0101_C_BETA2
from mhcseqs.pseudosequences import (
    GROOVE_REGION_MIN_SEPARATION,
    GROOVE_REGIONS,
    SCOPES,
    Pseudoseq,
    PseudoseqBaseline,
    PseudoseqPosition,
    Region,
    Scope,
    get_pseudoseq,
    list_pseudoseqs,
    normalize_region,
    normalize_scope,
    pseudoseq,
    pseudoseqs,
    pseudoseqs_dataframe,
    validate_pseudoseqs,
)

HLA_A0201_MATURE = (
    HLA_A0201_G_ALPHA1 + HLA_A0201_G_ALPHA2 + HLA_A0201_C_ALPHA3 + "EPSSQPTIPIVGIIAGLVLFGAVITGAVVAAVMWRRKSSDRKGGSYSQAASSDSAQGSDVSLTACKV"
)
HLA_DRA0101_MATURE = (
    HLA_DRA0101_G_ALPHA
    + HLA_DRA0101_C_ALPHA2
    + "VEPETVCNKALSPVELGEPNTLICFIDKFTPPVVNVTWLRNGKPVTTGVSETVFLPREDHLFRKFHYLPFL"
    + "PSTEDVYDCRVEHWGLDEPLLKHWEFDAPSPLPETTENVVCALGLTVGLVGIIIGTIFIIKGVRKSNAAERRGPL"
)
HLA_DRB1_0101_MATURE = "GDTR" + HLA_DRB1_0101_G_BETA + HLA_DRB1_0101_C_BETA2 + "AQSKMLSGVGGFVLGLLFLGAGLFIYFRNQKGHSGLQPTGFLS"
HLA_DRB1_0401_GROOVE = "GDTRPRFLEQVKHECHFFNGTERVRFLDRYFYHQEEYVRFDSDVGEYRAVTELGRPDAEYWNSQKDLLEQKRAAVDTYCRHNYGVGESFTVQR"
HLA_DRB1_0401_MATURE = HLA_DRB1_0401_GROOVE + HLA_DRB1_0101_C_BETA2 + "AQSKMLSGVGGFVLGLLFLGAGLFIYFRNQKGHSGLQPTGFLS"
HLA_DQA1_0501_GROOVE = "EDIVADHVASYGVNLYQSYGPSGQYTHEFDGDEQFYVDLGRKETVWCLPVLRQFRFDPQFALTNIAVLKHNLNSLIKRSNSTAAT"
HLA_DQB1_0201_GROOVE = "RDSPEDFVYQFKGMCYFTNGTERVRLVSRSIYNREEIVRFDSDVGEFRAVTLLGLPAAEYWNSQKDILERKRAAVDRVCRHNYQLELRTTLQR"


def _mini_catalog() -> AlleleCatalog:
    entries = [
        CatalogEntry(
            two_field_allele="HLA-A*02:01",
            representative_allele="HLA-A*02:01:01:01",
            gene="A",
            mhc_class="I",
            chain="alpha",
            species="Homo sapiens",
            species_category="human",
            species_prefix="HLA",
            source="imgt_hla",
            source_id="HLA00001",
            is_functional=True,
            groove_status="ok",
            groove1=HLA_A0201_G_ALPHA1,
            groove2=HLA_A0201_G_ALPHA2,
            ig_domain=HLA_A0201_C_ALPHA3,
            mature_sequence=HLA_A0201_MATURE,
            sequence=HLA_A0201_MATURE,
        ),
        CatalogEntry(
            two_field_allele="HLA-DRA*01:01",
            representative_allele="HLA-DRA*01:01:01:01",
            gene="DRA",
            mhc_class="II",
            chain="alpha",
            species="Homo sapiens",
            species_category="human",
            species_prefix="HLA",
            source="imgt_hla",
            source_id="HLA00662",
            is_functional=True,
            groove_status="ok",
            groove1=HLA_DRA0101_G_ALPHA,
            groove2="",
            ig_domain=HLA_DRA0101_C_ALPHA2,
            mature_sequence=HLA_DRA0101_MATURE,
            sequence=HLA_DRA0101_MATURE,
        ),
        CatalogEntry(
            two_field_allele="HLA-DRB1*01:01",
            representative_allele="HLA-DRB1*01:01:01",
            gene="DRB1",
            mhc_class="II",
            chain="beta",
            species="Homo sapiens",
            species_category="human",
            species_prefix="HLA",
            source="imgt_hla",
            source_id="HLA00664",
            is_functional=True,
            groove_status="ok",
            groove1="",
            groove2="GDTR" + HLA_DRB1_0101_G_BETA,
            ig_domain=HLA_DRB1_0101_C_BETA2,
            mature_sequence=HLA_DRB1_0101_MATURE,
            sequence=HLA_DRB1_0101_MATURE,
        ),
        CatalogEntry(
            two_field_allele="HLA-DRB1*04:01",
            representative_allele="HLA-DRB1*04:01:01",
            gene="DRB1",
            mhc_class="II",
            chain="beta",
            species="Homo sapiens",
            species_category="human",
            species_prefix="HLA",
            source="imgt_hla",
            source_id="HLA00685",
            is_functional=True,
            groove_status="ok",
            groove1="",
            groove2=HLA_DRB1_0401_GROOVE,
            ig_domain=HLA_DRB1_0101_C_BETA2,
            mature_sequence=HLA_DRB1_0401_MATURE,
            sequence=HLA_DRB1_0401_MATURE,
        ),
        CatalogEntry(
            two_field_allele="HLA-DQA1*05:01",
            representative_allele="HLA-DQA1*05:01:01",
            gene="DQA1",
            mhc_class="II",
            chain="alpha",
            species="Homo sapiens",
            species_category="human",
            species_prefix="HLA",
            source="imgt_hla",
            source_id="HLA00613",
            is_functional=True,
            groove_status="ok",
            groove1=HLA_DQA1_0501_GROOVE,
            groove2="",
            ig_domain=HLA_DRA0101_C_ALPHA2,
            mature_sequence=HLA_DQA1_0501_GROOVE + HLA_DRA0101_C_ALPHA2,
            sequence=HLA_DQA1_0501_GROOVE + HLA_DRA0101_C_ALPHA2,
        ),
        CatalogEntry(
            two_field_allele="HLA-DQB1*02:01",
            representative_allele="HLA-DQB1*02:01:01",
            gene="DQB1",
            mhc_class="II",
            chain="beta",
            species="Homo sapiens",
            species_category="human",
            species_prefix="HLA",
            source="imgt_hla",
            source_id="HLA00622",
            is_functional=True,
            groove_status="ok",
            groove1="",
            groove2=HLA_DQB1_0201_GROOVE,
            ig_domain=HLA_DRB1_0101_C_BETA2,
            mature_sequence=HLA_DQB1_0201_GROOVE + HLA_DRB1_0101_C_BETA2,
            sequence=HLA_DQB1_0201_GROOVE + HLA_DRB1_0101_C_BETA2,
        ),
    ]
    return AlleleCatalog(entries)


def _write_mini_catalog_csv(tmp_path: Path, catalog: AlleleCatalog) -> Path:
    csv_path = tmp_path / "mhc-full-seqs.csv"
    rows = catalog.to_dicts()
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return csv_path


def test_registry_invariants_exact_pan_union_and_roundtrip():
    validate_pseudoseqs()

    # Categorical StrEnum exports and strict normalization
    assert isinstance(Scope.CLASS_II, str) and Scope.CLASS_II == "class_ii"
    assert isinstance(Region.BINDING_GROOVE, str) and Region.BINDING_GROOVE == "binding_groove"
    assert isinstance(PseudoseqBaseline.MHCFLURRY_39, str) and PseudoseqBaseline.MHCFLURRY_39 == "mhcflurry_39"
    assert normalize_scope(Scope.CLASS_I) is Scope.CLASS_I
    assert normalize_scope("class_ii") is Scope.CLASS_II
    assert normalize_region("binding_groove") is Region.BINDING_GROOVE
    assert normalize_region("ectodomain") is Region.ECTODOMAIN
    assert normalize_region("chain") is Region.CHAIN
    with pytest.raises(ValueError, match="Unknown scope"):
        normalize_scope("joint")
    with pytest.raises(ValueError, match="Unknown scope"):
        normalize_scope("i")
    with pytest.raises(ValueError, match="Unknown region"):
        normalize_region("bogus_region")

    all_ps = list_pseudoseqs()
    assert len(all_ps) == 19
    assert len(list_pseudoseqs(include_baselines=False)) == 15
    assert [len(p) for p in list_pseudoseqs(scope=Scope.PAN_CLASS, include_baselines=False)] == [46, 72, 87, 100, 201]
    assert [len(p) for p in list_pseudoseqs(scope=Scope.CLASS_I, include_baselines=False)] == [34, 69, 84, 97, 196]
    assert [len(p) for p in list_pseudoseqs(scope=Scope.CLASS_II, include_baselines=False)] == [34, 65, 77, 90, 185]

    # Every groove region satisfies exact pan_class == class_i | class_ii and >= 10 aa separation
    for scope in SCOPES:
        region_specs = [get_pseudoseq(r, scope=scope) for r in GROOVE_REGIONS]
        for a, b in zip(region_specs, region_specs[1:]):
            assert len(b) - len(a) >= GROOVE_REGION_MIN_SEPARATION
            assert set(a.pan_indices) < set(b.pan_indices)

    for region in GROOVE_REGIONS:
        pan = set(get_pseudoseq(region, scope=Scope.PAN_CLASS).pan_indices)
        c1 = set(get_pseudoseq(region, scope=Scope.CLASS_I).pan_indices)
        c2 = set(get_pseudoseq(region, scope=Scope.CLASS_II).pan_indices)
        assert pan == (c1 | c2)

    # Single-string ID lookup and (region, scope) lookup resolve to the exact same object
    for ps in all_ps:
        assert isinstance(ps, Pseudoseq)
        assert isinstance(ps.scope, Scope)
        assert get_pseudoseq(ps.id) is ps
        assert get_pseudoseq(ps) is ps
        if not ps.is_baseline:
            assert ps.region is ps.name
            assert get_pseudoseq(ps.name, scope=ps.scope) is ps
            assert get_pseudoseq(f"{ps.scope}:{ps.name}") is ps
        else:
            assert ps.region is None

    # NetMHCpan/NetMHCIIpan match class_i:pocket / class_ii:pocket identically
    assert get_pseudoseq(PseudoseqBaseline.NETMHCPAN).slots == get_pseudoseq(Region.POCKET, scope=Scope.CLASS_I).slots
    assert get_pseudoseq(PseudoseqBaseline.NETMHCIIPAN).slots == get_pseudoseq(Region.POCKET, scope=Scope.CLASS_II).slots

    # Metadata check on binding_groove
    bg = get_pseudoseq(Region.BINDING_GROOVE)
    assert len(bg) == 87
    assert isinstance(bg.positions[0], PseudoseqPosition)
    assert bg.positions[0].index == 0
    assert IMGT_PAN_CLASS_GROOVE_SLOTS[bg.positions[0].pan_index] == bg.positions[0].slot
    as_dict = bg.to_dict()
    assert as_dict["id"] == "binding_groove" and as_dict["is_baseline"] is False
    assert as_dict["length"] == 87 and len(as_dict["positions"]) == 87

    # Invalid names, non-groove regions, and conflicting scopes fail loudly
    with pytest.raises(ValueError, match="Unknown pseudoseq"):
        get_pseudoseq("bogus_name")
    with pytest.raises(ValueError, match="Unknown scope"):
        get_pseudoseq(Region.POCKET, scope="bogus_scope")
    with pytest.raises(ValueError, match="not a groove pseudosequence"):
        get_pseudoseq(Region.ECTODOMAIN)
    with pytest.raises(ValueError, match="not a groove pseudosequence"):
        get_pseudoseq(Region.CHAIN)
    with pytest.raises(ValueError, match="only supports scope='class_i'"):
        get_pseudoseq(PseudoseqBaseline.NETMHCPAN, scope=Scope.CLASS_II)
    with pytest.raises(ValueError, match="conflicts with scope"):
        get_pseudoseq("class_i:binding_groove", scope=Scope.CLASS_II)


def test_pseudoseq_extraction_and_scope_guardrails(tmp_path: Path):
    cat = _mini_catalog()
    _write_mini_catalog_csv(tmp_path, cat)

    # Single-call extraction via top-level mhcseqs.pseudoseq and catalog.pseudoseq
    a02_bg = mhcseqs.pseudoseq("HLA-A*02:01", "binding_groove", catalog=cat)
    dr04_bg = mhcseqs.pseudoseq("HLA-DRA*01:01/DRB1*04:01", "binding_groove", catalog=cat)
    dr04_auto = mhcseqs.pseudoseq("HLA-DRB1*04:01", "binding_groove", catalog=cat)
    dq_c2 = mhcseqs.pseudoseq("HLA-DQA1*05:01", "class_ii:binding_groove", beta="HLA-DQB1*02:01", catalog=cat)

    assert len(a02_bg) == 87
    assert len(dr04_bg) == 87
    assert dr04_auto == dr04_bg
    assert len(dq_c2) == 77
    assert mhcseqs.pseudoseq("HLA-A*02:01", "netmhcpan", search_dir=tmp_path) == "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    assert mhcseqs.pseudoseq("HLA-DRB1*01:01", "netmhciipan", search_dir=tmp_path) == "QEFFIASGAAVDAIMWLFLECYDLQRATYHVGFT"
    assert len(mhcseqs.pseudoseq("HLA-A*02:01", "mhcflurry_39", catalog=cat)) == 39

    # Point mutations apply before extraction
    a02_mut = mhcseqs.pseudoseq("HLA-A*02:01", "netmhcpan", mutations=["K66A"], catalog=cat)
    assert a02_mut != "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    assert a02_mut[7] == "A"

    # Works directly on GrooveAlignment and raw groove sequences without catalog
    aln = align_groove_to_imgt(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2, mhc_class="I")
    assert pseudoseq(aln, "binding_groove") == a02_bg
    assert aln.pseudoseq("binding_groove") == a02_bg
    assert get_pseudoseq("binding_groove").extract(HLA_A0201_G_ALPHA1, HLA_A0201_G_ALPHA2, mhc_class="I") == a02_bg

    # Custom missing/deleted placeholders work identically
    dq_custom = cat.pseudoseq("HLA-DQA1*05:01/DQB1*02:01", "binding_groove", deleted=".")
    assert "." in dq_custom and "-" not in dq_custom
    assert dq_custom.replace(".", "-") == cat.pseudoseq("HLA-DQA1*05:01/DQB1*02:01", "binding_groove")

    # Fail early and loudly on Class I vs Class II scope mismatches
    with pytest.raises(ValueError, match="scope 'class_ii'"):
        cat.pseudoseq("HLA-A*02:01", "class_ii:binding_groove")
    with pytest.raises(ValueError, match="scope 'class_ii'"):
        cat.pseudoseq("HLA-A*02:01", "netmhciipan")
    with pytest.raises(ValueError, match="scope 'class_i'"):
        cat.pseudoseq("HLA-DRB1*04:01", "class_i:binding_groove")
    with pytest.raises(ValueError, match="scope 'class_i'"):
        cat.pseudoseq("HLA-DRB1*04:01", "mhcflurry_39")

    # Fast deduplicated batch extraction preserves order and matches single-call extraction
    queries = ["HLA-A*02:01", "HLA-DRB1*01:01", "HLA-DRB1*04:01", "HLA-DQA1*05:01/DQB1*02:01", "HLA-A*02:01"]
    batch = pseudoseqs(queries, "groove_core", catalog=cat)
    assert list(batch.keys()) == ["HLA-A*02:01", "HLA-DRB1*01:01", "HLA-DRB1*04:01", "HLA-DQA1*05:01/DQB1*02:01"]
    for q, seq in batch.items():
        assert len(seq) == 72
        assert seq == cat.pseudoseq(q, "groove_core")


def test_catalog_align_all_supports_regions_and_scopes():
    cat = _mini_catalog()

    df_c1 = cat.align_all(region=Region.GROOVE, scope=Scope.CLASS_I)
    assert list(df_c1["allele"]) == ["HLA-A*02:01"]
    row_c1 = df_c1.iloc[0]
    assert len(row_c1["pocket_aligned"]) == 34
    assert len(row_c1["groove_core_aligned"]) == 69
    assert len(row_c1["binding_groove_aligned"]) == 84
    assert len(row_c1["groove_surface_aligned"]) == 97
    assert len(row_c1["groove_aligned"]) == 196
    assert row_c1["pocket_aligned"] == cat.pseudoseq("HLA-A*02:01", PseudoseqBaseline.NETMHCPAN)

    # Single compact groove region emits just that region's aligned column
    df_bg_c2 = cat.align_all(region=Region.BINDING_GROOVE, scope=Scope.CLASS_II, class_ii_pairs=["HLA-DQA1*05:01/DQB1*02:01"])
    assert "binding_groove_aligned" in df_bg_c2.columns
    assert "groove_aligned" not in df_bg_c2.columns and "pocket_aligned" not in df_bg_c2.columns
    assert all(len(s) == 77 for s in df_bg_c2["binding_groove_aligned"])

    df_c2 = cat.align_all(region=Region.GROOVE, scope=Scope.CLASS_II, class_ii_pairs=["HLA-DQA1*05:01/DQB1*02:01"])
    assert set(df_c2["mhc_class"]) == {"II"}
    assert "HLA-DQA1*05:01/HLA-DQB1*02:01" in set(df_c2["allele"])
    for row in df_c2.to_dict("records"):
        assert len(row["pocket_aligned"]) == 34
        assert len(row["groove_core_aligned"]) == 65
        assert len(row["binding_groove_aligned"]) == 77
        assert len(row["groove_surface_aligned"]) == 90
        assert len(row["groove_aligned"]) == 185

    with pytest.raises(ValueError, match="only supported for groove regions"):
        list(cat.iter_aligned(region=Region.CHAIN, scope=Scope.CLASS_I))
    with pytest.raises(ValueError, match="only supported for groove regions"):
        list(cat.iter_aligned(region=Region.ECTODOMAIN, scope=Scope.CLASS_I))
    with pytest.raises(ValueError, match="only supported when region=Region.CHAIN"):
        list(cat.iter_aligned(region=Region.GROOVE, include_b2m=True))
    with pytest.raises(ValueError, match="conflicts with mhc_class"):
        list(cat.iter_aligned(region=Region.GROOVE, scope=Scope.CLASS_I, mhc_class="II"))


def test_cli_pseudoseq_and_scoped_align(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    from mhcseqs.__main__ import main

    cat = _mini_catalog()
    _write_mini_catalog_csv(tmp_path, cat)

    # --list
    main(["pseudoseq", "--list", "--scope", "pan_class", "--format", "json"])
    listed = json.loads(capsys.readouterr().out)
    assert [item["id"] for item in listed] == ["pocket", "groove_core", "binding_groove", "groove_surface", "groove"]
    assert [item["length"] for item in listed] == [46, 72, 87, 100, 201]
    assert all(item["is_baseline"] is False for item in listed)

    # --info
    main(["pseudoseq", "--info", "class_ii:pocket", "--format", "json"])
    info = json.loads(capsys.readouterr().out)
    assert info["id"] == "class_ii:pocket" and info["length"] == 34 and len(info["positions"]) == 34

    # Single and batch allele extraction
    main(["pseudoseq", "HLA-A*02:01", "--region", "netmhcpan", "--output-dir", str(tmp_path)])
    assert capsys.readouterr().out.strip() == "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"

    main(
        [
            "pseudoseq",
            "HLA-A*02:01",
            "HLA-DRA*01:01/DRB1*04:01",
            "--region",
            "binding_groove",
            "--output-dir",
            str(tmp_path),
            "--format",
            "json",
        ]
    )
    out = json.loads(capsys.readouterr().out)
    assert out["pseudoseq"] == "binding_groove" and out["length"] == 87
    assert len(out["sequences"]["HLA-A*02:01"]) == 87
    assert len(out["sequences"]["HLA-DRA*01:01/DRB1*04:01"]) == 87

    # Scoped mhcseqs align --region binding_groove --scope class_ii (auto-selects binding_groove_aligned for FASTA)
    main(
        [
            "align",
            "--region",
            "binding_groove",
            "--scope",
            "class_ii",
            "--output-dir",
            str(tmp_path),
            "--format",
            "fasta",
        ]
    )
    fasta = capsys.readouterr().out
    seq_lines = [line.strip() for line in fasta.splitlines() if line and not line.startswith(">")]
    assert seq_lines and all(len(s) == 77 for s in seq_lines)


def _mini_catalog_with_nonhuman() -> AlleleCatalog:
    base = list(_mini_catalog().entries)
    base.extend(
        [
            CatalogEntry(
                two_field_allele="Mamu-A1*001:01",
                representative_allele="Mamu-A1*001:01:01:01",
                gene="A1",
                mhc_class="I",
                chain="alpha",
                species="Macaca mulatta",
                species_category="nhp",
                species_prefix="Mamu",
                source="ipd_mhc",
                source_id="NHP00001",
                is_functional=True,
                groove_status="ok",
                groove1=HLA_A0201_G_ALPHA1,
                groove2=HLA_A0201_G_ALPHA2,
                ig_domain=HLA_A0201_C_ALPHA3,
                mature_sequence=HLA_A0201_MATURE,
                sequence=HLA_A0201_MATURE,
            ),
            CatalogEntry(
                two_field_allele="Saha-UC*27:01",
                representative_allele="Saha-UC*27:01",
                gene="UC",
                mhc_class="I",
                chain="alpha",
                species="Sarcophilus harrisii",
                species_category="other_mammal",
                species_prefix="Saha",
                source="curated_genbank",
                source_id="XP_031819388.1",
                is_functional=True,
                groove_status="ok",
                groove1=HLA_A0201_G_ALPHA1,
                groove2=HLA_A0201_G_ALPHA2,
                ig_domain=HLA_A0201_C_ALPHA3,
                mature_sequence=HLA_A0201_MATURE,
                sequence=HLA_A0201_MATURE,
            ),
        ]
    )
    return AlleleCatalog(base)


def test_allele_aliases_historic_heterodimers_and_guardrails():
    hla_a01 = allele_aliases(
        "HLA-A*01:01",
        species="Homo sapiens",
        species_prefix="HLA",
        representative_allele="HLA-A*01:01:01:01",
        source_id="HLA00001",
    )
    assert "HLA-A*01:01:01:01" in hla_a01
    assert "HLA00001" in hla_a01
    # Null/low/questionable and 3-field subtype aliases must never leak onto functional 2-field alleles
    assert not any(tok.endswith(("N", "L", "S", "Q")) for tok in hla_a01)
    assert not any(tok != "HLA-A*01:01:01:01" and tok.count(":") >= 2 for tok in hla_a01)

    mamu = allele_aliases(
        "Mamu-A1*001:01",
        species="Macaca mulatta",
        species_prefix="Mamu",
        representative_allele="Mamu-A1*001:01:01:01",
        source_id="NHP00001",
    )
    assert "Mamu-A*01" in mamu

    gaga = allele_aliases("Gaga-BF2*021:01", species="Gallus gallus", species_prefix="Gaga")
    assert "Gaga-BF2*21:01" in gaga

    saha = allele_aliases("Saha-UC*27:01", species="Sarcophilus harrisii", species_prefix="Saha")
    assert "Saha-I*27:01" in saha

    h2_kb = allele_aliases("H2-K*b", species="Mus musculus", species_prefix="H2")
    assert "H2-Kb" in h2_kb

    dq25 = allele_aliases(
        "HLA-DQA1*05:01",
        species="Homo sapiens",
        species_prefix="HLA",
        representative_allele="HLA-DQA1*05:01:01",
        source_id="HLA00613",
        beta_allele="HLA-DQB1*02:01",
        beta_representative_allele="HLA-DQB1*02:01:01",
        beta_source_id="HLA00622",
    )
    assert "HLA-DQA1*05:01/DQB1*02:01" in dq25
    assert "HLA-DQ2.5" in dq25
    assert "DQ2.5" in dq25
    assert "HLA00613/HLA00622" in dq25

    dr04 = allele_aliases(
        "HLA-DRA*01:01",
        species="Homo sapiens",
        species_prefix="HLA",
        beta_allele="HLA-DRB1*04:01",
        monomorphic_alpha=True,
    )
    assert "HLA-DRB1*04:01" in dr04
    assert "HLA-DRA*01:01/DRB1*04:01" in dr04

    iab = allele_aliases("H2-Aa*b", species="Mus musculus", species_prefix="H2", beta_allele="H2-Ab1*b")
    assert "H2-IAb" in iab and "H2-I-Ab" in iab

    iek = allele_aliases("H2-Ea*k", species="Mus musculus", species_prefix="H2", beta_allele="H2-Eb1*k")
    assert "H2-IEk" in iek and "H2-I-Ek" in iek


def test_historic_alias_roundtrip_and_enriched_align_all_metadata():
    cat = _mini_catalog_with_nonhuman()

    # Historic aliases round-trip cleanly through get() without shadowing canonical entries
    mamu_hit = cat.get("Mamu-A*01")
    assert mamu_hit is not None and mamu_hit.allele == "Mamu-A1*001:01"
    saha_hit = cat.get("Saha-I*27:01")
    assert saha_hit is not None and saha_hit.allele == "Saha-UC*27:01"

    expected_meta = {
        "allele",
        "representative_allele",
        "gene",
        "mhc_class",
        "species",
        "species_category",
        "species_prefix",
        "source",
        "source_id",
        "is_functional",
        "aliases",
    }
    for region in (Region.CHAIN, Region.GROOVE, Region.ECTODOMAIN):
        kwargs = {"class_ii_pairs": ["HLA-DQA1*05:01/DQB1*02:01"]} if region is not Region.CHAIN else {}
        df = cat.align_all(region=region, **kwargs)
        assert expected_meta.issubset(df.columns)
        if region is not Region.ECTODOMAIN:
            assert "groove_status" in df.columns

    df_groove = cat.align_all(region=Region.GROOVE, class_ii_pairs=["HLA-DQA1*05:01/DQB1*02:01"])
    by_allele = df_groove.set_index("allele")
    assert by_allele.loc["Mamu-A1*001:01", "gene"] == "A1"
    assert by_allele.loc["Mamu-A1*001:01", "species_prefix"] == "Mamu"
    assert "Mamu-A*01" in by_allele.loc["Mamu-A1*001:01", "aliases"].split(";")
    assert by_allele.loc["HLA-DQA1*05:01/HLA-DQB1*02:01", "gene"] == "DQA1/DQB1"
    assert "HLA-DQ2.5" in by_allele.loc["HLA-DQA1*05:01/HLA-DQB1*02:01", "aliases"].split(";")
    assert "HLA-DRB1*04:01" in by_allele.loc["HLA-DRA*01:01/HLA-DRB1*04:01", "aliases"].split(";")


def test_pseudoseqs_dataframe_explicit_and_catalog_modes():
    cat = _mini_catalog_with_nonhuman()

    # 1. Explicit alleles list: Class I, inline mutant, historic aliases, Class II beta, heterodimer alias, tuple pair, duplicate
    queries = [
        "HLA-A*02:01",
        "HLA-A*02:01 K66A",
        "Mamu-A*01",
        "Saha-I*27:01",
        "HLA-DRB1*04:01",
        "HLA-DQ2.5",
        ("HLA-DQA1*05:01", "HLA-DQB1*02:01"),
        "HLA-A*02:01",
    ]
    df = mhcseqs.pseudoseqs_dataframe(queries, catalog=cat)
    expected_cols = [
        "query",
        "allele",
        "representative_allele",
        "gene",
        "mhc_class",
        "species",
        "species_category",
        "species_prefix",
        "source",
        "source_id",
        "is_functional",
        "groove_status",
        "aliases",
        "pocket",
        "groove_core",
        "binding_groove",
        "groove_surface",
        "groove",
        "netmhcpan",
        "netmhciipan",
        "mhcflurry_37_groove",
        "mhcflurry_39",
    ]
    assert list(df.columns) == expected_cols
    assert list(df["query"]) == [
        "HLA-A*02:01",
        "HLA-A*02:01 K66A",
        "Mamu-A*01",
        "Saha-I*27:01",
        "HLA-DRB1*04:01",
        "HLA-DQ2.5",
        "HLA-DQA1*05:01/HLA-DQB1*02:01",
    ]

    by_q = df.set_index("query")
    # Wild-type vs inline mutant actually applies K66A
    assert by_q.loc["HLA-A*02:01", "netmhcpan"] == "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"
    assert by_q.loc["HLA-A*02:01 K66A", "netmhcpan"] == cat.pseudoseq("HLA-A*02:01", "netmhcpan", mutations=["K66A"])
    assert by_q.loc["HLA-A*02:01 K66A", "netmhcpan"][7] == "A"
    assert by_q.loc["HLA-A*02:01 K66A", "allele"] == "HLA-A*02:01"

    # Historic aliases resolve to canonical entries and surface aliases
    assert by_q.loc["Mamu-A*01", "allele"] == "Mamu-A1*001:01"
    assert by_q.loc["Mamu-A*01", "species"] == "Macaca mulatta"
    assert "Mamu-A*01" in by_q.loc["Mamu-A*01", "aliases"].split(";")
    assert by_q.loc["Saha-I*27:01", "allele"] == "Saha-UC*27:01"
    assert "Saha-I*27:01" in by_q.loc["Saha-I*27:01", "aliases"].split(";")

    # Tier lengths and opposite-class baseline empty-string handling
    for _, row in df.iterrows():
        assert len(row["pocket"]) == 46
        assert len(row["groove_core"]) == 72
        assert len(row["binding_groove"]) == 87
        assert len(row["groove_surface"]) == 100
        assert len(row["groove"]) == 201
        if row["mhc_class"] == "I":
            assert len(row["netmhcpan"]) == 34
            assert row["netmhciipan"] == ""
            assert len(row["mhcflurry_37_groove"]) == 36
            assert len(row["mhcflurry_39"]) == 39
        else:
            assert row["netmhcpan"] == ""
            assert len(row["netmhciipan"]) == 34
            assert row["mhcflurry_37_groove"] == ""
            assert row["mhcflurry_39"] == ""

    # Custom regions, custom gap/missing placeholders, and empty allele list
    df_custom = cat.pseudoseqs_dataframe(
        ["HLA-A*02:01", "HLA-DQ2.5"],
        regions=[Region.BINDING_GROOVE, PseudoseqBaseline.MHCFLURRY_39],
        deleted=".",
    )
    assert list(df_custom.columns[-2:]) == ["binding_groove", "mhcflurry_39"]
    assert "." in df_custom.loc[1, "binding_groove"] and "-" not in df_custom.loc[1, "binding_groove"]
    assert df_custom.loc[1, "mhcflurry_39"] == ""

    df_empty = pseudoseqs_dataframe([], catalog=cat, include_baselines=False)
    assert df_empty.empty
    assert list(df_empty.columns) == [*expected_cols[:18]]

    # 2. Full / filtered catalog mode (alleles=None) across all 3 scopes
    df_cat = cat.pseudoseqs_dataframe(species="Homo sapiens", class_ii_pairs=["HLA-DQA1*05:01/DQB1*02:01"])
    assert "query" not in df_cat.columns
    assert set(df_cat["species"]) == {"Homo sapiens"}
    assert "HLA-A*02:01" in set(df_cat["allele"])
    assert "HLA-DQA1*05:01/HLA-DQB1*02:01" in set(df_cat["allele"])

    df_c1 = cat.pseudoseqs_dataframe(scope=Scope.CLASS_I, include_baselines=False)
    assert set(df_c1["mhc_class"]) == {"I"}
    assert list(df_c1.columns[-5:]) == ["pocket", "groove_core", "binding_groove", "groove_surface", "groove"]
    assert all(len(s) == 34 for s in df_c1["pocket"])
    assert all(len(s) == 84 for s in df_c1["binding_groove"])
    assert all(len(s) == 196 for s in df_c1["groove"])

    df_c2 = cat.pseudoseqs_dataframe(scope=Scope.CLASS_II, class_ii_pairs=["HLA-DQA1*05:01/DQB1*02:01"])
    assert set(df_c2["mhc_class"]) == {"II"}
    assert "netmhciipan" in df_c2.columns and "netmhcpan" not in df_c2.columns
    assert all(len(s) == 34 for s in df_c2["pocket"])
    assert all(len(s) == 77 for s in df_c2["binding_groove"])
    assert all(len(s) == 185 for s in df_c2["groove"])

    # 3. Guardrails fail early and loudly
    with pytest.raises(ValueError, match="cannot be combined"):
        cat.pseudoseqs_dataframe(["HLA-A*02:01"], species="Homo sapiens")
    with pytest.raises(ValueError, match="incompatible with scope='class_i'"):
        cat.pseudoseqs_dataframe(["HLA-DRB1*04:01"], scope=Scope.CLASS_I)
    with pytest.raises(ValueError, match="incompatible with scope='class_ii'"):
        cat.pseudoseqs_dataframe(["HLA-A*02:01"], scope=Scope.CLASS_II)
    with pytest.raises(ValueError, match="conflicts with mhc_class"):
        cat.pseudoseqs_dataframe(scope=Scope.CLASS_I, mhc_class="II")


def test_cli_pseudoseq_table_and_tsv(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    from mhcseqs.__main__ import main

    cat = _mini_catalog_with_nonhuman()
    _write_mini_catalog_csv(tmp_path, cat)

    # Explicit alleles --table --format csv
    main(["pseudoseq", "HLA-A*02:01", "Mamu-A*01", "HLA-DQ2.5", "--table", "--format", "csv", "--output-dir", str(tmp_path)])
    rows = list(csv.DictReader(io.StringIO(capsys.readouterr().out)))
    assert [r["query"] for r in rows] == ["HLA-A*02:01", "Mamu-A*01", "HLA-DQ2.5"]
    assert rows[1]["allele"] == "Mamu-A1*001:01"
    assert "Mamu-A*01" in rows[1]["aliases"].split(";")
    assert "HLA-DQ2.5" in rows[2]["aliases"].split(";")
    assert len(rows[0]["binding_groove"]) == 87 and len(rows[0]["netmhcpan"]) == 34 and rows[0]["netmhciipan"] == ""
    assert len(rows[2]["binding_groove"]) == 87 and rows[2]["netmhcpan"] == "" and len(rows[2]["netmhciipan"]) == 34

    # Filtered catalog --table --no-baselines --format json
    main(
        [
            "pseudoseq",
            "--table",
            "--species",
            "Macaca mulatta",
            "--no-baselines",
            "--format",
            "json",
            "--output-dir",
            str(tmp_path),
        ]
    )
    records = json.loads(capsys.readouterr().out)
    assert len(records) == 1
    assert records[0]["allele"] == "Mamu-A1*001:01"
    assert "binding_groove" in records[0] and "netmhcpan" not in records[0]

    # Scoped catalog --table --scope class_ii --format tsv
    main(["pseudoseq", "--table", "--scope", "class_ii", "--format", "tsv", "--output-dir", str(tmp_path)])
    tsv_rows = list(csv.DictReader(io.StringIO(capsys.readouterr().out), delimiter="\t"))
    assert tsv_rows and all(r["mhc_class"] == "II" and len(r["binding_groove"]) == 77 for r in tsv_rows)

    # --list and --info support --format tsv
    main(["pseudoseq", "--list", "--scope", "pan_class", "--format", "tsv"])
    list_rows = list(csv.DictReader(io.StringIO(capsys.readouterr().out), delimiter="\t"))
    assert [r["id"] for r in list_rows] == ["pocket", "groove_core", "binding_groove", "groove_surface", "groove"]

    main(["pseudoseq", "--info", "pocket", "--format", "tsv"])
    info_rows = list(csv.DictReader(io.StringIO(capsys.readouterr().out), delimiter="\t"))
    assert len(info_rows) == 46
