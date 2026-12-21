"""Tests for the unified pseudosequence registry, extraction API, catalog batching, and CLI."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

import mhcseqs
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
    PSEUDOSEQ_SCOPES,
    PSEUDOSEQ_TIER_MIN_SEPARATION,
    PSEUDOSEQ_TIERS,
    Pseudoseq,
    PseudoseqPosition,
    get_pseudoseq,
    list_pseudoseqs,
    pseudoseq,
    pseudoseqs,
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

    all_ps = list_pseudoseqs()
    assert len(all_ps) == 19
    assert len(list_pseudoseqs(include_baselines=False)) == 15
    assert [len(p) for p in list_pseudoseqs(scope="pan_class", include_baselines=False)] == [46, 72, 87, 100, 201]
    assert [len(p) for p in list_pseudoseqs(scope="class_i", include_baselines=False)] == [34, 69, 84, 97, 196]
    assert [len(p) for p in list_pseudoseqs(scope="class_ii", include_baselines=False)] == [34, 65, 77, 90, 185]

    # Every tier satisfies exact pan_class == class_i | class_ii and >= 10 aa separation
    for scope in PSEUDOSEQ_SCOPES:
        tiers = [get_pseudoseq(t, scope=scope) for t in PSEUDOSEQ_TIERS]
        for a, b in zip(tiers, tiers[1:]):
            assert len(b) - len(a) >= PSEUDOSEQ_TIER_MIN_SEPARATION
            assert set(a.pan_indices) < set(b.pan_indices)

    for tier in PSEUDOSEQ_TIERS:
        pan = set(get_pseudoseq(tier, scope="pan_class").pan_indices)
        c1 = set(get_pseudoseq(tier, scope="class_i").pan_indices)
        c2 = set(get_pseudoseq(tier, scope="class_ii").pan_indices)
        assert pan == (c1 | c2)

    # Single-string ID lookup and (name, scope) lookup resolve to the exact same object
    for ps in all_ps:
        assert isinstance(ps, Pseudoseq)
        assert get_pseudoseq(ps.id) is ps
        assert get_pseudoseq(ps) is ps
        if ps.is_tier:
            assert get_pseudoseq(ps.name, scope=ps.scope) is ps
            assert get_pseudoseq(f"{ps.scope}:{ps.name}") is ps

    # NetMHCpan/NetMHCIIpan match class_i:pocket / class_ii:pocket identically
    assert get_pseudoseq("netmhcpan").slots == get_pseudoseq("class_i:pocket").slots
    assert get_pseudoseq("netmhciipan").slots == get_pseudoseq("class_ii:pocket").slots

    # Metadata check on binding_groove
    bg = get_pseudoseq("binding_groove")
    assert len(bg) == 87
    assert isinstance(bg.positions[0], PseudoseqPosition)
    assert bg.positions[0].index == 0
    assert IMGT_PAN_CLASS_GROOVE_SLOTS[bg.positions[0].pan_index] == bg.positions[0].slot
    as_dict = bg.to_dict()
    assert as_dict["id"] == "binding_groove" and as_dict["length"] == 87 and len(as_dict["positions"]) == 87

    # Invalid names and conflicting scopes fail loudly
    with pytest.raises(ValueError, match="Unknown pseudoseq"):
        get_pseudoseq("bogus_name")
    with pytest.raises(ValueError, match="Unknown pseudoseq scope"):
        get_pseudoseq("pocket", scope="bogus_scope")
    with pytest.raises(ValueError, match="only supports scope='class_i'"):
        get_pseudoseq("netmhcpan", scope="class_ii")
    with pytest.raises(ValueError, match="conflicts with scope"):
        get_pseudoseq("class_i:binding_groove", scope="class_ii")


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


def test_catalog_align_all_supports_class_i_and_class_ii_scopes():
    cat = _mini_catalog()

    df_c1 = cat.align_all(mode="groove", scope="class_i")
    assert list(df_c1["allele"]) == ["HLA-A*02:01"]
    row_c1 = df_c1.iloc[0]
    assert len(row_c1["pocket_aligned"]) == 34
    assert len(row_c1["groove_core_aligned"]) == 69
    assert len(row_c1["binding_groove_aligned"]) == 84
    assert len(row_c1["groove_surface_aligned"]) == 97
    assert len(row_c1["groove_aligned"]) == 196
    assert row_c1["pocket_aligned"] == cat.pseudoseq("HLA-A*02:01", "netmhcpan")

    df_c2 = cat.align_all(mode="groove", scope="class_ii", class_ii_pairs=["HLA-DQA1*05:01/DQB1*02:01"])
    assert set(df_c2["mhc_class"]) == {"II"}
    assert "HLA-DQA1*05:01/HLA-DQB1*02:01" in set(df_c2["allele"])
    for row in df_c2.to_dict("records"):
        assert len(row["pocket_aligned"]) == 34
        assert len(row["groove_core_aligned"]) == 65
        assert len(row["binding_groove_aligned"]) == 77
        assert len(row["groove_surface_aligned"]) == 90
        assert len(row["groove_aligned"]) == 185

    with pytest.raises(ValueError, match="only supported when mode='groove'"):
        list(cat.iter_aligned(mode="chain", scope="class_i"))
    with pytest.raises(ValueError, match="conflicts with mhc_class"):
        list(cat.iter_aligned(mode="groove", scope="class_i", mhc_class="II"))


def test_cli_pseudoseq_and_scoped_align(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    from mhcseqs.__main__ import main

    cat = _mini_catalog()
    _write_mini_catalog_csv(tmp_path, cat)

    # --list
    main(["pseudoseq", "--list", "--scope", "pan_class", "--format", "json"])
    listed = json.loads(capsys.readouterr().out)
    assert [item["id"] for item in listed] == ["pocket", "groove_core", "binding_groove", "groove_surface", "groove"]
    assert [item["length"] for item in listed] == [46, 72, 87, 100, 201]

    # --info
    main(["pseudoseq", "--info", "class_ii:pocket", "--format", "json"])
    info = json.loads(capsys.readouterr().out)
    assert info["id"] == "class_ii:pocket" and info["length"] == 34 and len(info["positions"]) == 34

    # Single and batch allele extraction
    main(["pseudoseq", "HLA-A*02:01", "--name", "netmhcpan", "--output-dir", str(tmp_path)])
    assert capsys.readouterr().out.strip() == "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"

    main(
        [
            "pseudoseq",
            "HLA-A*02:01",
            "HLA-DRA*01:01/DRB1*04:01",
            "--name",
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

    # Scoped mhcseqs align --mode groove --scope class_ii
    main(
        [
            "align",
            "--mode",
            "groove",
            "--scope",
            "class_ii",
            "--output-dir",
            str(tmp_path),
            "--format",
            "fasta",
            "--column",
            "binding_groove_aligned",
        ]
    )
    fasta = capsys.readouterr().out
    seq_lines = [line.strip() for line in fasta.splitlines() if line and not line.startswith(">")]
    assert seq_lines and all(len(s) == 77 for s in seq_lines)
