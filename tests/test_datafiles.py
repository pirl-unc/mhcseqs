"""Tests for the cached-data inventory/clear helpers behind `mhcseqs data`."""

import pytest

import mhcseqs
from mhcseqs.datafiles import BUILT_FILES, DATA_DIR_ENV_VAR, clear, fasta_dir, inventory, resolve_data_dir
from mhcseqs.download import SOURCES
from mhcseqs.mhc_protein_dataset import mhc_protein_dataset_paths


def _populate(data_dir):
    """Create stub source FASTAs and built CSVs under *data_dir*."""
    fdir = fasta_dir(data_dir)
    fdir.mkdir(parents=True, exist_ok=True)
    for info in SOURCES.values():
        (fdir / info["filename"]).write_text(">x\nACDEFG\n")
    for name in BUILT_FILES:
        (data_dir / name).write_text("col\nval\n")


def test_inventory_empty(tmp_path):
    items = inventory(tmp_path)
    assert len(items) == len(SOURCES) + len(BUILT_FILES)
    assert all(not it.exists for it in items)
    assert sum(it.kind == "source" for it in items) == len(SOURCES)
    assert sum(it.kind == "built" for it in items) == len(BUILT_FILES)


def test_inventory_reports_present_files(tmp_path):
    _populate(tmp_path)
    by_kind = {"source": [], "built": []}
    for it in inventory(tmp_path):
        by_kind[it.kind].append(it)
        assert it.exists and it.size > 0 and it.mtime > 0
    # sources carry their upstream URL; built artifacts don't
    assert all(it.url for it in by_kind["source"])
    assert all(it.url == "" for it in by_kind["built"])


def test_clear_sources_only_keeps_built(tmp_path):
    _populate(tmp_path)
    removed = clear(tmp_path)  # default: sources only
    assert len(removed) == len(SOURCES)
    remaining = {it.path.name for it in inventory(tmp_path) if it.exists}
    assert remaining == set(BUILT_FILES)


def test_clear_built_only(tmp_path):
    _populate(tmp_path)
    removed = clear(tmp_path, sources=False, built=True)
    assert len(removed) == len(BUILT_FILES)
    remaining = {it.path.name for it in inventory(tmp_path) if it.exists}
    assert remaining == {info["filename"] for info in SOURCES.values()}


def test_clear_single_source(tmp_path):
    _populate(tmp_path)
    key = next(iter(SOURCES))
    removed = clear(tmp_path, source_keys=[key])
    assert removed == [fasta_dir(tmp_path) / SOURCES[key]["filename"]]
    # the other source FASTA survives
    others = [k for k in SOURCES if k != key]
    survivor = fasta_dir(tmp_path) / SOURCES[others[0]]["filename"]
    assert survivor.exists()


def test_clear_everything(tmp_path):
    _populate(tmp_path)
    removed = clear(tmp_path, sources=True, built=True)
    assert len(removed) == len(SOURCES) + len(BUILT_FILES)
    assert not any(it.exists for it in inventory(tmp_path))


def test_clear_nothing_present(tmp_path):
    assert clear(tmp_path, sources=True, built=True) == []


def test_resolve_data_dir_prefers_explicit_directory(monkeypatch, tmp_path):
    monkeypatch.setenv(DATA_DIR_ENV_VAR, str(tmp_path / "from-env"))
    assert resolve_data_dir(tmp_path / "explicit") == tmp_path / "explicit"
    assert resolve_data_dir(str(tmp_path / "explicit")) == tmp_path / "explicit"


def test_resolve_data_dir_uses_environment(monkeypatch, tmp_path):
    monkeypatch.setenv(DATA_DIR_ENV_VAR, str(tmp_path))
    assert resolve_data_dir() == tmp_path


@pytest.mark.parametrize("env_value", [None, ""])
def test_resolve_data_dir_defaults_to_user_cache_without_creating_it(monkeypatch, tmp_path, env_value):
    import datacache

    if env_value is None:
        monkeypatch.delenv(DATA_DIR_ENV_VAR, raising=False)
    else:
        monkeypatch.setenv(DATA_DIR_ENV_VAR, env_value)
    monkeypatch.delenv("OPENVAX_DATA_CACHE", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    platform_cache_attr = "platform_cache_dir" if hasattr(datacache.common, "platform_cache_dir") else "_platform_cache_dir"
    monkeypatch.setattr(datacache.common, platform_cache_attr, lambda name: str(tmp_path / "platform" / name))

    # Empty legacy -> uses shared OpenVax platform cache without creating it
    assert resolve_data_dir() == tmp_path / "platform" / "openvax" / "mhcseqs"
    assert not (tmp_path / "platform").exists()
    assert not (tmp_path / ".cache").exists()

    # Populated legacy ~/.cache/mhcseqs stays put without re-downloading
    legacy = tmp_path / ".cache" / "mhcseqs"
    legacy.mkdir(parents=True)
    (legacy / "mhc-full-seqs.csv").write_text("allele\n")
    assert resolve_data_dir() == legacy

    # OPENVAX_DATA_CACHE overrides platform and legacy
    shared = tmp_path / "shared"
    monkeypatch.setenv("OPENVAX_DATA_CACHE", str(shared))
    assert resolve_data_dir() == shared / "mhcseqs"


def test_built_csvs_and_versioned_datasets_share_one_data_dir(monkeypatch, tmp_path):
    monkeypatch.setenv(DATA_DIR_ENV_VAR, str(tmp_path))
    assert mhcseqs.default_data_dir() == str(tmp_path)
    assert mhc_protein_dataset_paths().records.is_relative_to(tmp_path / "datasets")


def test_open_text_file_roundtrips_plain_and_deterministic_gzip(tmp_path):
    """Issue #189: open_text_file handles plain and .gz files with deterministic mtime=0 writes."""
    from mhcseqs.datafiles import open_text_file

    plain = tmp_path / "sample.csv"
    with open_text_file(plain, "w", newline="") as handle:
        handle.write("a,b\n1,2\n")
    with open_text_file(plain, "r") as handle:
        assert handle.read() == "a,b\n1,2\n"

    gz1 = tmp_path / "sample1.csv.gz"
    gz2 = tmp_path / "sample2.csv.gz"
    for p in (gz1, gz2):
        with open_text_file(p, "w", newline="") as handle:
            handle.write("a,b\n1,2\n")
    with open_text_file(gz1, "r") as handle:
        assert handle.read() == "a,b\n1,2\n"
    assert gz1.read_bytes() == gz2.read_bytes()


def test_padded_group_alias_is_a_fallback_and_preserves_exact_matches():
    from mhcseqs.catalog import AlleleCatalog
    from mhcseqs.datafiles import build_ranked_query_candidates, match_allele_row

    exact, fallback = build_ranked_query_candidates("Mamu-B*017")
    assert "mamu-b*017:01" in fallback
    assert "mamu-b*017:01" not in exact
    assert match_allele_row({"two_field_allele": "Mamu-B*017:01"}, "Mamu-B*017")
    catalog = AlleleCatalog.from_rows([{"two_field_allele": name} for name in ("Mamu-B*017:01", "Mamu-B*017", "Mamu-B*017:02")])
    assert [entry.allele for entry in catalog.get_all("Mamu-B*017")] == ["Mamu-B*017"]
    assert [entry.allele for entry in catalog.get_all("Mamu-B*017:02")] == ["Mamu-B*017:02"]


def test_padded_groups_never_guess_a_subtype_or_follow_a_different_lineage():
    from mhcseqs.catalog import AlleleCatalog

    # The historical alias B*20 was reassigned to a different lineage.
    names = ("Mamu-B*068:06", "Mamu-B*007:01", "Mafa-B*017:01", "Mamu-B*017:01")
    catalog = AlleleCatalog.from_rows([{"two_field_allele": name} for name in names])
    assert [entry.allele for entry in catalog.get_all("Mamu-B*20")] == ["Mamu-B*068:06"]
    for query in ("Mamu-B*020", "Mamu-B*007", "Mafa-B*017", "Mamu-B*017N", "Mamu-B*017:02"):
        assert catalog.get(query) is None, query


def test_ranked_query_candidates_prevent_genus_shadowing_and_expand_tilde(tmp_path, monkeypatch):
    """Issue #283: exact species rows beat genus-parent bridges; find_csv expands '~'; match_allele_row matches H2 aliases."""
    from mhcseqs.catalog import AlleleCatalog
    from mhcseqs.datafiles import build_ranked_query_candidates, find_csv, match_allele_row

    # 1. Exact Bubu-DQA*22:02:02 must not be shadowed by an earlier BoLA-DQA*22:02:02 row
    exact, fallback = build_ranked_query_candidates("Bubu-DQA*22:02:02")
    assert "bubu-dqa*22:02" in exact
    assert "bola-dqa*22:02" in fallback
    assert "bola-dqa*22:02" not in exact

    cat = AlleleCatalog.from_rows(
        [
            {"two_field_allele": "BoLA-DQA*22:02", "species": "Bos sp.", "mhc_class": "II", "chain": "alpha", "sequence": "A" * 100},
            {"two_field_allele": "Bubu-DQA*22:02", "species": "Bubalus bubalis", "mhc_class": "II", "chain": "alpha", "sequence": "B" * 100},
        ]
    )
    hit = cat.get("Bubu-DQA*22:02:02")
    assert hit is not None and hit.two_field_allele == "Bubu-DQA*22:02"

    # Genus fallback still works when exact species row is absent
    cat_bola_only = AlleleCatalog.from_rows(
        [{"two_field_allele": "BoLA-1*007:01", "species": "Bos sp.", "mhc_class": "I", "chain": "alpha", "sequence": "A" * 100}]
    )
    bola_hit = cat_bola_only.get("Bota-1*007:01")
    assert bola_hit is not None and bola_hit.two_field_allele == "BoLA-1*007:01"

    # 2. find_csv expands '~' in both search_dir and data_dir
    monkeypatch.setenv("HOME", str(tmp_path))
    sub = tmp_path / "mhc_tilde"
    sub.mkdir()
    csv_file = sub / "mhc-full-seqs.csv"
    csv_file.write_text("two_field_allele\nHLA-A*02:01\n", encoding="utf-8")
    assert find_csv("mhc-full-seqs.csv", search_dir="~/mhc_tilde") == csv_file
    assert find_csv("mhc-full-seqs.csv", data_dir="~/mhc_tilde") == csv_file

    # 3. match_allele_row matches H2-Ab*b against H2-Ab1*b and class-qualified AccessionedAllele
    assert match_allele_row({"two_field_allele": "H2-Ab1*b"}, "H2-Ab*b")
    assert match_allele_row({"two_field_allele": "Saha-classI*uniprot:G3V1L5"}, "Saha-uniprot:G3V1L5")
