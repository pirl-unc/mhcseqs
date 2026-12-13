"""Gates keeping runtime data files inside the installed package.

The learned signal-peptide models used to live in a sibling ``data/`` directory
outside ``mhcseqs/``. Editable installs and repo checkouts found them, so tests
and CI passed, but wheels shipped without them and every installed user silently
fell back to no model at all.

Every loader for these files fails soft -- ``{}`` for the models, ``[]`` for the
GenBank SahaI references -- so a file missing from the wheel produces degraded
output rather than an error. The gate therefore has to run in both directions:
every declared entry must exist, and every shipped data file must be declared.
"""

import csv
import json
import tomllib
from pathlib import Path

import pytest

import mhcseqs
from mhcseqs.b2m import B2M_CSV_PATH, load_b2m_table
from mhcseqs.coreceptors import CORECEPTOR_CSV_PATH, load_coreceptor_table
from mhcseqs.domain_grammar import SP_BOUNDARY_MODEL_PATH, SP_SEQUENCE_CUE_MODEL_PATH
from mhcseqs.domain_parsing import load_sp_boundary_model, load_sp_sequence_cue_model
from mhcseqs.imgt import (
    IMGT_CLASS_I_PROFILE_PATH,
    IMGT_CLASS_II_PROFILE_PATH,
    load_class_i_profile,
    load_class_ii_profile,
)
from mhcseqs.imgt_c_domain import IMGT_C_DOMAIN_PROFILE_PATH, load_c_domain_profile
from mhcseqs.pipeline import (
    CURATED_GENBANK_CSV,
    CURATED_UNIPROT_ALLELES_CSV,
    GENBANK_SAHA_CSV,
    load_curated_genbank_references,
    load_curated_uniprot_allele_map,
    load_genbank_saha_references,
)

PACKAGE_DIR = Path(mhcseqs.__file__).resolve().parent
PYPROJECT = PACKAGE_DIR.parent / "pyproject.toml"

# Files mhcseqs opens at runtime, each behind a fail-soft loader.
RUNTIME_DATA_PATHS = (
    B2M_CSV_PATH,
    CORECEPTOR_CSV_PATH,
    SP_BOUNDARY_MODEL_PATH,
    SP_SEQUENCE_CUE_MODEL_PATH,
    IMGT_CLASS_I_PROFILE_PATH,
    IMGT_CLASS_II_PROFILE_PATH,
    IMGT_C_DOMAIN_PROFILE_PATH,
    GENBANK_SAHA_CSV,
    CURATED_GENBANK_CSV,
    CURATED_UNIPROT_ALLELES_CSV,
)


def _package_data_entries() -> set[str]:
    """Read the declared package-data filenames, or skip if unreadable here."""
    if not PYPROJECT.exists():
        pytest.skip("pyproject.toml is not available next to an installed package")
    with PYPROJECT.open("rb") as handle:
        config = tomllib.load(handle)
    return set(config["tool"]["setuptools"]["package-data"]["mhcseqs"])


def _shipped_data_files() -> set[str]:
    """Every non-Python file directly inside the package directory."""
    return {p.name for p in PACKAGE_DIR.iterdir() if p.is_file() and p.suffix not in {".py", ".pyc", ".typed"}}


def test_runtime_data_files_exist_and_are_non_empty():
    for path in RUNTIME_DATA_PATHS:
        assert path.exists() and path.stat().st_size > 0, f"{path.name} is missing or empty"


def test_every_package_data_entry_exists():
    for name in _package_data_entries():
        assert (PACKAGE_DIR / name).exists(), f"package-data lists {name}, which is not in mhcseqs/"


def test_every_shipped_data_file_is_declared():
    """The direction that matters: an undeclared file is silently absent from wheels."""
    undeclared = _shipped_data_files() - _package_data_entries()
    assert not undeclared, f"data files in mhcseqs/ missing from [tool.setuptools.package-data]: {sorted(undeclared)}"


def test_runtime_data_files_are_declared():
    declared = _package_data_entries()
    for path in RUNTIME_DATA_PATHS:
        assert path.name in declared, f"{path.name} is read at runtime but not declared as package-data"


def test_fail_soft_loaders_actually_loaded_something():
    """Each loader swallows a missing file, so assert on loaded content, not existence."""
    assert load_b2m_table(), "B2M reference table did not load"
    assert load_coreceptor_table(), "Coreceptor reference table did not load"
    assert load_sp_boundary_model().get("groups"), "SP boundary model did not load; scoring would degrade to 0.0"
    assert load_sp_sequence_cue_model(), "SP sequence-cue model did not load; cue scores would degrade to 0.0"
    assert load_genbank_saha_references(), "GenBank SahaI references did not load; devil alleles would be dropped"
    assert load_curated_genbank_references(), "Curated GenBank references did not load; non-IPD SLA alleles would be dropped"
    assert load_curated_uniprot_allele_map(), "Curated UniProt allele map did not load; named non-IPD alleles would be dropped"
    profile = load_class_i_profile()
    assert profile.get("domains", {}).get("G-ALPHA1") and profile.get("domains", {}).get("G-ALPHA2"), "IMGT Class I profile did not load"
    c2_profile = load_class_ii_profile()
    assert c2_profile.get("domains", {}).get("G-ALPHA") and c2_profile.get("domains", {}).get("G-BETA"), "IMGT Class II profile did not load"
    c_dom_profile = load_c_domain_profile()
    assert set(c_dom_profile.get("domains", {})) == {"C-ALPHA3", "B2M", "C-ALPHA2", "C-BETA2"}, "IMGT C-DOMAIN profile did not load"


def test_shipped_data_files_are_parseable():
    """A truncated or corrupt file passes an existence check but breaks fail-soft loaders."""
    from mhcseqs.datafiles import open_text_file, validate_csv_header

    for name in sorted(_shipped_data_files()):
        path = PACKAGE_DIR / name
        suffixes = path.suffixes
        if path.suffix == ".json" or suffixes[-2:] == [".json", ".gz"]:
            with open_text_file(path, "r", encoding="utf-8") as handle:
                assert json.load(handle), f"{name} parsed as empty JSON"
        elif path.suffix == ".csv" or suffixes[-2:] == [".csv", ".gz"]:
            with open_text_file(path, "r", encoding="utf-8", newline="") as handle:
                reader = csv.reader(handle)
                header = next(reader, None)
                col_map = validate_csv_header(header, path=path)
                expected_cols = len(col_map)
                for row_num, row in enumerate(reader, start=2):
                    assert len(row) == expected_cols, f"{name}:{row_num} has {len(row)} columns, expected {expected_cols}"
