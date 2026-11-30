"""Rebuild and verify the frozen signal-peptide benchmark from its r3 source bundle."""

from __future__ import annotations

import argparse
import csv
import shutil
from itertools import zip_longest
from pathlib import Path
from tempfile import TemporaryDirectory

from mhcseqs.datafiles import open_text_file
from mhcseqs.mhc_protein_dataset import install_mhc_protein_source_bundle
from scripts import enrich_sp_ground_truth as enrich
from scripts import fetch_sp_ground_truth as fetch
from scripts.sp_corpus_artifacts import load_corpus_artifact, load_deleted_artifact, taxonomy_by_id, validate_artifact_bundle
from scripts.sp_ground_truth_eligibility import load_benchmark_label_curation

VERSION = "uniprot-2026_03-r3"
COHORT = fetch.ROOT / "data" / "sp_benchmark_cohort_2026_03_r3.csv.gz"
TABLES = (fetch.OUTPUT, fetch.UNLABELLED_OUTPUT, enrich.GT_ENRICHED_CSV, enrich.NEGATIVE_CONTROL_CSV)


def read_cohort() -> dict[str, set[str]]:
    populations = {"labelled": set(), "unlabelled": set()}
    with open_text_file(COHORT) as handle:
        for row in csv.DictReader(handle):
            accession = row["accession"]
            if not accession or any(accession in members for members in populations.values()):
                raise ValueError(f"Missing or repeated cohort accession {accession!r}")
            populations[row["population"]].add(accession)
    return populations


def select_members(rows: list[dict[str, str]], members: set[str], population: str) -> list[dict[str, str]]:
    selected = [row for row in rows if row["accession"] in members]
    missing = members.difference(row["accession"] for row in selected)
    if missing:
        raise ValueError(f"{population} lost {len(missing)} frozen members: {', '.join(sorted(missing)[:10])}")
    return selected


def verify_table(expected: Path, actual: Path) -> None:
    """Compare schema, row order and every value, independent of gzip headers."""
    with open_text_file(expected, newline="") as left, open_text_file(actual, newline="") as right:
        for number, (a, b) in enumerate(zip_longest(csv.reader(left), csv.reader(right)), 1):
            if a == b:
                continue
            pairs = zip_longest(a or [], b or [])
            for column, (before, after) in enumerate(pairs, 1):
                if before != after:
                    break
            else:
                column, before, after = 1, a, b
            raise ValueError(f"{expected.name} differs at CSV row {number}, column {column}: expected {str(before)[:60]!r}, got {str(after)[:60]!r}")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, help="Source bundle installation cache. A verified cache works offline.")
    parser.add_argument("--output-dir", type=Path, help="Keep a copy of all four regenerated tables after verification.")
    args = parser.parse_args(argv)
    bundle = install_mhc_protein_source_bundle(VERSION, data_dir=args.data_dir)
    validate_artifact_bundle(bundle.root)
    sources = load_corpus_artifact(bundle.root) + load_deleted_artifact(bundle.root)
    labelled, unlabelled, _ = fetch.derive_corpus_rows(sources, taxonomy_by_id(bundle.root), load_benchmark_label_curation(bundle.label_curation))
    cohort = read_cohort()
    with TemporaryDirectory() as temporary:
        paths = [Path(temporary) / table.name for table in TABLES]
        raw, inference, enriched, controls = paths
        fetch.write_ground_truth(raw, select_members(labelled, cohort["labelled"], "labelled"))
        fetch.write_unlabelled(inference, select_members(unlabelled, cohort["unlabelled"], "unlabelled"))
        enrich.main(
            [
                "--data-dir",
                str(bundle.root),
                "--label-curation",
                str(bundle.label_curation),
                "--raw",
                str(raw),
                "--output",
                str(enriched),
                "--controls",
                str(controls),
            ]
        )
        for expected, actual in zip(TABLES, paths):
            verify_table(expected, actual)
            print(f"Verified {expected.name}")
        if args.output_dir:
            args.output_dir.mkdir(parents=True, exist_ok=True)
            for path in paths:
                shutil.copyfile(path, args.output_dir / path.name)


if __name__ == "__main__":
    main()
