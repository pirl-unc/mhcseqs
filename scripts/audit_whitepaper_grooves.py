"""Reproduce the whitepaper's pan-class alignment audit from a full catalog CSV."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from mhcseqs.datafiles import open_text_file
from mhcseqs.imgt import IMGT_PAN_CLASS_GROOVE_SLOTS, align_groove_to_imgt

EXAMPLES = ("Q31365", "Q2QB90", "CHICKEN08567", "HLA24674", "HLA00662", "HLA00664", "B2CC08")


def audit(path: Path) -> dict:
    slots = IMGT_PAN_CLASS_GROOVE_SLOTS
    counts = Counter()
    species = set()
    categories = Counter()
    catalog_categories = Counter()
    occupancy = defaultdict(Counter)
    examples = {}
    with open_text_file(path) as handle:
        for row in csv.DictReader(handle):
            if row["chain"] != "B2M":
                catalog_categories[row["species_category"]] += 1
            if row["groove_status"] != "ok":
                continue
            group = f"{row['mhc_class']} {row['chain']}"
            counts[group] += 1
            species.add(row["species"])
            categories[row["species_category"]] += 1
            aligned = align_groove_to_imgt(row).pan_class_fixed_seq
            if len(aligned) != len(slots):
                raise ValueError(f"Unexpected frame length for {row['two_field_allele']}")
            occupancy[group].update(i for i, residue in enumerate(aligned) if residue not in "-X")
            accession = row["source_id"]
            if accession in EXAMPLES:
                examples[accession] = {"allele": row["two_field_allele"], "class_chain": group, "alignment": aligned}
    if set(examples) != set(EXAMPLES):
        raise ValueError("The input catalog is missing a whitepaper example")
    return {
        "rows_by_chain": dict(counts),
        "distinct_species_labels": len(species),
        "non_b2m_rows_by_species_category": dict(sorted(catalog_categories.items())),
        "rows_by_species_category": dict(sorted(categories.items())),
        "slots": [f"{half}:{column}" for half, column in slots],
        "occupied_rows_per_slot": {group: [values[i] for i in range(len(slots))] for group, values in occupancy.items()},
        "examples": {key: examples[key] for key in EXAMPLES},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path, help="v2.41.0 mhc-full-seqs.csv or its .gz archive")
    print(json.dumps(audit(parser.parse_args().catalog), indent=2))
