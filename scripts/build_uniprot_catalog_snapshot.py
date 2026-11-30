"""Build the offline accession-status snapshot from a released raw or full catalog."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import tempfile
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

from mhcseqs.datafiles import open_text_file


def fetch_records(database, identifiers, key, release):
    """Return records only when each requested identifier resolves in the pinned release."""
    records = {}
    ordered = sorted(identifiers)
    for offset in range(0, len(ordered), 70):
        batch = ordered[offset : offset + 70]
        field = "upi" if database == "uniparc" else "accession"
        query = " OR ".join(f"{field}:{identifier}" for identifier in batch)
        fields = "upi,sequence" if database == "uniparc" else "accession,sequence"
        params = urlencode({"query": query, "size": 500, "format": "json", "fields": fields})
        with urlopen(f"https://rest.uniprot.org/{database}/search?{params}", timeout=90) as response:
            if response.headers.get("x-uniprot-release") != release:
                raise ValueError(f"The {database} server is no longer on release {release}")
            page = {row[key]: row for row in json.load(response)["results"]}
        if set(page) != set(batch):
            raise ValueError(f"Incomplete {database} response for {set(batch) ^ set(page)}")
        records.update(page)
    return records


def digest(record):
    return hashlib.sha256(record["sequence"]["value"].encode("ascii")).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path)
    parser.add_argument("release")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with open_text_file(args.catalog) as handle:
        accessions = {r["source_id"] for r in csv.DictReader(handle) if r["source"] == "uniprot"}
    records = fetch_records("uniprotkb", accessions, "primaryAccession", args.release)
    inactive = [row for row in records.values() if row["entryType"] == "Inactive"]
    archive = fetch_records("uniparc", {r["extraAttributes"]["uniParcId"] for r in inactive}, "uniParcId", args.release)
    successors = fetch_records(
        "uniprotkb", {a for r in inactive for a in r["inactiveReason"].get("mergeDemergeTo", [])}, "primaryAccession", args.release
    )
    with tempfile.TemporaryDirectory(dir=args.output.parent) as directory:
        staged = Path(directory) / args.output.name
        with open_text_file(staged, "w", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["accession", "status", "uniparc", "successor", "sequence_sha256", "successor_sha256"])
            for accession, row in sorted(records.items()):
                reason = row.get("inactiveReason")
                if reason is None:
                    writer.writerow([accession, "active", "", "", digest(row), ""])
                    continue
                target = reason.get("mergeDemergeTo", [])
                status = reason["inactiveReasonType"].lower()
                if status not in {"deleted", "merged"} or len(target) != int(status == "merged"):
                    raise ValueError(f"Review unsupported accession transition for {accession}: {reason}")
                upi = row["extraAttributes"]["uniParcId"]
                successor = target[0] if target else ""
                writer.writerow([accession, status, upi, successor, digest(archive[upi]), digest(successors[successor]) if successor else ""])
        staged.replace(args.output)


if __name__ == "__main__":
    main()
