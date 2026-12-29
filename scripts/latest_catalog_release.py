"""Choose the default catalog from GitHub's paginated release list."""

import json
import re
import sys

CATALOG_ASSETS = {
    "mhc-full-seqs.csv",
    "mhc-full-seqs.csv.gz",
    "mhc-seqs-raw.csv",
    "mhc-seqs-raw.csv.gz",
    "mhc-merge-report.txt",
    "mhc-validation-report.txt",
    "mhc-catalog-manifest.json",
}


def latest_catalog_tag(pages: list[list[dict]], published_tag: str) -> str:
    """Require this run's complete release and select the highest stable version."""
    versions = {}
    for page in pages:
        for release in page:
            tag = release["tag_name"]
            match = re.fullmatch(r"v([0-9]+)\.([0-9]+)\.([0-9]+)", tag)
            if not match or release["draft"] or release["prerelease"]:
                continue
            uploaded = {a["name"] for a in release["assets"] if a["state"] == "uploaded" and a["size"] > 0}
            if CATALOG_ASSETS <= uploaded:
                versions[tag] = tuple(map(int, match.groups()))
    if published_tag not in versions:
        raise ValueError(f"Expected a published release with all catalog assets for {published_tag}")
    return max(versions, key=versions.__getitem__)


if __name__ == "__main__":
    print(latest_catalog_tag(json.load(sys.stdin), sys.argv[1]))
