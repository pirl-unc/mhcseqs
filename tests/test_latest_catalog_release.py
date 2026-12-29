import pytest

from scripts.latest_catalog_release import CATALOG_ASSETS, latest_catalog_tag


def catalog_release(tag):
    return {
        "tag_name": tag,
        "draft": False,
        "prerelease": False,
        "assets": [{"name": name, "state": "uploaded", "size": 123} for name in sorted(CATALOG_ASSETS)],
    }


def test_old_version_published_last_does_not_roll_back_latest():
    # #303. Newest publication first, with the highest version on a later page.
    pages = [[catalog_release("v2.64.1")], [catalog_release("v2.66.0"), catalog_release("v2.65.0")]]
    for tag in ("v2.64.1", "v2.65.0", "v2.66.0"):
        assert latest_catalog_tag(pages, tag) == "v2.66.0"


def test_latest_requires_complete_stable_catalog_and_numeric_order():
    partial = catalog_release("v2.11.0")
    partial["assets"][0]["state"] = "starter"
    releases = [
        catalog_release("v2.9.9"),
        catalog_release("v2.10.0"),
        partial,
        dict(catalog_release("v2.12.0"), draft=True),
        dict(catalog_release("v2.13.0"), prerelease=True),
        catalog_release("v3.0.0rc1"),
        catalog_release("data-v9.0.0"),
    ]
    assert latest_catalog_tag([releases], "v2.9.9") == "v2.10.0"
    with pytest.raises(ValueError, match="v2.11.0"):
        latest_catalog_tag([releases], "v2.11.0")
