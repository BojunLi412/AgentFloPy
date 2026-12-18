"""Rebuild tasks/published_models/inputs/_shared/ (the published USGS model folders, not kept in git) from the public
archives, and check every file against drafts/<group>/shared_manifest.json.

    python tasks/published_models/build/fetch_shared.py [--zips DIR] [--check]

--zips DIR   folder that holds (or will hold) the archive zips as <model>/<zip name>, e.g. great_miami/model.zip
             (default: /opt/agentflopy/published_models). A missing zip is downloaded from
             ScienceBase by the `url` of its file entry in build/catalog/<model>_item.json and its size is checked.
--check      only compare the files on disk with the manifest (sha1); write nothing.

Each manifest entry {"path", "zip", "member", "sha1"}: the member is extracted unchanged to inputs/_shared/<path>.
"""
import argparse
import hashlib
import json
import sys
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
ITEM = {"great_miami": "great_miami_item.json", "neversink": "neversink_item.json"}


def fetch(zp: Path) -> None:
    model, name = zp.parent.name, zp.name
    item = json.loads((HERE / "build" / "catalog" / ITEM[model]).read_text())
    f = next(x for x in item["files"] if x["name"] == name)
    zp.parent.mkdir(parents=True, exist_ok=True)
    print(f"downloading {model}/{name} ({f['size'] / 1e6:.1f} MB)")
    urllib.request.urlretrieve(f["url"], zp)
    if zp.stat().st_size != f["size"]:
        raise SystemExit(f"{zp}: {zp.stat().st_size} bytes, the catalog lists {f['size']}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--zips", type=Path, default=Path("/opt/agentflopy/published_models"))
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    bad = n = 0
    zips = {}
    for man in sorted((HERE / "drafts").glob("*/shared_manifest.json")):
        for e in json.loads(man.read_text()):
            out = HERE / "inputs" / "_shared" / e["path"]
            n += 1
            if not a.check:
                zp = a.zips / e["zip"]
                if not zp.exists():
                    fetch(zp)
                zips.setdefault(zp, zipfile.ZipFile(zp))
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_bytes(zips[zp].read(e["member"]))
            if not out.is_file() or hashlib.sha1(out.read_bytes()).hexdigest() != e["sha1"]:
                bad += 1
                print("DIFFERS" if out.is_file() else "MISSING", e["path"])
    print(f"{n} files, {bad} missing or different from the manifest")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
