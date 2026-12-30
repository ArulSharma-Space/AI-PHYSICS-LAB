"""Download reference data from the NASA/JPL Three-Body Periodic Orbits API
(https://ssd-api.jpl.nasa.gov/doc/periodic_orbits.html) into data/jpl/.

The JPL data are used ONLY as an independent comparison for our own computations (E01, E04, E05);
no result in this lab is copied from them.  Each file is stored unchanged, with the query URL and
retrieval time recorded in data/jpl/MANIFEST.json together with its sha256.

Usage:  python3 scripts/fetch_jpl.py
"""
import hashlib
import json
import os
import time
import urllib.request
from datetime import datetime, timezone

API = "https://ssd-api.jpl.nasa.gov/periodic_orbits.api"
OUT = os.path.join(os.path.dirname(__file__), "..", "data", "jpl")
SYSTEMS = ["earth-moon", "sun-earth", "sun-mars", "mars-phobos", "jupiter-europa",
           "saturn-enceladus", "saturn-titan"]
FAMILIES = [  # (system, family, libr, branch)
    ("earth-moon", "lyapunov", 1, None),
    ("earth-moon", "lyapunov", 2, None),
    ("earth-moon", "lyapunov", 3, None),
    ("earth-moon", "halo", 1, "N"),
    ("earth-moon", "halo", 2, "S"),
    ("sun-earth", "lyapunov", 1, None),
    ("sun-earth", "lyapunov", 2, None),
]


def get(url):
    with urllib.request.urlopen(url, timeout=120) as r:
        return r.read()


def main():
    os.makedirs(OUT, exist_ok=True)
    manifest = {}
    jobs = [(f"{s}_system.json", f"{API}?sys={s}&family=lyapunov&libr=1&jacobimin=10") for s in SYSTEMS]
    for s, fam, libr, br in FAMILIES:
        name = f"{s}_{fam}_L{libr}" + (f"_{br}" if br else "") + ".json"
        url = f"{API}?sys={s}&family={fam}&libr={libr}" + (f"&branch={br}" if br else "")
        jobs.append((name, url))
    for name, url in jobs:
        raw = get(url)
        json.loads(raw)  # must parse
        with open(os.path.join(OUT, name), "wb") as fh:
            fh.write(raw)
        manifest[name] = {"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                          "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
        print(name, len(raw))
        time.sleep(1.0)
    with open(os.path.join(OUT, "MANIFEST.json"), "w") as fh:
        json.dump(manifest, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
