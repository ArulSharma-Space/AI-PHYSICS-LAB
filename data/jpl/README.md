# NASA/JPL three-body periodic-orbit data (reference data, not ours)

Downloaded on 2026-12-30 from the NASA/JPL Solar System Dynamics **Three-Body Periodic Orbits API**
(https://ssd-api.jpl.nasa.gov/doc/periodic_orbits.html) by `scripts/fetch_jpl.py`.

* `MANIFEST.json` records, for every file, the exact request URL, the retrieval time (UTC), the size in bytes
  and the SHA-256 hash of the bytes as received.  Re-running `python3 -I scripts/fetch_jpl.py` downloads the
  same requests again (JPL may have updated the data since; compare the hashes).
* `<system>_system.json`: mass ratio, length and time units, Lagrange points, as served by JPL.
* Family files: Earth-Moon Lyapunov L1/L2/L3, Earth-Moon halo L1 northern and L2 southern, Sun-Earth
  Lyapunov L1/L2.  Each row is (x, y, z, vx, vy, vz, Jacobi constant, period, stability) in JPL's
  nondimensional units.

The files are kept unmodified so that every comparison in `experiments/` can be repeated offline.  They are
JPL's data, included for reproducibility with attribution; see JPL's site for its terms of use.  The API does
not serve the Sun-Jupiter system, so the Sun-Jupiter experiments (E06, E07) are compared with papers instead.
