"""Small helpers shared by the experiment drivers: output folders, environment record, JSON."""
import json
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)


def out_dir(name):
    d = os.path.join(ROOT, "experiments", name)
    os.makedirs(d, exist_ok=True)
    return d


def write_environment(d, argv):
    import numpy, scipy, mpmath
    lines = [
        f"date_utc: {datetime.now(timezone.utc).isoformat(timespec='seconds')}",
        f"python: {sys.version.split()[0]}",
        f"numpy: {numpy.__version__}", f"scipy: {scipy.__version__}", f"mpmath: {mpmath.__version__}",
    ]
    try:
        import sympy
        lines.append(f"sympy: {sympy.__version__}")
    except ImportError:
        pass
    try:
        import matplotlib
        lines.append(f"matplotlib: {matplotlib.__version__}")
    except ImportError:
        pass
    lines.append(f"platform: {platform.platform()}")
    lines.append(f"cpus: {os.cpu_count()}")
    try:
        commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True,
                                text=True).stdout.strip()
        lines.append(f"git_commit_before_run: {commit}")
    except Exception:
        pass
    with open(os.path.join(d, "environment.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    with open(os.path.join(d, "command.txt"), "w") as fh:
        fh.write("python3 -I " + " ".join(os.path.relpath(a, ROOT) if os.path.exists(a) else a for a in argv) + "\n")


def dump(d, name, obj):
    with open(os.path.join(d, name), "w") as fh:
        json.dump(obj, fh, indent=1, sort_keys=False, default=float)


def load_jpl(name):
    with open(os.path.join(ROOT, "data", "jpl", name)) as fh:
        return json.load(fh)
