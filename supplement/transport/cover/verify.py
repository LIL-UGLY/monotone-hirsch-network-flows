"""Replay the three existing checks without writing to the source folders."""
import hashlib
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions")
for line in (root / "SHA256.txt").read_text(encoding="utf-8-sig").splitlines():
    key, name = line.split(maxsplit=1)
    if hashlib.sha256((root / name).read_bytes()).hexdigest() != key.lower():
        raise ValueError(name)
for name in ("cover_paths", "fixed_table", "cover_search"):
    data = subprocess.check_output([sys.executable, "-B", name + ".py"], cwd=root)
    baseline = (root / (name + ".log")).read_bytes()
    encoding = "utf-16" if baseline.startswith(b"\xff\xfe") else "utf-8-sig"
    if data.decode("utf-8").splitlines() != baseline.decode(encoding).splitlines():
        raise RuntimeError(name + " output differs")
    print("PASS", name, flush=True)
subprocess.run([sys.executable, "-B", "check_covers.py"], cwd=root, check=True)
