"""Verify the archive and reproduce the numerical examples without writing files."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def check_manifest():
    manifest = ROOT / "SHA256.txt"
    if not manifest.exists():
        raise FileNotFoundError(manifest)
    entries = manifest.read_text(encoding="utf-8-sig").splitlines()
    if not entries:
        raise ValueError("Empty manifest")
    for line in entries:
        digest, name = line.split(maxsplit=1)
        file = (ROOT / name).resolve()
        if not file.is_relative_to(ROOT) or sha256(file.read_bytes()).hexdigest() != digest.lower():
            raise ValueError(f"SHA-256 mismatch for {name}")
    print("PASS manifest", flush=True)


def run(script, log=None):
    path = ROOT / "supplement" / script
    cmd = [sys.executable, "-B", path.name]
    if log is None:
        # These wrappers check the individual logs themselves.
        subprocess.run(cmd, cwd=path.parent, check=True)
    else:
        actual = subprocess.check_output(cmd, cwd=path.parent, encoding="utf-8")
        saved = path.with_name(log).read_text(encoding="utf-8-sig")
        if actual.splitlines() != saved.splitlines():
            raise RuntimeError(f"{script} output differs from {log}\n{actual}")
    print("PASS", script, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    check_manifest()
    run("bridge.py", "bridge.txt")
    run("fixed_star.py", "fixed_star.txt")
    run("network/verify.py")
    run("transport/cover/verify.py")
    run("transport/replay.py")
    run("star/replay.py", "replay.log")
    run("star/independent.py", "independent.log")
    print("PASS all seven suites")
