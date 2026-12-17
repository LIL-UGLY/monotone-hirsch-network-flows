"""Reproduce six logs in an isolated checkout. Python 3.12, no packages."""
from pathlib import Path
import hashlib
import subprocess
import sys

root = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('run with assertions')
if (root/'SHA256.txt').exists():
    for line in (root/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines():
        key, name = line.split(maxsplit=1)
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=key:
            raise ValueError(name)
for src, log in [('blocks.py','blocks.txt'), ('check.py','expected.txt'), ('check_bounds.py','bounds.txt'),
                 ('e_check.py','e.txt'), ('extra/static.py','extra/static.txt'),
                 ('extra/check_trees.py','extra/trees.txt')]:
    path = root/src
    data = subprocess.check_output([sys.executable,'-B',path.name],cwd=path.parent)
    expected = (root/log).read_bytes()
    if data.decode('utf8').splitlines()!=expected.decode('utf-16' if expected.startswith(b'\xff\xfe') else 'utf-8-sig').splitlines():
        print(data.decode('utf8')[-450:])
        raise RuntimeError(src+' differs from '+log)
    print('PASS',src,flush=True)

