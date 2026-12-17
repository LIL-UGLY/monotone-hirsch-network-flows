"""Reproduce the four experiment suites without modifying the supplied data."""
from pathlib import Path
from hashlib import sha256
import subprocess,sys
root=Path(__file__).resolve().parent
if not __debug__:
    raise ValueError('enable assertions')
for line in (root/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines():
    key,path=line.split(maxsplit=1)
    target=(root/path).resolve()
    if not target.is_relative_to(root) or sha256(target.read_bytes()).hexdigest()!=key:
        raise ValueError(path)
print('PASS manifest',flush=True)
sup=root/'supplement'
actual=subprocess.check_output([sys.executable,'-B','bridge.py'],cwd=sup,text=True)
if actual.splitlines()!=(sup/'bridge.txt').read_text(encoding='utf-8-sig').splitlines():
    raise AssertionError(actual)
print(actual,flush=True)
for prog in ['network/verify.py','transport/cover/verify.py','transport/replay.py']:
    f=sup/prog
    subprocess.run([sys.executable,'-B',f.name],cwd=f.parent,check=True)
    print('PASS',prog,flush=True)
