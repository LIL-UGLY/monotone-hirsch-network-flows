from pathlib import Path
from subprocess import check_output
import sys
here=Path(__file__).resolve().parent
for programs,log in [(('full_pairs',),'full.txt'),(('check',),'expected.txt'),(('width','paired','tight'),'more.txt'),
                     (('mask','stress','nested'),'masks.txt')]:
    lines=[]
    for name in programs:
        lines.extend(check_output([sys.executable,'-B',name+'.py'],cwd=here,text=True).splitlines())
    if lines!=(here/log).read_text(encoding='utf-8-sig').splitlines():
        raise RuntimeError((log,lines))
    print('OK',log,flush=True)
grouped=check_output([sys.executable,'-B','-c','import paired; paired.run(True)'],cwd=here,text=True)
if grouped.splitlines()!=(here/'grouped.txt').read_text(encoding='utf-8-sig').splitlines():
    raise RuntimeError(grouped)
print('OK grouped.txt',flush=True)



