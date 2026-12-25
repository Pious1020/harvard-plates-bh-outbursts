"""Get APASS B standards around each target from the public DASCH DR7 catalogue."""
from pathlib import Path
import sys, time, runpy
import requests
ROOT = Path(__file__).resolve().parent
T = runpy.run_path(str(ROOT.parent/'src/targets.py'))['T']
KEYS='V616Mon V404Cyg V1033Sco GUMus V518Per MMVel KVUMa J1727 J1820 QZVul J0637'.split()

def fetch(keys):
    out=ROOT/'standards'
    out.mkdir(exist_ok=True)
    for k in keys:
        f=out/f'{k}.csv'
        if f.exists(): continue
        a,b=T[k][:2]
        for attempt in range(3):
            try:
                r=requests.post('https://api.starglass.cfa.harvard.edu/public/dasch/dr7/querycat',
                    json=dict(ra_deg=a,dec_deg=b,radius_arcsec=600.,refcat='apass'), timeout=25)
                r.raise_for_status()
                data=r.json()
                assert isinstance(data,list) and len(data)>1
                f.write_text('\n'.join(data)+'\n')
                print(k,len(data)-1,data[1][:44],flush=True)
                break
            except Exception as exc:
                print(k,exc,flush=True)
                time.sleep(2**attempt)
if __name__=='__main__':fetch(sys.argv[1:] or KEYS)
