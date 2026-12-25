import requests,json,base64,gzip,time,threading,hashlib
from pathlib import Path
import pandas as pd
URL='https://api.starglass.cfa.harvard.edu/public/dasch/dr7/'
ROOT=Path(__file__).resolve().parents[1]/'data'
_l=threading.local()
def post(ep,p,tries=5):
    if not hasattr(_l,'s'):_l.s=requests.Session()
    for k in range(tries):
        try:
            r=_l.s.post(URL+ep,json=p,timeout=(12,120),headers={'Accept':'application/json'})
            if r.status_code==200:return r.json()
            if r.status_code in (400,404):return dict(error=r.status_code,text=r.text[:200])
            err=(r.status_code,r.text[:120])
        except Exception as e:err=repr(e)[:150]
        time.sleep(2*2**k)
    raise RuntimeError(err)
def table(ep,p,key):
    f=ROOT/'tables'/f'{key}.csv';f.parent.mkdir(parents=True,exist_ok=True)
    if not f.exists():
        x=post(ep,p)
        if not isinstance(x,list):raise RuntimeError(str(x)[:200])
        f.write_text('\n'.join(x)+'\n')
    try:return pd.read_csv(f,low_memory=False)
    except pd.errors.EmptyDataError:return pd.DataFrame()
def cutout(name,ra,dec,series,num,sol):
    f=ROOT/'cut'/name/f'{series}{num:05d}_{sol}.fits.gz';f.parent.mkdir(parents=True,exist_ok=True)
    if f.exists():return f
    bad=f.with_suffix('.bad')
    if bad.exists():return None
    x=post('cutout',dict(plate_id=f'{series}{num:05d}',solution_number=int(sol),center_ra_deg=ra,center_dec_deg=dec))
    if not isinstance(x,str):bad.write_text(json.dumps(x)[:300]);return None
    f.write_bytes(base64.b64decode(x));return f
