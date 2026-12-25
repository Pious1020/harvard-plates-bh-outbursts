from targets import T
from api import *
import numpy as np,sys
from concurrent.futures import ThreadPoolExecutor
def one(k):
    ra,dec,pk,q,_=T[k]
    try:
        e=table('queryexps',dict(ra_deg=ra,dec_deg=dec),k+'_exps')
        c=table('querycat',dict(refcat='atlas',ra_deg=ra,dec_deg=dec,radius_arcsec=600.),k+'_atlas')
    except Exception as x:return k,repr(x)[:150]
    ok=e[(e.wcssource=='imwcs')&(e.solnum>=0)]
    lim=ok[['limMagApass','limMagAtlas']].max(axis=1)
    n=[int((lim>pk+d).sum()) for d in (0,.7,1.5)]
    c['sep']=np.hypot(c.dra_asec,c.ddec_asec) if len(c) else []
    near=c.sort_values('sep').head(2)[['sep','stdmag','num_matches']].values.tolist() if len(c) else []
    return k,len(e),len(ok),int(lim.notna().sum()),n,len(c),near
if __name__=='__main__':
    with ThreadPoolExecutor(4) as p:
        for r in p.map(one,T):print(*r,flush=True)
