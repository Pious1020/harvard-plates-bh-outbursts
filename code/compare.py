"""Black holes against neutron stars: how often does each class erupt, from the same plates?"""
from bulkrun import *
from multi import z_of,windows
from census import teff,DISC
import numpy as np,pandas as pd
NS={'AqlX1':2026.,'SAXJ1808':2026.,'V1727Cyg':2026.,'XTEJ2123':2026.,'HETEJ1900':2026.,'A1954':2026.,'V822Cen':2026.}
rng=np.random.default_rng(9)
print('%-11s %6s %7s %7s %9s  %s'%('target','plates','deep','S/N>5','best date','top windows'))
for k in list(NS):
    f=OUT/f'{k}.pkl'
    if not f.exists():print('%-11s not run yet'%k);continue
    R=pickle.loads(f.read_bytes());d=z_of(R)
    if len(d)<5:print('%-11s only %d usable'%(k,len(d)));continue
    hi=d[d.f>5]
    W,hj=windows(d,45.);nul=[]
    for _ in range(200):
        e=d.copy();e['z']=rng.permutation(d.z.values);nul.append(windows(e,45.)[0].max())
    o=np.argsort(-W);sel=[]
    for i in o:
        if all(abs(d.jd[i]-d.jd[q])>60 for q in sel):sel.append(i)
        if len(sel)==4:break
    txt=' ; '.join('%s W=%.1f n=%d p=%.3f'%(d.date[i],W[i],hj[i]-i,np.mean(np.array(nul)>=W[i])) for i in sel)
    print('%-11s %6d %7d %7d %9s  %s'%(k,len(R),len(d),len(hi),hi.date.min()[:10] if len(hi) else '-',txt))
