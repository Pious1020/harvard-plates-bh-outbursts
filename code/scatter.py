"""Sensitivity of period tests to unobserved source-to-source rate differences.
Treat both survey totals as fixed and reallocate them with gamma latent weights.
"""
import numpy as np
import pandas as pd
from extension import inclusive,ROOT,SAMPLE

def simulate(d,beta,cv,n=500000):
    keys=d.key.unique()
    x=np.log(SAMPLE.period_h.reindex(keys).to_numpy()/12.)
    obs=np.log(d.period.to_numpy()/12.)@d['count']
    strata=[]
    for _,g in d.groupby('survey'):
        t=g.set_index('key').years.reindex(keys,fill_value=0).to_numpy()
        strata.append((t*np.exp(beta*x),int(g['count'].sum())))
    chunks=25
    rng=np.random.default_rng(21122026)
    hits=0
    for _ in range(chunks):
        m=n//chunks
        w=rng.gamma(1/cv**2,cv**2,(m,len(keys))) if cv else np.ones((m,len(keys)))
        stat=np.zeros(m)
        for wt,num in strata:
            cdf=np.cumsum(w*wt,axis=1)
            cdf/=cdf[:,[-1]]
            for i in range(num):
                index=(rng.random((m,1))>cdf).sum(axis=1)
                stat+=x[index]
        hits+=(stat>=obs-1.e-8).sum()
    p=hits/n
    return dict(beta=beta,cv=cv,n=n,extreme=hits,p=p,mcse=np.sqrt(p*(1-p)/n))

if __name__=='__main__':
    out=[]
    for name,d in [('both',inclusive()),('opt',inclusive(hard=[]))]:
        for cv in [0.,.5,1.,2.]:
            for b in [-1.,-.5,0.]:
                a=simulate(d,b,cv)
                out.append(dict(sample=name,**a))
    x=pd.DataFrame(out)
    x.to_csv(ROOT/'gamma.csv',index=False)
    print(x.to_string(index=False))
