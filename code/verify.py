"""Reduced independent checks of trigger logic, exposures, counts and inference."""
from itertools import product
import hashlib
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.stats import binom
from bat import years,START,END
from replay import score,sai,ROOT,CAL,KEYS
from inference import CENSUS,NINE,SEVEN,P,X
from extension import inclusive,exact
from extract import meta

def main():
    # Compare the vectorised forward trigger to a direct definition, including repeated dates.
    rng=np.random.default_rng(29873)
    j=np.sort(rng.uniform(0,400,300))+2409100
    z=rng.normal(0,4,(len(j),9))
    a=np.arange(len(j))
    b=np.searchsorted(j,j+45,'right')
    v=score(z,j,a,b)
    for i,h in zip(a,b):
        for col,x in enumerate(z[i:h].T):
            nights=np.unique(np.floor(j[i:h][x>=3]+.5))
            expected=np.clip(x,-4,8).sum()/np.sqrt(h-i) if len(nights)>=2 else -np.inf
            assert np.isclose(expected,v[i,col],atol=1e-10)
    # Independently enumerate all 3^5 low, high, miss sequences on a finite BAT interval.
    e=np.full(END-START+1,np.inf)
    e[-5:]=[22.,13.,17.,7.,12.]
    s=e[-5:]
    hit=ndtr(60/s-3)
    high=ndtr(60/s-np.maximum(50/s,3))
    probs=np.column_stack((1-hit,hit-high,high))
    total=0.
    for start in range(5):
        for seq in product(range(3),repeat=5-start):
            if any(min(seq[i:i+3])>0 and max(seq[i:i+3])==2 for i in range(len(seq)-2)):
                total+=np.prod([probs[i+start,x] for i,x in enumerate(seq)])
    assert np.isclose(years(e,END-4,5,60)*365.25,total)
    assert sai().shape==(48,2)
    d=inclusive()
    op=d[d.survey=='opt']
    assert len(op)==9 and len(d)==16 and d['count'].sum()==10
    assert all(CENSUS['events'][r.key]==r.count for r in op.itertuples())
    assert np.isclose(op.years.sum(),308.568976,atol=.0001)
    multi=P[(P.case=='base')&P.key.isin(NINE)]
    assert multi['count'].sum()==6 and multi.plates.sum()==8943
    assert X.neg_full.sum()==0
    print('9-source original years',sum(CENSUS['teff'][k] for k in NINE))
    print('Sum of field-specific multi-trigger counts per control',sum(multi.nevent_control/multi.ncontrol))
    print('Ordered sample size and BAT coverage',len(op),len(d)-len(op),d.years[d.survey=='bat'].sum())
    for k,i in [('MMVel','b29873_0'),('KVUMa','rh00065_0')]:
        v=meta(k)[0][i]
        p=min(v['src'],key=lambda a:a[6])
        print(k,i,'depth, forced, peak S/N, corr, offset arcsec',v['depth'],v['forced'],p[3],p[4],p[6]*1.44)
    # Direct double sum, independent of likelihood inversion.
    p=lambda g: g.years[g.long].sum()/g.years.sum()
    a=p(op);b=p(d[d.survey=='bat'])
    direct=sum(binom.pmf(u,8,a)*binom.pmf(v,2,b) for u,v in product(range(9),range(3)) if u+v>=6)
    assert np.isclose(direct,exact(d)['p_high'])
    gamma=pd.read_csv(ROOT/'gamma.csv')
    tests=pd.read_csv(ROOT/'power_tests.csv',index_col='case')
    for row in gamma[(gamma.cv==0)&(gamma.beta> -1)].itertuples():
        case='base' if row.sample=='both' else 'plates'
        q=tests.loc[case,'tail_at_%g'%row.beta]
        assert abs(row.p-q)<5*np.sqrt(q*(1-q)/row.n)
    n=0
    for k in KEYS:
        m=pd.read_csv(CAL/f'{k}_plates.csv')
        a=np.load(CAL/f'{k}.npz')
        assert (m.key==a['keys']).all()
        assert max(abs(m.forced-a['f'][:,0]))<.001
        n+=len(m)
    assert n==10219
    print('Checked',n,'target remeasurements, window, BAT, exact group test, Monte Carlo and sample invariants. PASS')
    files=[ROOT/'sample.csv',ROOT/'monitor/lin.csv',ROOT.parent/'results/census.json']
    for k in KEYS:
        files.extend([ROOT.parent/f'results/det/{k}.pkl', ROOT/f'standards/{k}.csv'])
    files+=sorted((ROOT/'monitor').glob('*.lc.txt'))+sorted((ROOT/'literature').glob('*.pdf'))
    import os
    with (ROOT/'inputs.sha256').open('w') as f:
        for a in files:
            print(hashlib.sha256(a.read_bytes()).hexdigest(),os.path.relpath(a,ROOT),sep='  ',file=f)
if __name__=='__main__':main()
