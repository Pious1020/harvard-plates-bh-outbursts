"""Auxiliary branch for isolated, high-S/N single plates, with an empirical
centroid + PSF pass fraction and explicit ATLAS veto. Keep separate from W-only.
"""
from concurrent.futures import ProcessPoolExecutor
from scipy.spatial import cKDTree
from astropy.wcs import WCS
import numpy as np, pandas as pd
from extract import meta,read,controls,DATA
from response import raw,selected,CAL,GRID,KEYS,SAMPLE,ROOT
from replay import Replay,lightcurve,events

def input_data(k):
    m,c,F,ctrl=raw(k)
    records,_=meta(k)
    # For the secondary single-plate search, include successful matches with undefined depth.
    pick=selected(k,m.fillna({'depth':0}))
    rel=np.load(CAL/f'{k}_relation.npz')
    yy=rel['y'][pick]
    m=m[pick].reset_index(drop=True)
    F=F[pick]
    ctrl=ctrl[pick]
    cgood=(c.nb22>1)&(np.hypot(c.dra_asec,c.ddec_asec)>40)
    wc=WCS(read(k,m.key.iloc[0])[1])
    xy=wc.all_world2pix(c[['ra_deg','dec_deg']].to_numpy(),0)-417.
    cat=pd.read_csv(DATA/f'tables/{k}_atlas.csv',low_memory=False)
    dis=np.hypot(cat.dra_asec,cat.ddec_asec)
    pos=controls()
    assert len(pos)==ctrl.shape[1]
    tree=cKDTree(pos)
    rows=[]; control_hits=np.zeros(len(pos),int)
    for i,plate in enumerate(m.key):
        v=records[plate]
        src=v['src'].astype(float)
        s=src[(src[:,3]>=12)&(src[:,4]>=.8)]
        # Measure image-quality and astrometric acceptance among stars at F >= 12.
        q=(F[i]>=12)&cgood.to_numpy()
        n=q.sum()
        passes=(cKDTree(s[:,:2]).query(xy[q])[0]*1.44<=4).sum() if n>0 and len(s)>0 else 0
        s=s[s[:,5]==0]
        hit=((s[:,6]*1.44<=4).any() and v['forced']>=12)
        if len(s):
            d,idx=tree.query(s[:,:2]); passed=(d*1.44<=4)&(ctrl[i,idx]>=12)
            control_hits[np.unique(idx[passed])]+=1
        # Reconstruct detect.py's plate magnitude at a given S/N and the
        # faintest allowed value for a hypothetical peak at the target centre.
        slope=np.median((src[:,2]-v['lim'])/np.log10(src[:,3]/6))
        cap=min(cat.stdmag[dis<1.35*v['rad']].min(),np.inf) if (dis<1.35*v['rad']).any() else np.inf
        wide=cat.stdmag[dis<1.2*v['fwhm']].min() if (dis<1.2*v['fwhm']).any() else np.inf
        mag_ceiling=min(cap-1.6,wide+1.)
        limit=max(12.,6*10**np.clip((mag_ceiling-v['lim'])/slope,-10,6))
        rows.append(dict(key=plate,n=int(n),passed=int(passes),hit=hit,threshold=limit))
    a=pd.DataFrame(rows)
    assert np.isfinite(a.threshold).all()
    prior=a.passed.sum()/a.n.sum()
    a['p']=(a.passed+5*prior)/(a.n+5)
    a['date']=m.date
    a.to_csv(CAL/f'{k}_sharp.csv',index=False)
    mm=np.median(ctrl,axis=0);sd=1.4826*np.median(abs(ctrl-mm),axis=0)
    mf=m.forced.median();sf=1.4826*np.median(abs(m.forced-mf))
    ok=(abs(mm-mf)<.4)&(abs(sd-sf)<.4)
    diag=dict(key=k,nplates=len(m),nan_depth=int(m.depth.isna().sum()),f12=int(a.n.sum()),
              centered=int(a.passed.sum()),frac=prior,nctrl=ok.sum(),ctrl_hit_positions=(control_hits[ok]>0).sum(),
              hits=' '.join(a.key[a.hit]),dates=' '.join(m.date[a.hit].str[:10]))
    return m,yy,a,diag

def simulate(k):
    r=Replay(k)
    m,y,a,diag=input_data(k)
    # Merge accepted single plates and multi-plate candidates within 180 d.
    j=m.jd.to_numpy()
    times=np.sort(np.r_[r.j[r.w>=9],j[a.hit]])
    diag['union_events']=int((1+(np.diff(times)>180).sum()) if len(times) else 0)
    valid=np.ones(len(j),bool)
    for t in times:
        r.mask[abs(r.j-t)<200]=False
        valid[abs(j-t)<200]=False
    # Single-plate background uses the observed values (clean event regions
    # and impulses with |F|>=6). Draw replacements within local depth ranks.
    f=m.forced.to_numpy()
    valid&=abs(f)<6
    rank=m.depth.fillna(m.lim-.5)
    groups=np.asarray(pd.qcut(rank,min(6,len(m)//40),duplicates='drop',labels=False))
    bins=[np.flatnonzero(groups==g) for g in np.unique(groups)]
    res=[]
    for label,mode,dm,scale,step,nrep in [('base','base',0,1.,4.,24),('finer','base',0,1.,1.,4),
        ('ignore_color','ignore_color',0,1.,4.,6),('faint','base',.5,1.,4.,6),
        ('bright','base',-.5,1.,4.,6),('fast','base',0,.5,4.,6),('slow','base',0,2.,4.,6),
        ('kimura','kimura',0,1.,4.,6),('orig','orig',0,1.,4.,6),
        ('no_ct','no_ct',0,1.,4.,6),('blue','blue',0,1.,4.,6),('red','red',0,1.,4.,6),
        ('fast404','fast404',0,1.,4.,6),('no_flat','no_flat',0,1.,4.,6),('mean_tau','avg',0,1.,4.,6)]:
        # Parallel to W replay, use an equal grid extending to the last usable plate.
        duration=1440 if scale>1 else 720
        t0=np.arange(r.origin+step/2,max(j[-1]+1,r.end),step)
        jj=np.floor((j-t0[0])/step).astype(int)
        i,h=np.arange(len(j))[:,None],jj[:,None]-np.arange(int(duration/step)+1)[None,:]
        ip,z=np.nonzero((h>=0)&(h<len(t0)))
        idx=h[ip,z]
        ages=j[ip]-t0[idx]
        true=(ages>=0)&(ages<=duration)
        ip,idx,ages=ip[true],idx[true],ages[true]
        B,co=lightcurve(k,ages,mode,dm,scale)
        mag=B+m.ct.to_numpy()[ip]*co
        cap=a.threshold.to_numpy()[ip]
        outcomes=[]
        for rep in range(nrep):
            seed=21122026+KEYS.index(k)*1000+rep
            t,w=r.inject(seed,step=step,mode=mode,dm=dm,scale=scale,duration=duration)
            assert np.all(t0[:len(t)]==t)
            multi=np.zeros(len(t0),bool)
            multi[:len(t)]=w>=9
            rng=np.random.default_rng(seed+25860)
            back=f.copy()
            for b in bins:
                bad=b[~valid[b]]
                if len(bad):back[bad]=rng.choice(f[b[valid[b]]],len(bad))
            u=np.clip((mag+rng.normal(0,.15,len(mag))-GRID[0])/.05,0,len(GRID)-1.00001)
            u0=u.astype(int)
            pred=(1+u0-u)*y[ip,u0]+(u-u0)*y[ip,u0+1]+back[ip]
            passing=(pred>=cap)
            # Marginalize empirical shape/centering losses rather than draw them.
            log_miss=np.bincount(idx[passing],weights=np.log1p(-a.p.to_numpy()[ip[passing]]),minlength=len(t0))
            both=multi.sum()+np.sum(1-np.exp(log_miss[~multi]))
            optimistic=multi.sum()+np.count_nonzero(log_miss[~multi]<0)
            outcomes.append(np.array([multi.sum(),both,optimistic])*step/365.25)
        mean=np.mean(outcomes,axis=0)
        res.append(dict(key=k,case=label,multi=mean[0],years=mean[1],perfect_centroid=mean[2],
                        se=np.std(outcomes,axis=0,ddof=1)[1]/np.sqrt(nrep),count=diag['union_events']))
    print(diag,res[0],flush=True)
    return diag,res

if __name__=='__main__':
    import sys
    ks=sys.argv[1:] or KEYS[:9]
    with ProcessPoolExecutor(3) as pool:
        x=list(pool.map(simulate,ks))
    if ks==KEYS[:9]:
        pd.DataFrame([a for a,b in x]).to_csv(ROOT/'single_hits.csv',index=False)
        pd.DataFrame(sum([b for a,b in x],[])).to_csv(ROOT/'union.csv',index=False)
