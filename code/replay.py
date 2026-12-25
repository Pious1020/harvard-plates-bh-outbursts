"""Estimate control times by adding field-calibrated signals to the measured forced time series."""
import numpy as np, pandas as pd
from response import GRID, CAL, SAMPLE, ROOT, KEYS, raw, selected
from apass import T
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor

def normalise(f,d):
    if len(d)>120:
        g=np.asarray(pd.qcut(d,min(6,len(d)//60),duplicates='drop',labels=False))
    else:g=np.zeros(len(d),int)
    z=np.empty_like(f,dtype='f4')
    scale=np.empty(len(d))
    for b in np.unique(g):
        a=f[g==b]
        med=np.median(a,axis=0)
        sd=np.maximum(.35,1.4826*np.median(np.abs(a-med),axis=0))
        z[g==b]=(a-med)/sd
        scale[g==b]=sd[0]
    return z,scale,g

def score(z,j,lo,hi):
    """Score windows. Require z >= 3 on two distinct UTC dates."""
    cs=np.vstack((np.zeros((1,z.shape[1])),np.cumsum(np.clip(z,-4,8),axis=0,dtype=np.float64)))
    w=(cs[hi]-cs[lo])/np.sqrt(hi-lo)[:,None]
    hit=z>=3
    night=np.floor(j+.5).astype('i4')[:,None]
    # First positive after lo and last positive before hi must be on different dates.
    first=np.minimum.accumulate(np.where(hit,night,9999999)[::-1],axis=0)[::-1]
    last=np.maximum.accumulate(np.where(hit,night,-1),axis=0)
    return np.where(first[lo]<last[hi-1],w,-np.inf)

def events(j,w,threshold=9.):
    take=np.flatnonzero(w>=threshold)
    if not len(take): return []
    return [a[w[a].argmax()] for a in np.split(take,np.where(np.diff(j[take])>180.)[0]+1)]

def sai():
    # Sai et al. arXiv:2104.10370, Table A2, first main outburst, B measurements.
    rows=[]
    for line in (ROOT/'literature/2104.10370.txt').read_text().splitlines():
        a=line.split()
        try:
            if 58198.2<=float(a[0])<=58411.1 and len(a)>=8 and '(' in a[2]:
                phase,B=float(a[1]),float(a[2].split('(')[0])
                if 10<phase<230 and 11<B<17: rows.append([phase,B])
        except (IndexError,ValueError):continue
    q=np.array(rows)
    assert np.all(np.diff(q[:,0])>0) and q[:,1].min()==12.43
    return q

def lightcurve(k,age,mode='base',dm=0.,scale=1.):
    r=SAMPLE.loc[k]
    e=r.ebv
    color=e
    peak=r.peak+(e if r['filter']=='V' else 0.)
    tau=r.decay_d
    plateau=10.
    use_sai=r.template=='sai'
    if mode=='ignore_color':
        peak=r.peak; color=0.
    if mode=='no_ct':
        color=0.
    if mode=='orig':
        peak=T[k][2];color=0.;tau=2.5/np.log(10)/.017;use_sai=False
    if mode=='avg':
        tau=67.6;use_sai=False
    if mode=='kimura' and k=='V518Per':tau=2.5/np.log(10)/.028
    if mode=='fast404' and k=='V404Cyg':tau=7.3
    if mode=='no_flat':plateau=0.
    if mode=='blue':
        color-=.2
        if r['filter']=='V':peak-=.2
    if mode=='red':
        color+=.2
        if r['filter']=='V':peak+=.2
    if use_sai:
        a=sai()
        phases=np.r_[0.,a[:,0],230.,300.]
        vals=np.r_[17.,a[:,1],14.6,18.]
        B=np.interp(age/scale,phases,vals,right=99.)
    else:
        B=peak+2.5/np.log(10)*np.maximum(0,age/scale-plateau)/tau
    return B+dm,color

class Replay:
    def __init__(self,k):
        self.k=k
        m,c,F,control=raw(k)
        q=selected(k,m)
        a=np.load(CAL/f'{k}_relation.npz')
        assert np.array_equal(a['keys'],m.key)
        self.y=a['y'][q]
        m=m[q].reset_index(drop=True)
        self.m=m
        self.j=j=m.jd.to_numpy()
        self.ct=m.ct.to_numpy()
        self.hi=hi=np.searchsorted(j,j+45.,side='right')
        self.lo=lo=np.arange(len(j))
        # Match controls to the target using only century median and MAD in raw forced units.
        f=np.c_[m.forced,control[q]]
        md=np.median(f,axis=0)
        sd=1.4826*np.median(np.abs(f-md),axis=0)
        choose=(abs(md-md[0])<.4)&(abs(sd-sd[0])<.4)
        self.controls=int(choose.sum()-1)
        Z,self.sd,self.g=normalise(f[:,choose],m.depth)
        W=score(Z,j,lo,hi)
        self.w=W[:,0]
        self.ctrlmax=W[:,1:].max(axis=0)
        self.ctrl_counts={t:sum(len(events(j,w,t)) for w in W[:,1:].T) for t in (9,10,11)}
        self.z=Z[:,0].astype(float)
        self.ev=events(j,self.w)
        # Mask selected candidates and wings in the background used for replay only.
        self.mask=np.ones(len(j),bool)
        for i in self.ev:
            self.mask[abs(j-j[i])<200]=False
        self.ok=self.mask&(abs(self.z)<4.)
        assert self.ok.sum()>.5*len(j)
        self.bins=[np.flatnonzero(self.g==b) for b in np.unique(self.g)]
        self.origin=2409100.
        self.end=j[-1]+1
        assert np.isfinite(self.y).all() and np.median(self.y[:,0])>5

    @lru_cache(maxsize=10)
    def grid(self,step,duration):
        # Pad enough on both sides for full 45-day windows, incl. pre-onset anchors.
        t=np.arange(self.origin+step/2,self.end,step)
        chunks=[]
        for p in range(0,len(t),max(10,round(365.25/step))):
            sl=slice(p,p+max(10,round(365.25/step)))
            t0=t[sl]
            L=np.searchsorted(self.j,t0[0]-45)
            R=np.searchsorted(self.j,t0[-1]+duration+45,'right')
            use=np.arange(L,np.searchsorted(self.j,t0[-1]+duration,'right'))
            use=use[self.hi[use]-use>=2]
            if not len(use):continue
            j=self.j[L:R]
            age=j[:,None]-t0[None,:]
            i,h=np.nonzero((age>=0)&(age<=duration))
            if not len(i):continue
            chunks.append((sl,L,R,use-L,self.hi[use]-L,i,h,age[i,h]))
        return t,chunks

    def inject(self,seed,step=4.,mode='base',dm=0.,scale=1.,shuffle=False,scatter=.15,
               duration=720.):
        rng=np.random.default_rng(seed)
        # Reuse measured target residuals at their real times, filling event masks by
        # resampling within depth strata. A shuffle sensitivity test breaks correlations.
        z=self.z.copy()
        for b in self.bins:
            replace=b if shuffle else b[~self.mask[b]]
            pool=b[self.ok[b]]
            if not len(pool):pool=np.flatnonzero(self.ok)
            z[replace]=rng.choice(self.z[pool],len(replace))
        t,chunks=self.grid(step,duration)
        result=np.full(len(t),-np.inf)
        # Precompute template once. The flux model is an additive shift to the statistic.
        agegrid=np.arange(0.,duration+1.,.25)
        mag,co=lightcurve(self.k,agegrid,mode,dm,scale)
        # No probability credit for a pre-existing trigger unrelated to an injection.
        null=score(z[:,None],self.j,self.lo,self.hi)[:,0]
        for sl,L,R,lo,hi,i,h,ages in chunks:
            a=i+L
            B=np.interp(ages,agegrid,mag)+self.ct[a]*co
            if scatter:B+=rng.normal(0,scatter,len(B))
            u=np.clip((B-GRID[0])/(GRID[1]-GRID[0]),0,len(GRID)-1.00001)
            u0=u.astype(int)
            add=((1-u+u0)*self.y[a,u0]+(u-u0)*self.y[a,u0+1])/self.sd[a]
            add[B>GRID[-1]]=0
            z0=np.broadcast_to(z[L:R,None],(R-L,len(t[sl]))).copy()
            z0[i,h]+=add
            score1=score(z0,self.j[L:R],lo,hi)
            score1[null[lo+L]>=9]=-np.inf
            result[sl]=score1.max(axis=0)
        return t,result

def run(k):
    r=Replay(k)
    pars=[('base',{}),('no_color',dict(mode='ignore_color')),('original_peak_slope',dict(mode='orig')),
          ('faint',dict(dm=.5)),('bright',dict(dm=-.5)),('fast',dict(scale=.5)),('slow',dict(scale=2,duration=1440.)),
          ('mean_tau',dict(mode='avg')),('kimura',dict(mode='kimura')),('fast404',dict(mode='fast404')),
          ('no_flat',dict(mode='no_flat')),('blue',dict(mode='blue')),('red',dict(mode='red')),
          ('shuffle',dict(shuffle=True)),('no_jitter',dict(scatter=0)),('finer',dict(step=1.)),('longtail',dict(duration=1440.))]
    if k in ['QZVul','J0637']:
        pars.extend([('brighter_1',dict(dm=-1.)),('brighter_1.5',dict(dm=-1.5)),('brighter_2',dict(dm=-2.))])
    out=[]; step=4.
    for label,opts in pars:
        if label in ('kimura','fast404') and k!={'kimura':'V518Per','fast404':'V404Cyg'}[label]:
            base=out[0].copy()
            base['case']=label
            out.append(base)
            continue
        n=24 if label=='base' else 4 if label=='finer' else 8
        scores=[]
        for rep in range(n):
            seed=21122026+KEYS.index(k)*1000+rep
            t,w=r.inject(seed,**opts)
            scores.append(w)
        if label=='base':
            np.savez(CAL/f'{k}_times.npz',t=t,prob=np.mean(np.array(scores)>=9,axis=0))
        for thresh in ([9.,10.,11.] if label=='base' else [9.]):
            texp=(np.array(scores)>=thresh).sum(axis=1)*opts.get('step',step)/365.25
            event_idx=events(r.j,r.w,thresh)
            out.append(dict(key=k,case=label if thresh==9 else f'W{int(thresh)}',plates=len(r.j),count=len(event_idx),
                dates=' '.join(r.m.date.iloc[i][:10] for i in event_idx),
                W=' '.join(f'{r.w[i]:.3f}' for i in event_idx),
                years=texp.mean(),mcse=texp.std(ddof=1)/np.sqrt(n),max_control=sum(r.ctrlmax>=thresh),
                nevent_control=r.ctrl_counts[thresh],ncontrol=r.controls))
    pd.DataFrame(out).to_csv(CAL/f'{k}_replay.csv',index=False)
    print(k,out[0],flush=True)
    return out
if __name__=='__main__':
    import sys
    keys=sys.argv[1:] or KEYS
    with ProcessPoolExecutor(3) as pool:
        rows=sum(list(pool.map(run,keys)),[])
    if keys==KEYS:pd.DataFrame(rows).to_csv(ROOT/'replay.csv',index=False)
