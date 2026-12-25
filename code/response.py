"""Calibrate natural magnitudes and measured forced amplitude from local stars."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import isotonic_regression
from scipy.ndimage import median_filter
from apass import ROOT, KEYS
CAL=ROOT/'calibration'
SAMPLE=pd.read_csv(ROOT/'sample.csv',index_col='key')
def color_eq():
    c=pd.concat(pd.read_csv(CAL/f'{k}_stars.csv') for k in KEYS)
    c=c[(c.nb22>1)&(c.apflag==0)&c.color.between(-.2,1.6)]
    x=c.color
    out=[]
    for name,y in [('B-g',c.B-c.stdmag),('B-V',c.bv)]:
        ok=np.ones(len(x),bool)
        for i in range(5):
            b=np.polyfit(x[ok],y[ok],1)
            res=y-np.polyval(b,x)
            sc=1.4826*np.median(abs(res[ok]))
            ok=abs(res)<3*sc
        out.append(dict(quantity=name,n=len(x),nin=ok.sum(),a=b[1],b=b[0],sigma=sc))
    return pd.DataFrame(out).set_index('quantity')

def raw(k):
    m=pd.read_csv(CAL/f'{k}_plates.csv')
    c=pd.read_csv(CAL/f'{k}_stars.csv')
    a=np.load(CAL/f'{k}.npz')
    assert np.array_equal(m.key,a['keys'])
    F=a['f']
    assert np.max(abs(m.forced-F[:,0]))<.001
    return m,c,F[:,1:len(c)+1],F[:,1+len(c):]

def selected(k,m):
    # Discovery and every later plate are censored. Stop by 1990 for newer sources.
    cutoff=min(2447892.5,2400000.5+SAMPLE.loc[k].disc_mjd)
    return ((m.jd<cutoff)&m.ct.between(-.53,.5)&m.depth.notna()&
            ~m.key.str.split('_').str[0].duplicated()).to_numpy()

GRID=np.arange(9.,21.01,.05)
def regress(m,s):
    """Robust decreasing relation in asinh(S/N), evaluated by linear interpolation."""
    ii=m.argsort()
    m=m[ii]
    a=np.arcsinh(s[ii])
    # suppress single contaminants, including blends
    a=median_filter(a, size=3,mode='nearest')
    y=isotonic_regression(a,increasing=False).x
    # Combine tied magnitudes; beyond faintest useful standard fade to zero.
    x,j,n=np.unique(m,return_index=True,return_counts=True)
    y=np.maximum(0,np.add.reduceat(y,j)/n)
    return np.sinh(np.interp(GRID,np.r_[x,x[-1]+1.],np.r_[y,0.]))
def train(k,eq):
    m,c,F,ctrl=raw(k)
    ok=selected(k,m)
    good=(c.nb22>1)&(np.hypot(c.dra_asec,c.ddec_asec)>40)
    g=c.stdmag[good].to_numpy(); gr=c.color[good].to_numpy()
    B=g+eq.loc['B-g'].a+eq.loc['B-g'].b*gr
    C=eq.loc['B-V'].a+eq.loc['B-V'].b*gr
    # Subtract each plate's typical blank forced flux. Avoid bright sky locations.
    blank=(np.median(ctrl[ok],axis=0)<1.)
    zero=np.median(ctrl[:,blank],axis=1)
    F=F[:,good]-zero[:,None]
    curves=[]; valid=[]
    # Exclude every fifth source throughout history in the separate hold-out fit.
    test=np.arange(len(B))%5==2
    for i,t in enumerate(m.ct.fillna(0)):
        x=B+t*C
        curves.append(regress(x,F[i]))
        if ok[i]:
            fit=regress(x[~test],F[i,~test])
            pred=np.interp(x[test],GRID,fit)
            valid.extend(zip(pred,F[i,test]))
    y=np.array(curves)
    # Any positive faint asymptote is unphysical. Limit signal to a 1 mag
    # exponential tail after it first drops below one in forced units.
    first=(y<1).argmax(axis=1)
    idx=(y<1).any(axis=1)
    tail=np.maximum(0,GRID[None,:]-GRID[first,None])
    faint=idx[:,None] & (tail>0)
    y[faint]=np.minimum(y[faint],10**(-.4*tail[faint]))
    assert np.all(np.diff(y,axis=1)<1e-6) and np.median(y[ok,0])>5
    np.savez(CAL/f'{k}_relation.npz',y=y,keys=m.key.to_numpy(str),zero=zero)
    a,b=np.array(valid).T
    out=[]
    for lo,hi in [(0,1),(1,2),(2,4),(4,6),(6,10),(10,20)]:
        w=(a>=lo)&(a<hi)
        if w.sum():
            out.append(dict(key=k,n_stars=len(B),lo=lo,hi=hi,n=w.sum(),pred=np.median(a[w]),obs=np.median(b[w]),res50=np.median((b-a)[w]),res16=np.quantile((b-a)[w],.16),res84=np.quantile((b-a)[w],.84)))
    print(k,len(B),sum(ok),flush=True)
    return out

if __name__=='__main__':
    eq=color_eq()
    eq.to_csv(ROOT/'color_equations.csv')
    print(eq)
    out=[]
    for k in KEYS: out.extend(train(k,eq))
    pd.DataFrame(out).to_csv(ROOT/'validation.csv',index=False)
