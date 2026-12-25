"""Validate inverse B estimates by leaving each comparison star out of the fit.
Magnitudes apply to the plates listed, without extrapolation to the true maximum.
"""
import numpy as np, pandas as pd
from response import ROOT,CAL,GRID,KEYS,SAMPLE,raw,regress
from replay import Replay
def measure(k,lo,hi):
    eq=pd.read_csv(ROOT/'color_equations.csv',index_col='quantity')
    m,c,f,ctrl=raw(k);sel=(m.date>=lo)&(m.date<hi)
    good=(c.nb22>1)&(np.hypot(c.dra_asec,c.ddec_asec)>40)
    ct=m.ct[sel].to_numpy()
    a=np.load(CAL/f'{k}_relation.npz')
    z=a['zero'][sel]
    y=a['y'][sel]
    def invert(y,meanf,color):
        grid=np.arange(9.,20.5,.001)
        pred=np.array([np.interp(grid+t*color,GRID,col) for t,col in zip(ct,y)]).mean(axis=0)
        return np.interp(meanf,pred[::-1],grid[::-1])
    target_F=np.mean(m.forced[sel]-z)
    est=invert(y,target_F,SAMPLE.loc[k].ebv)
    g=c.stdmag[good].to_numpy();gr=c.color[good].to_numpy()
    b=g+eq.loc['B-g'].a+eq.loc['B-g'].b*gr
    C=eq.loc['B-V'].a+eq.loc['B-V'].b*gr
    F=f[sel][:,good]-z[:,None]
    indices=np.flatnonzero(abs(b-est)<.50)
    residuals=[]
    for i in indices:
        mask=np.arange(len(b))!=i
        test=np.array([regress(b[mask]+t*C[mask],row[mask]) for t,row in zip(ct,F)])
        mstar=invert(test,F[:,i].mean(),C[i])
        residuals.append(mstar-b[i])
    q=np.percentile(residuals,[16,50,84]) if residuals else [np.nan]*3
    return dict(key=k,start=lo,exclude=hi,n=sel.sum(),plates=' '.join(m.key[sel]),B=est,
        Ncheck=len(indices),err16=q[0],err50=q[1],err84=q[2],mean_raw=m.forced[sel].mean(),F_minus_blank=target_F)
def main():
    sets=[('QZVul','1925-09-09','1925-09-14'),('J0637','1940-02-11','1940-02-15'),
        ('GUMus','1923-03-25','1923-04-28'),('GUMus','1923-04-19','1923-04-20'),
        ('GUMus','1923-04-27','1923-04-28'),('V616Mon','1917-11-03','1917-12-17')]
    b=pd.DataFrame([measure(*s) for s in sets])
    print(b.round(3).to_string(index=False))
    b.to_csv(ROOT/'event_photometry.csv',index=False)
    rows=[]
    for k in KEYS:
        r=Replay(k)
        for i in r.ev:
            rows.append(dict(key=k,start=r.m.date.iloc[i][:10],W=r.w[i],nctrl=r.controls,
                             as_high=(r.ctrlmax>=r.w[i]).sum(),nplate=r.hi[i]-i,
                             plates=' '.join(r.m.key.iloc[i:r.hi[i]])))
    q=pd.DataFrame(rows)
    print(q.to_string(index=False))
    q.to_csv(ROOT/'events.csv',index=False)
if __name__=='__main__':main()
