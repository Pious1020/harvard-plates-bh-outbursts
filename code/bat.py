"""Swift/BAT 15-50 keV daily positive runs and selection functions.
Table 1 of Lin et al. uses 0.221 ct/s/cm² per Crab (their §2.1).
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.special import ndtr
from monitor.fetch import HERE, names
from apass import ROOT
START=53414
END=61333
LIN=57900
def years(err,first=START,days=10,peak=100):
    """Uniform starts, independent normal errors, exact probability of a qualifying run."""
    sigma=np.r_[err[first-START:],np.full(days,np.inf)]
    p=ndtr(peak/sigma-3)
    h=ndtr(peak/sigma-np.maximum(50./sigma,3.))
    p[~np.isfinite(sigma)]=h[~np.isfinite(sigma)]=0.
    N=END-first+1
    # Surviving run states: no hit, one low/high, two or more low only, two with high.
    zero=np.ones(N)
    a,b,c,d=np.zeros((4,N))
    for off in range(days):
        u=p[off:off+N]
        top=h[off:off+N]
        low=u-top
        zero,a,b,c,d=((zero+a+b+c+d)*(1-u),zero*low,zero*top,(a+c)*low,a*top+b*u)
    return (N-(zero+a+b+c+d).sum())/365.25

def triggers(rate,err,sgn=1,merge=180):
    t=np.flatnonzero((rate*sgn>3*err)&np.isfinite(err))
    groups=[]
    for a in np.split(t,np.flatnonzero(np.diff(t)>1)+1):
        if len(a)<3: continue
        peak=max(rate[a]*sgn)
        if peak<=50:continue
        i,j=a[0]+START,a[-1]+START
        if groups and i-groups[-1][1]<=merge:
            groups[-1]=(groups[-1][0],j,max(groups[-1][2],peak),groups[-1][3]+len(a))
        else: groups.append((i,j,peak,len(a)))
    return groups

def read(name):
    a=np.loadtxt(HERE/(name+'.lc.txt'))
    a=a[(a[:,7]==0)&(a[:,2]>0)&(a[:,0]>=START)&(a[:,0]<=END)]
    dates=a[:,0].astype(int)
    assert np.all(np.diff(dates)>0)
    r=np.zeros(END-START+1);e=np.full_like(r,np.inf)
    r[dates-START]=a[:,1]/.000221;e[dates-START]=a[:,2]/.000221
    return r,e

def main():
    rows=pd.read_csv(HERE/'lin.csv')
    rows['BAT_name']=names
    summary=[];episodes=[]
    for row in rows.itertuples():
        r,e=read(row.BAT_name)
        tr=triggers(r,e)
        for sign in (1,-1):
            for start,last,peak,n in triggers(r,e,sign):
                episodes.append(dict(key=row.key,sign=sign,start=start,end=last,peak_mcrab=peak,run_days=n))
        ans=dict(key=row.key,good_days=np.isfinite(e).sum(),n_full=len(tr),neg_full=len(triggers(r,e,-1)),
            n_after=sum(x[0]>LIN for x in tr),neg_after=sum(x[0]>LIN for x in triggers(r,e,-1)),
            good_after=np.isfinite(e[LIN+1-START:]).sum())
        for phase,start in [('BAT',START),('post',LIN+1)]:
            for days,peak in [(10,100),(30,100),(5,100),(10,60),(10,300)]:
                ans[f'{phase}_{days}_{peak}']=years(e,start,days,peak)
        summary.append(ans)
    result=rows.merge(pd.DataFrame(summary),on='key')
    result.to_csv(ROOT/'bat_summary.csv',index=False)
    pd.DataFrame(episodes).to_csv(ROOT/'bat_episodes.csv',index=False)
    print(result[['key','n_full','neg_full','n_after','neg_after','BAT_10_100','post_10_100']].round(3).to_string(index=False))
if __name__=='__main__': main()
