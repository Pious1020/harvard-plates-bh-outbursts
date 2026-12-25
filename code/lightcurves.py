"""Light curves for the four plate outbursts: magnitudes where detected, limits where not."""
from bulkrun import *
from detect import PX,target
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
import numpy as np,pandas as pd
EV={'QZVul':('1925-09-10',120,'QZ Vul = GS 2000+251'),'J0637':('1940-02-12',120,'MAXI J0637-430'),
    'GUMus':('1923-04-23',150,'GU Mus = GRS 1124-684'),'MMVel':('1902-05-29',150,'MM Vel = GRS 1009-45'),
    'V616Mon':('1917-11-20',200,'A0620-00 = V616 Mon (known 1917 outburst)')}
fig,ax=plt.subplots(1,5,figsize=(22,4.4),sharey=False)
summary=[]
for a,(k,(d0,win,lab)) in zip(ax,EV.items()):
    R=pickle.loads((OUT/f'{k}.pkl').read_bytes());t0=pd.Timestamp(d0).to_julian_date()
    det=[];lim=[]
    for key,v in R.items():
        if v['status']!='ok':continue
        dt=v['jd']-t0
        if abs(dt)>win:continue
        q=target(v,9.)
        if q is not None and q[3]>=5 and q[4]>=.6 and not q[5]:det.append((dt,float(q[2]),float(q[3])))
        else:
            l=v.get('lim',np.nan)
            if np.isfinite(l):lim.append((dt,float(l)))
    det=np.array(det);lim=np.array(lim)
    if len(lim):a.plot(lim[:,0],lim[:,1],'v',color='#bbbbbb',ms=5,label='not detected (limit)')
    if len(det):a.errorbar(det[:,0],det[:,1],yerr=1.0857/det[:,2],fmt='o',color='#257de0',ms=7,label='detected')
    a.invert_yaxis();a.set_title(lab,fontsize=10);a.set_xlabel('days from %s'%d0);a.axvline(0,color='#f47230',lw=1)
    if a is ax[0]:a.set_ylabel('plate magnitude (blue)')
    a.legend(fontsize=8)
    if len(det):
        summary.append((k,len(det),det[:,1].min(),det[:,1].max(),det[:,0].min(),det[:,0].max(),len(lim)))
        g=np.isfinite(det[:,0])&np.isfinite(det[:,1])
        if g.sum()>2 and np.ptp(det[g,0])>1:
            c=np.polyfit(det[g,0],det[g,1],1);x=np.sort(det[g,0]);a.plot(x,np.polyval(c,x),'-',color='#257de0',lw=1,alpha=.6)
plt.tight_layout();plt.savefig('../figures/lightcurves.png',dpi=110)
print('%-9s %4s %7s %7s %8s %8s %6s'%('event','ndet','bright','faint','first','last','nlim'))
for s in summary:print('%-9s %4d %7.2f %7.2f %8.0f %8.0f %6d'%s)
# decline rate where there are enough points
for k,(d0,win,lab) in EV.items():
    R=pickle.loads((OUT/f'{k}.pkl').read_bytes());t0=pd.Timestamp(d0).to_julian_date();D=[]
    for key,v in R.items():
        if v['status']!='ok':continue
        dt=v['jd']-t0
        if abs(dt)>win:continue
        q=target(v,9.)
        if q is not None and q[3]>=5 and q[4]>=.6 and not q[5]:D.append((dt,float(q[2])))
    D=np.array(D)
    D=D[np.isfinite(D).all(1)] if len(D) else D
    if len(D)>=3 and np.ptp(D[:,0])>1:
        c,cv=np.polyfit(D[:,0],D[:,1],1,cov=True);print('%s: decline %.3f +- %.3f mag/day over %.0f days (%d points)'%(k,c[0],np.sqrt(cv[0,0]),D[:,0].ptp(),len(D)))
print('figure ../figures/lightcurves.png')
