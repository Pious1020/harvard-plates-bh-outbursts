"""Light curves from forced photometry: a magnitude on every plate, a limit where there is no flux."""
from bulkrun import *
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
import numpy as np,pandas as pd
THR=6.
EV={'QZVul':('1925-09-10',100,'QZ Vul = GS 2000+251, Sep 1925'),'J0637':('1940-02-12',100,'MAXI J0637-430, Feb 1940'),
    'GUMus':('1923-04-23',120,'GU Mus = GRS 1124-684, Apr 1923'),'MMVel':('1902-05-29',120,'MM Vel = GRS 1009-45, May 1902'),
    'V616Mon':('1917-11-20',150,'A0620-00, known 1917 outburst')}
def curve(k,d0,win):
    R=pickle.loads((OUT/f'{k}.pkl').read_bytes());t0=pd.Timestamp(d0).to_julian_date();D=[]
    for v in R.values():
        if v['status']!='ok' or not np.isfinite(v.get('jd',np.nan)) or not np.isfinite(v.get('lim',np.nan)):continue
        dt=v['jd']-t0
        if abs(dt)>win:continue
        f=float(v['forced']);lim=float(v['lim'])
        if f>3:D.append((dt,lim-2.5*np.log10(f/THR),1.0857/max(f,1e-3),1))
        else:D.append((dt,lim,0.,0))
    return np.array(D) if D else np.zeros((0,4))
fig,ax=plt.subplots(1,5,figsize=(23,4.6))
print('%-9s %5s %5s %8s %8s %s'%('event','ndet','nlim','brightest','span_d','decline'))
for a,(k,(d0,win,lab)) in zip(ax,EV.items()):
    D=curve(k,d0,win);d=D[D[:,3]==1];l=D[D[:,3]==0]
    if len(l):a.plot(l[:,0],l[:,1],'v',color='#cccccc',ms=5,label='no flux (limit)')
    if len(d):a.errorbar(d[:,0],d[:,1],yerr=np.clip(d[:,2],0,1),fmt='o',color='#257de0',ms=7,label='detected')
    a.invert_yaxis();a.set_title(lab,fontsize=10);a.set_xlabel('days from peak plate');a.axvline(0,color='#f47230',lw=1)
    a.legend(fontsize=8,loc='lower right')
    if a is ax[0]:a.set_ylabel('plate magnitude (blue)')
    s=''
    if len(d)>=3 and np.ptp(d[:,0])>2:
        c,cv=np.polyfit(d[:,0],d[:,1],1,cov=True);s='%.3f +- %.3f mag/day'%(c[0],np.sqrt(cv[0,0]))
        x=np.sort(d[:,0]);a.plot(x,np.polyval(c,x),'-',color='#257de0',lw=1,alpha=.6)
    print('%-9s %5d %5d %8.2f %8.0f %s'%(k,len(d),len(l),d[:,1].min() if len(d) else np.nan,np.ptp(d[:,0]) if len(d) else 0,s))
plt.tight_layout();plt.savefig('../figures/lightcurves.png',dpi=110);print('figure ../figures/lightcurves.png')
