"""How often do black-hole transients erupt? Detections divided by effectively watched years."""
from bulkrun import *
from scipy.stats import chi2
# peak: B/g-like magnitude at maximum; decline mag/day after a 10 d plateau (Chen, Shrader & Livio 1997 e-folding times near 65 d = 0.017 mag/d)
DISC=dict(V616Mon=1975.6,V404Cyg=1989.4,KVUMa=2000.2,J1820=2018.2,J1727=2023.6,V1033Sco=1994.6,ILLup=1971.6,GUMus=1991.0,MMVel=1993.7,V518Per=1992.6,V406Vul=1999.8,J1817=2006.1,J1753=2005.4,V821Ara=1973,QZVul=1988.3,V2107Oph=1977.6,V2293Oph=1993.7,J1910=2012.4,J1659=2010.7,J1836=2011.7,J1357=2011.1,J1305=2012.3,J0637=2019.8,V381Nor=1998.7,BWCir=1987.1,KYTrA=1974.9,J1650=2001.7,J1348=2019.1,J1803=2021.3,J1818=2005.6,AT2019wey=2019.9,J1539=2008.9)
EV=dict(V616Mon=['1917'],V404Cyg=['1938'],KVUMa=['1928'],J1820=['1898-99','1934'],V1033Sco=['1945'],GUMus=['1923'],MMVel=['1902'],QZVul=['1925'],J0637=['1940'])
SKIP={'V821Ara','V4641Sgr','V822Cen','ILLup'} # frequent or bright-quiescence systems and the neutron-star control need separate handling
def teff(k,rate=.017,dm=0.,eff=.85):
    R=pickle.loads((OUT/f'{k}.pkl').read_bytes());ok=[(v['jd'],v['depth']) for v in R.values() if v['status']=='ok' and np.isfinite(v.get('depth',np.nan))]
    if not ok:return 0,0
    jd,dep=np.array(ok).T;end=2451545+(min(DISC[k],1993.)-2000)*365.25-1;t0=np.arange(2410000.,end,5.);P=np.zeros(len(t0));pk=T[k][2]+dm
    keep=np.ones(len(t0))
    for j,d in zip(jd,dep):
        dt=j-t0;m=np.where(dt<10,pk,pk+rate*(dt-10));det=(dt>=0)&(m<d);keep*=np.where(det,1-eff,1)
    return (1-keep).sum()*5/365.25,len(ok)
if __name__=='__main__':
    for lab,rate,dm in (('nominal',.017,0.),('fast decline',.03,0.),('0.5 mag fainter',.017,.5),('0.5 mag brighter',.017,-.5)):
        S=0;N=0;rows=[]
        for k in DISC:
            if k in SKIP or not (OUT/f'{k}.pkl').exists():continue
            t,n=teff(k,rate,dm);S+=t;N+=len(EV.get(k,[]));rows.append((k,n,round(t,1),EV.get(k,'')))
        lo,hi=chi2.ppf(.16,2*N)/2,chi2.ppf(.84,2*N+2)/2;lo9,hi9=chi2.ppf(.05,2*N)/2,chi2.ppf(.95,2*N+2)/2
        if lab=='nominal':
            for r in rows:print('  ',*r)
        print(lab,'watched %.0f source-years, %d outbursts -> mean interval %.0f yr (68%%: %.0f-%.0f, 90%%: %.0f-%.0f)'%(S,N,S/N,S/hi,S/lo,S/hi9,S/lo9))

    # leave out the systems whose earlier outbursts were already known, and test sensitivity to single systems
    base={k:teff(k)[0] for k in DISC if k not in SKIP and (OUT/f'{k}.pkl').exists()};ev={k:len(EV.get(k,[])) for k in base};S=sum(base.values());N=sum(ev.values());print('jackknife mean interval',round(min((S-base[k])/(N-ev[k]) for k in base),1),round(max((S-base[k])/(N-ev[k]) for k in base),1))
    # per-source rates may differ: gamma-Poisson fit
    from scipy.optimize import minimize
    from scipy.special import gammaln
    T_=np.array([base[k] for k in base]);n=np.array([ev[k] for k in base]);f=lambda p:-np.sum(gammaln(n+np.exp(p[0]))-gammaln(np.exp(p[0]))+np.exp(p[0])*np.log(np.exp(p[0])/(np.exp(p[0])+T_*np.exp(p[1])))+n*np.log(T_*np.exp(p[1])/(np.exp(p[0])+T_*np.exp(p[1]))+1e-12));z=minimize(f,[1.,np.log(.03)],method='Nelder-Mead');print('gamma-Poisson: shape %.1f mean interval %.0f yr'%(np.exp(z.x[0]),np.exp(-z.x[1])))
    # deterministic: chance that all known systems recur within 1/rate given what is seen
    import json;json.dump(dict(teff=base,events=ev),open(OUT.parent/'census.json','w'),indent=1)
