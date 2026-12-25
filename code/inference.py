"""Small-count conditional inference. Annual scale factors are distinct for each survey."""
import itertools, json, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import chi2,binom,fisher_exact
from scipy.optimize import brentq
from scipy.special import softmax
from replay import SAMPLE, KEYS, ROOT, CAL, T

P=pd.read_csv(ROOT/'replay.csv')
X=pd.read_csv(ROOT/'bat_summary.csv').set_index('key')
CENSUS=json.loads((ROOT.parent/'results/census.json').read_text())
NINE=[k for k,v in CENSUS['teff'].items() if v>=10.]
assert set(NINE)==set(KEYS)-{'QZVul','J0637'}
SEVEN=[k for k in NINE if k in X.index and X.loc[k].disc_mjd<53414]
SIX=[k for k in SEVEN if X.loc[k].disc_mjd<50088]
assert set(SIX)==set(SAMPLE.index[SAMPLE.core==1])
def sample(case='base',phot=NINE,hard=SEVEN,bat='BAT_10_100',lin=False,drop=(),change=None):
    p=P[(P.case==case)&P.key.isin(phot)].set_index('key').copy()
    p=p[['years','count']].assign(survey='opt')
    if change:
        for k,v in change.items():p.loc[k,'count']+=v
    x=X.loc[hard]
    if lin:
        a=pd.DataFrame(dict(years=(57900-50088+1)/365.25+x.post_10_100,count=x.lin_modern+x.n_after,survey='lin+post'))
        assert set(hard).issubset(SIX)
    else:
        a=pd.DataFrame(dict(years=x[bat],count=x.n_full,survey='bat'))
    d=pd.concat([p,a])
    d['period']=SAMPLE.period_h.reindex(d.index)
    d['long']=d.period>12
    return d.loc[~d.index.isin(drop)].reset_index()

def poisson(n,t):
    q=dict(N=int(n),years=t,rate=n/t,interval=t/n if n>0 else np.inf)
    for conf in (68,95):
        a=(1-conf/100)/2
        lo=chi2.ppf(a,2*n)/2/t if n else 0.
        hi=chi2.ppf(1-a,2*n+2)/2/t
        q.update({f'lo{conf}':lo,f'hi{conf}':hi,f'intlo{conf}':1/hi,f'inthi{conf}':1/lo if lo>0 else np.inf})
    return q

def invert(v,lp,obs,ratio=True):
    # Conditional exponential family P_beta(S) proportional to P0(S) exp(beta*S).
    def prob(b): return softmax(lp+b*(v-v.mean()))
    def low(b): return prob(b)[v<=obs+1e-8].sum()
    def high(b): return prob(b)[v>=obs-1e-8].sum()
    def conv(b):return np.exp(b) if ratio else b
    point=(-np.inf if obs<=min(v)+1e-8 else np.inf if obs>=max(v)-1e-8 else
           brentq(lambda b:prob(b)@(v-obs),-75,75))
    lower=-np.inf if obs<=min(v)+1e-8 else brentq(lambda b:high(b)-.025,-75,75)
    upper=np.inf if obs>=max(v)-1e-8 else brentq(lambda b:low(b)-.025,-75,75)
    return dict(estimate=conv(point),lower=conv(lower),upper=conv(upper),p_high=high(0.),p_low=low(0.),p_two=min(1.,2*min(low(0.),high(0.))))

def exact(d):
    pm=np.array([1.])
    for _,g in d.groupby('survey'):
        u=g.years[g.long].sum()/g.years.sum()
        n=int(g['count'].sum())
        pm=np.convolve(pm,binom.pmf(np.arange(n+1),n,u))
    k=int(d.loc[d.long,'count'].sum())
    return dict(events=int(d['count'].sum()),long=k,**invert(np.arange(len(pm)),np.log(pm),k))

def slope(d,bench=False):
    x=np.log(d.period.to_numpy()/12.)
    obs=d['count'].to_numpy()@x
    v,lp=np.array([0.]),np.array([0.])
    for s in d.survey.unique():
        g=d[d.survey==s]
        n=int(g['count'].sum())
        qs=np.log(g.years.to_numpy()/g.years.sum())
        xx=np.log(g.period.to_numpy()/12.)
        # Enumerate the multinomial compositions exactly.
        vals=[];logs=[]
        for comb in itertools.combinations_with_replacement(range(len(g)),n):
            a=np.bincount(comb,minlength=len(g))
            vals.append(a@xx)
            logs.append(math.lgamma(n+1)-sum(math.lgamma(i+1) for i in a)+a@qs)
        v=np.add.outer(v,vals).ravel();lp=np.add.outer(lp,logs).ravel()
    assert abs(np.exp(lp).sum()-1)<1.e-8
    if bench:
        return {f'tail_at_{power:g}':softmax(lp+power*v)[v>=obs-1.e-8].sum()
                for power in [-1.,-.5,0.]}
    return invert(v,lp,obs,False)

def heterogeneity(d,cv,nrep=300000):
    # Sensitivity, conditional-allocation model. Shared w_i for the same object
    # in both channels. Exact binomial convolution per draw, averaged over w.
    rng=np.random.default_rng(21122026)
    keys=d.key.unique()
    w=rng.gamma(1/cv**2,cv**2,(nrep,len(keys)))
    target=int(d.loc[d.long,'count'].sum())
    pieces=[]
    for s,g in d.groupby('survey'):
        ts=g.set_index('key').years.reindex(keys,fill_value=0).to_numpy()
        islong=SAMPLE.period_h.reindex(keys).to_numpy()>12
        p=(w@(islong*ts))/(w@ts)
        n=int(g['count'].sum())
        pieces.append((n,p))
    (n,p),(m,q)=pieces
    tails=sum(binom.pmf(i,m,q)*binom.sf(target-i-1,n,p) for i in range(m+1))
    return dict(cv=cv,p_high=tails.mean(),mcse=tails.std()/np.sqrt(nrep))

def run():
    d=sample()
    d.to_csv(ROOT/'analysis_sample.csv',index=False)
    rates=[]
    for s,g in d.groupby('survey'):
        for label,u in [('all',g),('short',g[~g.long]),('long',g[g.long])]:
            rates.append(dict(survey=s,group=label,**poisson(u['count'].sum(),u.years.sum())))
    out=[]
    def add(name,d,s=False):
        out.append(dict(case=name,model='ratio',**exact(d)))
        if s:out.append(dict(case=name,model='slope',events=d['count'].sum(),long=d['count'][d.long].sum(),**slope(d)))
    add('base',d,True)
    add('plates_only',sample(hard=[]),True)
    add('bat_only',sample(phot=[]),True)
    add('overlap_7',sample(phot=SEVEN),True)
    add('overlap_6',sample(phot=SIX,hard=SIX),True)
    add('lin_ext_6',sample(phot=SIX,hard=SIX,lin=True),True)
    add('lin_ext_9',sample(hard=SIX,lin=True))
    for c in P.case.unique():
        if c.startswith('brighter_') or c=='base':continue
        u=sample(case=c)
        add(c,u)
        rates.append(dict(survey='opt',group=c,**poisson(u['count'][u.survey=='opt'].sum(),u.years[u.survey=='opt'].sum())))
    for c in ['BAT_5_100','BAT_30_100','BAT_10_60','BAT_10_300']:
        add(c,sample(bat=c))
    for k in NINE:add('omit_'+k,sample(drop=[k]))
    for k in ['V1033Sco','V404Cyg','J1820']:
        add('subtract_one_opt_'+k,sample(change={k:-1}))
    add('subtract_both_1820',sample(change={'J1820':-2}))
    add('plus_one_short',sample(change={'KVUMa':1}))
    add('plus_two_short',sample(change={'KVUMa':1,'MMVel':1}),True)
    for n in [3,4]:add(f'plus_{n}_short',sample(change={'KVUMa':n}))
    rates=pd.DataFrame(rates)
    rates.to_csv(ROOT/'rates.csv',index=False)
    comp=pd.DataFrame(out)
    comp.to_csv(ROOT/'comparisons.csv',index=False)
    print(rates.head(6).round(4).to_string(index=False))
    print(comp.round(5).to_string(index=False))
    h=pd.DataFrame([heterogeneity(d,cv) for cv in [.5,1.,1.5,2.]])
    print(h);h.to_csv(ROOT/'heterogeneity.csv',index=False)
    counts=d.groupby(['key','long'])['count'].sum().reset_index()
    table=pd.crosstab(counts.long,counts['count']>0)
    print('by source',table,fisher_exact(table,alternative='greater'))
    # Post-Lin out-of-time check, all Table 1 BHs, count a source at most once.
    a=X[X.period_h<12]
    print('post short',a.n_after.sum(),a.post_10_100.sum(),-np.log(.05)/a.post_10_100.sum())
    for omit in [[],['GRS1915'],['GRS1915','V821Ara']]:
        v=X.drop(omit)
        ct=pd.crosstab(v.period_h>12,v.n_after>0)
        print('post',omit,ct,fisher_exact(ct,alternative='greater'))
    print('original',sum(CENSUS['teff'][k] for k in NINE),sum(CENSUS['events'][k] for k in NINE))
if __name__=='__main__':run()
