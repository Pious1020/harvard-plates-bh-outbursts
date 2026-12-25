"""Selection with single plates, robustness tests and independent BAT source counts."""
import numpy as np, pandas as pd
from scipy.stats import binomtest, fisher_exact, binom
from scipy.stats.contingency import odds_ratio
from inference import ROOT, SAMPLE, SEVEN, SIX, NINE, X, P, sample, poisson, exact, slope, heterogeneity

U=pd.read_csv(ROOT/'union.csv')
def inclusive(case='base',perfect=False,**kw):
    d=sample(**kw)
    v=U[U.case==case].set_index('key')
    optical=d.survey=='opt'
    if not optical.any(): return d
    d.loc[optical,'years']=d.key[optical].map(v.perfect_centroid if perfect else v.years)
    d.loc[optical,'count']=d.key[optical].map(v['count'])
    return d

def bat_tests():
    out=[]
    for era,cut in [('BAT',53414),('post',57901)]:
        for revision in [False,True]:
            for skip in [('GRS1915',),('GRS1915','V821Ara'),('GRS1915','MMVel')]:
                a=X[(X.disc_mjd<cut)&~X.index.isin(skip)].copy()
                if revision:a.loc['V2293Oph','period_h']=6.7
                e='n_after' if era=='post' else 'n_full'
                resp=a[e]>0
                long=a.period_h>12.
                b=pd.crosstab(long,resp).to_numpy()
                ci=odds_ratio(b).confidence_interval()
                vals={}
                for name,q in [('short',~long),('long',long)]:
                    n=q.sum()
                    k=resp[q].sum()
                    lo,hi=binomtest(k,n).proportion_ci()
                    yrs=a.loc[q,era+'_10_100'].sum()
                    vals.update({name+'_n':n,name+'_k':k,name+'_lo':lo,name+'_hi':hi,
                                 name+'_sources':' '.join(a.index[resp&q]),name+'_years':yrs,
                                 name+'_rate_upper_if_zero':-np.log(.05)/yrs if not k else np.nan})
                out.append(dict(era=era,revision=revision,omit=' '.join(skip),**vals,OR=fisher_exact(b).statistic,
                    condOR=odds_ratio(b).statistic,lower=ci.low,upper=ci.high,p_two=fisher_exact(b).pvalue,
                    p_high=fisher_exact(b,alternative='greater').pvalue))
    df=pd.DataFrame(out)
    df.to_csv(ROOT/'bat_by_source.csv',index=False)
    print(df[['era','revision','omit','short_n','short_k','long_n','long_k','p_two']].round(5).to_string(index=False))
    return df

def run():
    d=inclusive()
    d.to_csv(ROOT/'inclusive_sample.csv',index=False)
    out=[];rates=[];quiet=[]
    def add(name,a,do_slope=False):
        out.append(dict(case=name,model='ratio',**exact(a)))
        if do_slope:out.append(dict(case=name,model='slope',events=a['count'].sum(),long=a['count'][a.long].sum(),**slope(a)))
    for name in U.case.unique():
        b=inclusive(name)
        add(name,b,name=='base')
        opt=b[b.survey=='opt']
        rates.append(dict(case=name,**poisson(opt['count'].sum(),opt.years.sum())))
    add('perfect_centroid',inclusive(perfect=True))
    add('plates_only',inclusive(hard=[]),True)
    add('overlap_7',inclusive(phot=SEVEN),True)
    add('overlap_6',inclusive(phot=SIX,hard=SIX))
    add('lin_ext_6',inclusive(phot=SIX,hard=SIX,lin=True))
    add('lin_ext_9',inclusive(hard=SIX,lin=True),True)
    add('omit_higher_crowding',inclusive(drop=['V1033Sco']))
    for name in ['MMVel','KVUMa','V1033Sco','J1820']:
        b=d.copy()
        b.loc[(b.key==name)&(b.survey=='opt'),'count']-=1
        add('discount_'+name,b)
    for name in NINE:
        add('omit_'+name,inclusive(drop=[name]))
    for name,a in [('multi',sample()),('inclusive',d)]:
        u=a[a.survey=='opt']
        t=u.years.sum();n=u['count'].sum()
        # Conditional allocation among all objects under one optical rate.
        for g in u.itertuples():
            quiet.append(dict(branch=name,key=g.key,years=g.years,observed=g.count,
                          expected=n*g.years/t,Pr_zero=(1-g.years/t)**n,
                          lower_tail=binom.cdf(g.count,n,g.years/t)))
    for name,b in [('short',d[(d.survey=='opt')&~d.long]),('long',d[(d.survey=='opt')&d.long])]:
        rates.append(dict(case=name,**poisson(b['count'].sum(),b.years.sum())))
    rates.append(dict(case='discount_MMVel',**poisson(7,d.years[d.survey=='opt'].sum())))
    pd.DataFrame(quiet).to_csv(ROOT/'quiet.csv',index=False)
    pd.DataFrame(rates).to_csv(ROOT/'inclusive_rates.csv',index=False)
    pd.DataFrame(out).to_csv(ROOT/'inclusive_comparisons.csv',index=False)
    pd.DataFrame([heterogeneity(d,c) for c in [.5,1.,1.5,2.]]).to_csv(ROOT/'inclusive_heterogeneity.csv',index=False)
    print(pd.DataFrame(rates).round(4).to_string(index=False))
    print(pd.DataFrame(out).round(4).to_string(index=False))
    bat_tests()

if __name__=='__main__':run()
