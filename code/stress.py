"""Period-correlated template errors and contamination. Results conditional on fixed event lists."""
import numpy as np
import pandas as pd
from extension import inclusive, slope, exact, U, ROOT
from inference import P
def run():
    def with_templates(short,long,hard_short='BAT_10_100',hard_long='BAT_10_100'):
        a=inclusive(short,bat=hard_short)
        b=inclusive(long,bat=hard_long)
        assert (a.key==b.key).all()
        a.loc[a.long,'years']=b.years[a.long]
        return a
    cases={'base':inclusive(),'blue_ignored':inclusive('ignore_color'),
        'short_fast_long_slow':with_templates('fast','slow'),
        'short_slow_long_fast':with_templates('slow','fast'),
        'short_faint_long_bright':with_templates('faint','bright'),
        'short_bright_long_faint':with_templates('bright','faint'),
        'BAT_10d60':inclusive(bat='BAT_10_60'),'BAT_30d100':inclusive(bat='BAT_30_100'),
        'BAT_5d100':inclusive(bat='BAT_5_100'),
        'adverse_duration':with_templates('fast','slow','BAT_5_100','BAT_30_100'),
        'drop_anchors':inclusive(drop=['V1033Sco','V404Cyg'])}
    for name,keys in [('discount_GRO_1934',['V1033Sco','J1820']),('discount_GRO',['V1033Sco']),
                      ('discount_MM',['MMVel'])]:
        a=inclusive()
        a.loc[(a.survey=='opt')&a.key.isin(keys),'count']-=1
        cases[name]=a
    out=[]
    for k,d in cases.items():
        s=d[~d.long];l=d[d.long]
        ans=dict(case=k,short_opt=s.years[s.survey=='opt'].sum(),long_opt=l.years[l.survey=='opt'].sum(),
            short_bat=s.years[s.survey=='bat'].sum(),long_bat=l.years[l.survey=='bat'].sum(),
            **slope(d),p_sqrt=slope(d,True)['tail_at_-0.5'],RR=exact(d)['estimate'])
        out.append(ans)
        print(k,*[round(ans[c],5) for c in ('estimate','lower','upper','p_two','p_sqrt','RR')],flush=True)
    pd.DataFrame(out).to_csv(ROOT/'stress.csv',index=False)
if __name__=='__main__':run()
