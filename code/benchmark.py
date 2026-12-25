"""Check power-law hypotheses, without optimizing an orbital period boundary."""
import pandas as pd
from extension import ROOT,U,SAMPLE,SEVEN,SIX,sample,inclusive,slope

def run():
    cases={'base':inclusive(),'plates':inclusive(hard=[]),'bat':inclusive(phot=[]),
           '7':inclusive(phot=SEVEN),'6':inclusive(phot=SIX,hard=SIX),
           'multi':sample(),'multi_plate':sample(hard=[]),
           'both_except_gro_v404':inclusive(drop=['V1033Sco','V404Cyg'])}
    for k in SAMPLE.index[:9]:
        cases['omit_'+k]=inclusive(drop=[k])
    for case in U.case.unique():
        if case!='base':cases[case]=inclusive(case)
    for k in ['V1033Sco','J1820','MMVel']:
        d=inclusive()
        d.loc[(d.key==k)&(d.survey=='opt'),'count']-=1
        cases['discount_'+k]=d
    out=[]
    for name,g in cases.items():
        out.append(dict(case=name,**slope(g,True)))
    b=pd.DataFrame(out)
    b.to_csv(ROOT/'power_tests.csv',index=False)
    print(b.to_string(index=False))
if __name__=='__main__':run()
