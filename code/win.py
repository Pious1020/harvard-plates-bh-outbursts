from bulkrun import *
from look import show
k,a,b,lim=sys.argv[1],sys.argv[2],sys.argv[3],float(sys.argv[4])
e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False);e['lim']=e[['limMagApass','limMagAtlas']].max(axis=1)
e=e[(e.wcssource=='imwcs')&(e.expdate>a)&(e.expdate<b)&(e.lim>lim)].drop_duplicates(['series','platenum','solnum']).sort_values('expdate');print(len(e))
def f(r):
    c=cutout(k,*T[k][:2],r.series,r.platenum,r.solnum)
    if c is None:return r,None
    try:return r,detect(k,c,*T[k][:2],thr=4.)
    except Exception as x:return r,dict(status=repr(x)[:60])
with ThreadPoolExecutor(8) as ex:
    for r,o in ex.map(f,list(e.itertuples())):
        if o is None or o['status']!='ok':print(r.series,r.platenum,str(r.expdate)[:16],'lim',r.lim,o and o['status']);continue
        q=target(o,8.);print(r.series,r.platenum,str(r.expdate)[:16],'exp',r.exptime,'lim',round(r.lim,1),'depth',o['depth'],'forced snr %.1f'%o['forced'],'' if q is None else 'SRC mag %.2f snr %.1f cc %.2f sep %.1f expl %d'%(q[2],q[3],q[4],q[6]*PX,q[5]))
