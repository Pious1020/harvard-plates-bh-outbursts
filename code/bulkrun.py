"""Fetch and search every plate deep enough to show an outburst."""
from targets import T
from detect import *
import sys,pickle,shutil,time
from concurrent.futures import ThreadPoolExecutor,as_completed
OUT=ROOT.parent/'results'/'det';OUT.mkdir(exist_ok=True,parents=True)
def plates(k,margin=0.):
    e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False)
    e['lim']=e[['limMagApass','limMagAtlas']].max(axis=1)
    e=e[(e.wcssource=='imwcs')&(e.lim>T[k][2]+margin)]
    e=e.sort_values('expnum').drop_duplicates(['series','platenum','solnum'])
    e['jd']=pd.DatetimeIndex(pd.to_datetime(e.expdate,utc=True,format='ISO8601',errors='coerce')).to_julian_date()
    return e.sort_values('lim',ascending=False)
def job(k,r):
    key=f'{r.series}{r.platenum:05d}_{r.solnum}'
    try:
        f=cutout(k,*T[k][:2],r.series,r.platenum,r.solnum)
        if f is None:return key,dict(status='nocut'),r
        o=detect(k,f,*T[k][:2])
    except Exception as x:return key,dict(status='err '+repr(x)[:100]),r
    if shutil.disk_usage('/').free<28e9:f.unlink()
    return key,o,r
def run(k,margin,workers):
    p=plates(k,margin);fn=OUT/f'{k}.pkl';res=pickle.loads(fn.read_bytes()) if fn.exists() else {}
    todo=[r for r in p.itertuples() if f'{r.series}{r.platenum:05d}_{r.solnum}' not in res]
    print(k,'plates',len(p),'todo',len(todo),time.strftime('%H:%M:%S'),flush=True);t=time.time()
    with ThreadPoolExecutor(workers) as ex:
        fs=[ex.submit(job,k,r) for r in todo]
        for i,fu in enumerate(as_completed(fs)):
            key,o,r=fu.result();o.update(jd=r.jd,date=r.expdate,series=r.series,plim=r.lim,exptime=r.exptime,expnum=r.expnum);res[key]=o
            if o['status']=='ok':
                q=target(o)
                if q is not None and not q[5] and q[4]>.6:print('  HIT',k,key,str(r.expdate)[:16],'mag',round(float(q[2]),2),'snr',round(float(q[3]),1),'cc',round(float(q[4]),2),'sep',round(float(q[6])*PX,1),'depth',o['depth'],'unexpl',o['nun'],'/',o['nsrc'],flush=True)
            if i%200==199:
                tmp=fn.with_suffix('.tmp');tmp.write_bytes(pickle.dumps(res));tmp.replace(fn);print(k,i+1,len(todo),round((time.time()-t)/(i+1),2),'s/plate',flush=True)
    tmp=fn.with_suffix('.tmp');tmp.write_bytes(pickle.dumps(res));tmp.replace(fn)
    st=pd.Series([v['status'][:6] for v in res.values()]).value_counts().to_dict();print('DONE',k,st,time.strftime('%H:%M:%S'),flush=True)
if __name__=='__main__':
    for a in sys.argv[3:]:run(a,float(sys.argv[2]),int(sys.argv[1]))
