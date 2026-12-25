from multi import *
from targets import T
rng=np.random.default_rng(11);rows=[];tot=ok=0
for k in T:
    f=OUT/f'{k}.pkl'
    if not f.exists():continue
    R=pickle.loads(f.read_bytes());tot+=len(R);ok+=sum(v['status']=='ok' for v in R.values());d=z_of(R)
    if len(d)<8:continue
    W,hi=windows(d,45.);nul=[]
    for _ in range(400):
        z=rng.permutation(d.z.values);c=np.r_[0,np.cumsum(z)];n=len(d);nul.append(((c[hi]-c[np.arange(n)])/np.sqrt(hi-np.arange(n))).max())
    nul=np.array(nul);o=np.argsort(-W);sel=[]
    for i in o:
        if all(abs(d.jd[i]-d.jd[q])>60 for q in sel):sel.append(i)
        if len(sel)==5:break
    for i in sel:
        keys=d.key[i:hi[i]].tolist();srcs=[target(R[a],6.) for a in keys];det=sum(1 for s in srcs if s is not None and not s[5] and s[4]>.6)
        rows.append((k,d.date[i],W[i],hi[i]-i,np.mean(nul>=W[i]),det,d.f[i:hi[i]].round(1).tolist()[:9]))
r=pd.DataFrame(rows,columns=['target','start','W','plates','p','star_like','fS/N']);print('plates searched',tot,'usable',ok);pd.set_option('display.width',220,'display.max_colwidth',75);print(r[(r.p<.03)|((r.star_like>0)&(r['fS/N'].map(max)>6))].sort_values('W',ascending=False).to_string())
r.to_csv(OUT.parent/'windows.csv',index=False)
