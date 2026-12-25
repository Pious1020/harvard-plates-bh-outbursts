from bulkrun import *
for k in sys.argv[1:]:
    f=OUT/f'{k}.pkl'
    if not f.exists():continue
    R=pickle.loads(f.read_bytes());ok={a:v for a,v in R.items() if v['status']=='ok'};pk=T[k][2]
    dep=np.array([v['depth'] for v in ok.values()]);jd=np.array([v['jd'] for v in ok.values()])
    # false alarm density: unexplained star-like sources at least as deep as peak+1.5, away from target
    n=0;ar=0
    for v in ok.values():
        s=v['src'];u=s[(s[:,5]==0)&(s[:,4]>.75)&(s[:,6]*PX>40)&(s[:,2]<v['depth']-.0)];n+=len(u);ar+=1
    p=n*np.pi*6**2/((835*PX)**2)
    g=np.isfinite(dep)&(dep>=pk+.5);days=np.unique(np.floor(jd[g]))
    print(k,'searched',len(R),'usable',len(ok),'deep enough (>=peak+0.5)',g.sum(),'nights',len(days),'years',round(jd.min()/365.25-4712,0),round(jd.max()/365.25-4712,0),'expected chance star-like coincidences over all plates %.3f'%p)
