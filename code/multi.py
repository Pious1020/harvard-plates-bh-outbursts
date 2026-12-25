"""Second-level search: excess of forced S/N over 45-day windows, null from shuffled dates."""
from bulkrun import *
def z_of(R):
    k=[a for a,v in R.items() if v['status']=='ok' and np.isfinite(v.get('depth',np.nan))];d=pd.DataFrame(dict(key=k,jd=[R[a]['jd'] for a in k],f=[float(R[a]['forced']) for a in k],dep=[float(R[a]['depth']) for a in k],date=[R[a]['date'][:10] for a in k],lim=[float(R[a]['lim']) for a in k],ser=[R[a]['series'] for a in k])).sort_values('jd').reset_index(drop=True)
    # median and spread as a function of plate series class and depth
    g=pd.qcut(d.dep,min(6,max(1,len(d)//60)),duplicates='drop',labels=False) if len(d)>120 else np.zeros(len(d),int)
    d['z']=0.
    for q in np.unique(g):
        m=np.asarray(g==q);md=d.f[m].median();sd=max(.35,1.4826*(d.f[m]-md).abs().median());d.loc[m,'z']=((d.f[m]-md)/sd).clip(-4,8)
    return d
def windows(d,w=45.):
    j=d.jd.values;z=d.z.values;n=len(d);hi=np.searchsorted(j,j+w,'right');cs=np.r_[0,np.cumsum(z)];return (cs[hi]-cs[np.arange(n)])/np.sqrt(hi-np.arange(n)),hi
if __name__=='__main__':
    rng=np.random.default_rng(4)
    for f in sorted(OUT.glob('*.pkl')):
        k=f.stem;d=z_of(pickle.loads(f.read_bytes()))
        if len(d)<20:continue
        best=[]
        for w in (10.,45.):
            W,hi=windows(d,w);nul=[]
            for _ in range(300):
                e=d.copy();e['z']=rng.permutation(d.z.values);nul.append(windows(e,w)[0].max())
            o=np.argsort(-W);sel=[]
            for i in o:
                if all(abs(d.jd[i]-d.jd[q])>60 for q in sel):sel.append(i)
                if len(sel)==3:break
            print(k,'n',len(d),'window',int(w),'| null 95%% %.1f'%np.percentile(nul,95),'|',' ; '.join('%s W=%.1f n=%d p=%.3f [%s]'%(d.date[i],W[i],hi[i]-i,np.mean(np.array(nul)>=W[i]),','.join('%.1f'%x for x in d.f[i:hi[i]].values[:9])) for i in sel),flush=True)
