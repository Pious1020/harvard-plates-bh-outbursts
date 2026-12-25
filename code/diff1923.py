from stack import *
from multi import z_of
from concurrent.futures import ProcessPoolExecutor
k='GUMus';its=[('b',53498),('b',53501),('b',53526),('am',16197),('b',53562),('b',53572),('b',53574),('b',53658),('am',16258)]
R=pickle.loads((OUT/f'{k}.pkl').read_bytes())
def al(a):
    try:z=aligned(k,a[0],a[1],a[2] if len(a)>2 else 0)
    except Exception:return None
    return None if z is None else z[0].astype('f4')
if __name__=='__main__':
    ev=[R[f'{s}{n:05d}_0'] for s,n in its];rng=np.random.default_rng(2);pool={}
    for a,v in R.items():
        if v['status']=='ok' and v['date'][:4] not in('1923','1991','1897') and np.isfinite(v['depth']):pool.setdefault(v['series'],[]).append((float(v['depth']),float(v['fwhm']),a))
    ctl=[]
    for (s,n),v in zip(its,ev):
        # matched controls: same series, closest in depth and image width
        q=sorted(pool[s],key=lambda t:abs(t[0]-v['depth'])/.4+abs(np.log(t[1]/v['fwhm']))/.25)[:14];ctl.append([(s,int(t[2].split('_')[0][len(s):]),int(t[2].split('_')[1])) for t in q])
    allp=sorted({x for l in ctl for x in l});print('control plates',len(allp),flush=True)
    with ProcessPoolExecutor(4) as ex:M=dict(zip(allp,ex.map(al,allp)));E=list(ex.map(al,its))
    c=cat(k);H=E[0].shape[0];f=next((ROOT/'cut'/k).glob('*.fits.gz'));d,h=load(f);w=WCS(h);cx,cy=w.all_world2pix(c[:,0],c[:,1],0)
    from scipy.spatial import cKDTree
    t=cKDTree(np.column_stack([cx[c[:,2]<14.8],cy[c[:,2]<14.8]]));C=H//2;pts=[(C,C)]+[(x,y) for y in range(40,H-40,6) for x in range(40,H-40,6) if t.query((x,y))[0]>14 and np.hypot(x-C,y-C)>25]
    mf={id(m):maximum_filter(m,3) for m in list(M.values())+E if m is not None};xs=np.array([p[0] for p in pts]);ys=np.array([p[1] for p in pts]);Z=[]
    for e,l in zip(E,ctl):
        A=np.array([mf[id(M[x])][ys,xs] for x in l if M[x] is not None]);md=np.median(A,0);D=mf[id(e)][ys,xs]-md;sd=1.4826*np.median(abs(D-np.median(D)));Z.append(np.clip((D-np.median(D))/sd,-4,5))
    Z=np.array(Z);print('per-plate difference z at BH',dict(zip([f'{a}{b}' for a,b in its],Z[:,0].round(1))))
    for lab,q in (('all 9',range(9)),('without 53658',[i for i in range(9) if i!=7]),('without the 3 best',[0,1,2,3,4,8])):
        S=Z[list(q)].sum(0)/np.sqrt(len(list(q)));print(lab,'BH %.2f | %d other positions: 99.9%% %.2f max %.2f | number >= BH: %d'%(S[0],len(S)-1,np.percentile(S[1:],99.9),S[1:].max(),(S[1:]>=S[0]).sum()))
