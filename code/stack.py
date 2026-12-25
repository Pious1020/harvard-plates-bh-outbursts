"""Independent test: stack all other plates near the epoch, compare the BH position with blank positions."""
from bulkrun import *
from scipy.signal import fftconvolve
def snmap(k,s,n,sol=0):
    ra,dec=T[k][:2];f=cutout(k,ra,dec,s,n,sol)
    if f is None:return None
    r=detect(k,f,ra,dec,thr=4.)
    if r['status']!='ok':return None
    d,h=load(f);d=np.nan_to_num(d,nan=np.nanmedian(d));sg=1;d=d-background(d);tm=r['psf'];mf=fftconvolve(d,tm[::-1,::-1],mode='same');nz=1.4826*np.median(abs(mf-np.median(mf)));S=(mf-np.median(mf))/nz
    w=WCS(h);x,y=w.all_world2pix(ra,dec,0)
    # residual shift measured from catalogue matches
    c=cat(k);cx,cy=w.all_world2pix(c[:,0],c[:,1],0);src=r['src'];u=src[src[:,5]==1]
    return S,r,(float(x),float(y))
def shift_of(k,f_r):return f_r
def aligned(k,s,n,sol=0):
    z=snmap(k,s,n,sol)
    if z is None:return None
    S,r,(x,y)=z;c=cat(k);f=cutout(k,*T[k][:2],s,n,sol);d,h=load(f);w=WCS(h);cx,cy=w.all_world2pix(c[:,0],c[:,1],0);H=S.shape[0]
    g=(cx>20)&(cy>20)&(cx<H-20)&(cy<H-20)&(c[:,2]<r['lim']+.3);P=[]
    for a,b in zip(cx[g],cy[g]):
        x0,y0=int(round(a)),int(round(b));q=S[y0-12:y0+13,x0-12:x0+13];j=np.unravel_index(np.argmax(q),q.shape)
        if q[j]>5:P.append((x0-12+j[1]-a,y0-12+j[0]-b))
    if len(P)<8:return None
    P=np.array(P);sh=np.median(P,0);from scipy.ndimage import shift as sft
    return sft(S,(-sh[1],-sh[0]),order=1,mode='nearest'),r
def combine(k,items):
    num=0;den=0;used=[]
    for s,n,sol in items:
        z=aligned(k,s,n,sol)
        if z is None:continue
        S,r=z;a=10**(.4*(min(r['lim'],(r['depth'] if np.isfinite(r['depth']) else 12)+.5)-14));num=num+a*S;den+=a*a;used.append((f'{s}{n}',round(float(min(r['lim'],(r['depth'] if np.isfinite(r['depth']) else 12)+.5)),2)))
    return (num/np.sqrt(den),used) if used else (None,[])
def blank(k,M,rad=9,mlim=17.3,step=5):
    H=M.shape[0];c=cat(k);f=next((ROOT/'cut'/k).glob('*.fits.gz'));d,h=load(f);w=WCS(h);cx,cy=w.all_world2pix(c[:,0],c[:,1],0);b=c[:,2]<mlim;out=[]
    from scipy.spatial import cKDTree
    t=cKDTree(np.column_stack([cx[b],cy[b]]));B=c[:,2]<13;tb=cKDTree(np.column_stack([cx[B],cy[B]]))
    for y in range(40,H-40,step):
        for x in range(40,H-40,step):
            if t.query((x,y))[0]>rad and tb.query((x,y))[0]>28:out.append(M[y-1:y+2,x-1:x+2].max())
    return np.array(out)
if __name__=='__main__':
    k=sys.argv[1];a,b=sys.argv[2],sys.argv[3];excl=sys.argv[4].split(',') if len(sys.argv)>4 else []
    e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False);e['lim']=e[['limMagApass','limMagAtlas']].max(axis=1)
    e=e[(e.wcssource=='imwcs')&(e.lim>12.8)&(e.expdate>a)&(e.expdate<b)].drop_duplicates(['series','platenum','solnum']);it=[(r.series,r.platenum,r.solnum) for r in e.itertuples() if f'{r.series}{r.platenum}' not in excl]
    M,u=combine(k,it);c=M.shape[0]//2;v=M[c-2:c+3,c-2:c+3];ra,dec=T[k][:2];v1=M[c-1:c+2,c-1:c+2].max();B=blank(k,M)
    print(k,a,b,'plates used',len(u),u);print('stack S/N at BH %.2f ; blank positions n=%d median %.2f sd %.2f 99%% %.2f max %.2f ; fraction >= BH: %.4f'%(v1,len(B),np.median(B),B.std(),np.percentile(B,99),B.max(),np.mean(B>=v1)))
    np.save(ROOT.parent/'results'/f'stack_{k}_{a}.npy',M)
