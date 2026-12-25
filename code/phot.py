"""Forced photometry on DASCH cutouts. Plates are nonlinear, so calibrate a
monotonic curve of instrumental magnitude vs ATLAS g using stars in the cutout."""
import numpy as np,gzip,io,warnings
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import maximum_filter,gaussian_filter
from api import *
warnings.simplefilter('ignore')
_cat={}
def cat(k):
    if k not in _cat:
        c=pd.read_csv(ROOT/'tables'/f'{k}_atlas.csv',low_memory=False)
        c=c[np.isfinite(c.stdmag)].sort_values('stdmag');_cat[k]=c[['ra_deg','dec_deg','stdmag','color']].to_numpy(float)
    return _cat[k]
def load(f):
    h=fits.open(io.BytesIO(gzip.decompress(f.read_bytes())))[0]
    d=h.data.astype(float);return d,h.header
def local_bg(d,x,y,r1,r2):
    x0,y0=int(round(x)),int(round(y));R=int(r2)+1
    s=d[max(0,y0-R):y0+R+1,max(0,x0-R):x0+R+1]
    yy,xx=np.mgrid[max(0,y0-R):max(0,y0-R)+s.shape[0],max(0,x0-R):max(0,x0-R)+s.shape[1]]
    rr=np.hypot(xx-x,yy-y);v=s[(rr>r1)&(rr<r2)&np.isfinite(s)]
    if len(v)<20:return np.nan,np.nan
    m=np.median(v);s_=1.4826*np.median(abs(v-m));v=v[abs(v-m)<3*s_+1e-9]
    return np.median(v),1.4826*np.median(abs(v-np.median(v)))+1e-9
def ap(d,x,y,r,r1,r2):
    b,s=local_bg(d,x,y,r1,r2)
    if not np.isfinite(b):return np.nan,np.nan,np.nan,np.nan
    x0,y0=int(round(x)),int(round(y));R=int(r)+1
    if x0-R<0 or y0-R<0 or x0+R>=d.shape[1] or y0+R>=d.shape[0]:return (np.nan,)*4
    q=d[y0-R:y0+R+1,x0-R:x0+R+1]-b
    yy,xx=np.mgrid[-R:R+1,-R:R+1];m=np.hypot(xx-(x-x0),yy-(y-y0))<=r
    f=q[m].sum();p=np.clip(q,0,None)*m
    cx=(p*xx).sum()/max(p.sum(),1e-9)+x0;cy=(p*yy).sum()/max(p.sum(),1e-9)+y0
    return f,s*np.sqrt(m.sum()),np.hypot(cx-x,cy-y),q[m].max()/s
def measure(k,f,ra,dec,r=None):
    d,h=load(f);w=WCS(h);H=d.shape[0]
    if np.nanstd(d)==0:return None
    # orient so stars are positive
    med=np.nanmedian(d)
    c=cat(k);px,py=w.all_world2pix(c[:,0],c[:,1],0)
    inn=(px>25)&(py>25)&(px<H-26)&(py<H-26)
    # bright isolated reference stars
    P=np.column_stack([px,py,c[:,2]])[inn]
    ref=[]
    for i,(x,y,m) in enumerate(P[:400]):
        dist=np.hypot(P[:,0]-x,P[:,1]-y);near=(dist>0)&(dist<14)&(P[:,2]<m+2.0)
        if not near.any():ref.append(i)
    R=P[ref]
    if len(R)<6:return dict(n=len(R),status='fewrefs')
    sign=np.sign(np.nanmedian([d[int(y)-1:int(y)+2,int(x)-1:int(x)+2].mean()-med for x,y,_ in R[:12]])) or 1
    d=d*sign
    # astrometric residual shift from the brightest refs
    shifts=[]
    for x,y,m in R[:25]:
        x0,y0=int(round(x)),int(round(y));s=d[y0-9:y0+10,x0-9:x0+10]
        g=gaussian_filter(s,1.2);j=np.unravel_index(np.argmax(g),g.shape);b,sd=local_bg(d,x,y,14,22)
        if (g[j]-b)>5*sd:shifts.append((j[1]-9+x0-x,j[0]-9+y0-y))
    sh=np.median(shifts,axis=0) if len(shifts)>3 else np.zeros(2)
    scat=np.median(np.hypot(*(np.array(shifts)-sh).T)) if len(shifts)>3 else np.nan
    if r is None:
        # fwhm estimate from refs
        fw=[]
        for x,y,m in R[:25]:
            x0,y0=int(round(x+sh[0])),int(round(y+sh[1]));s=d[y0-10:y0+11,x0-10:x0+11];b,sd=local_bg(d,x,y,14,22)
            if s.shape!=(21,21):continue
            pk=s[8:13,8:13].max()-b
            if pk>8*sd:fw.append(2*np.sqrt(((s-b)>pk/2).sum()/np.pi))
        fwhm=np.median(fw) if fw else 5.
        r=np.clip(.9*fwhm,2.5,9)
    else:fwhm=np.nan
    r1,r2=r+5,r+14
    F=np.array([ap(d,x+sh[0],y+sh[1],r,r1,r2)[:2] for x,y,_ in R]);snr=F[:,0]/F[:,1]
    good=snr>5
    tx,ty=np.asarray(w.all_world2pix(ra,dec,0),float)+sh
    f0,e0,off,pk=ap(d,tx,ty,r,r1,r2)
    out=dict(n=len(R),ngood=int(good.sum()),fwhm=fwhm*1.44,scat=scat*1.44,shift=np.hypot(*sh)*1.44,snr=f0/e0,peak=pk,off=off*1.44,status='ok')
    if good.sum()>=5:
        x=-2.5*np.log10(F[good,0]);m=R[good,2]
        A=np.column_stack([np.ones_like(x),x-np.median(x)]);W=np.ones(len(x));
        for _ in range(8):
            co=np.linalg.lstsq(A*W[:,None],m*W,rcond=None)[0];res=m-A@co;s=1.4826*np.median(abs(res-np.median(res)))+.02;W=np.sqrt(1/(1+(res/(2*s))**2))
        co[1]=np.clip(co[1],.3,3)
        out['rms']=s;cal=lambda f:co[0]+co[1]*(-2.5*np.log10(max(f,1e-9))-np.median(x))
        out['mag']=cal(f0) if f0>0 else np.nan
        # empirical 50% depth: faintest magnitude with half the reference stars detected
        o=np.argsort(R[:,2]);mm=R[o,2];dd=(snr>4)[o].astype(float)
        dep=np.nan
        for q in np.arange(9,20,.25):
            t=(mm>=q-.4)&(mm<q+.4)
            if t.sum()>=4 and dd[t].mean()>=.5:dep=q
        out['depth']=dep
    X,Y=int(round(tx)),int(round(ty));out['stamp']=d[Y-40:Y+41,X-40:X+41].astype('f4')*1.
    return out
