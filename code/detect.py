"""Matched-filter source detection on a DASCH cutout.
Returns every star-like source, flagged by whether ATLAS-REFCAT2 explains it, so
that the false-alarm density at blank positions can be measured plate by plate."""
from phot import *
from scipy.signal import fftconvolve
from scipy.ndimage import maximum_filter,median_filter,zoom
PX=1.44
def background(d):
    n=d.shape[0]//16;s=d[:n*16,:n*16].reshape(n,16,n,16).transpose(0,2,1,3).reshape(n,n,-1)
    b=median_filter(np.median(s,axis=2),5,mode='nearest')
    B=zoom(b,16,order=1,mode='nearest',grid_mode=True);P=np.pad(B,((0,d.shape[0]-B.shape[0]),(0,d.shape[1]-B.shape[1])),mode='edge')
    return P
def stamp(d,x,y,R):
    x0,y0=int(round(x)),int(round(y))
    if x0-R<0 or y0-R<0 or x0+R>=d.shape[1] or y0+R>=d.shape[0]:return None
    return d[y0-R:y0+R+1,x0-R:x0+R+1]
def detect(k,f,ra,dec,R=11,thr=6.):
    d,h=load(f);w=WCS(h)
    if not np.isfinite(d).all():d=np.nan_to_num(d,nan=np.nanmedian(d))
    zero=(d==0)
    if np.std(d)==0:return dict(status='blank')
    d=d-background(d);H=d.shape[0];c=cat(k)
    px,py=w.all_world2pix(c[:,0],c[:,1],0);inn=(px>2)&(py>2)&(px<H-3)&(py<H-3);C=np.column_stack([px,py,c[:,2],c[:,3]])[inn]
    tx,ty=np.asarray(w.all_world2pix(ra,dec,0),float)
    # polarity and first smoothing
    sg=np.sign(np.mean(d[abs(d)>4*1.4826*np.median(abs(d))]**3) or 1);
    best=None
    for s in (1.5,2.5,4.):
        g=gaussian_filter(d,s);nz=1.4826*np.median(abs(g-np.median(g)))+1e-9
        pk=(g==maximum_filter(g,9))&(g>5*nz);yy,xx=np.nonzero(pk);v=g[pk]/nz
        o=np.argsort(-v)[:250];P=np.column_stack([xx,yy,v])[o]
        if len(P)<5:continue
        # match brightest detected peaks to brightest stars; find common offset
        B=C[:max(40,min(len(P),160))];dx=P[:,None,0]-B[None,:,0];dy=P[:,None,1]-B[None,:,1];m=np.hypot(dx,dy)<34
        if m.sum()<4:continue
        hh,ex,ey=np.histogram2d(dx[m],dy[m],bins=68,range=[[-34,34]]*2);hs=gaussian_filter(hh,1.)*np.exp(-.5*((np.hypot(*np.meshgrid(ex[:-1]+.5,ey[:-1]+.5,indexing='ij')))/40)**2)
        i=np.unravel_index(np.argmax(hs),hs.shape);cx,cy=ex[i[0]]+.5,ey[i[1]]+.5
        n=(np.hypot(dx-cx,dy-cy)<3).any(axis=0).sum();rnd=len(B)*len(P)*np.pi*9/H**2
        if best is None or n-rnd>best[0]:
            q=np.hypot(dx-cx,dy-cy)<3.5;best=(n-rnd,n,rnd,s,np.median(dx[q]) if q.any() else 0,np.median(dy[q]) if q.any() else 0,P,q,B)
    if best is None or best[0]<max(5,3.5*np.sqrt(best[2])+3):return dict(status='nomatch',n=0 if best is None else int(best[1]))
    _,nm,rnd,s,sx,sy,P,q,B=best
    # PSF template from matched, isolated, non-extreme stars
    ip=np.nonzero(q.any(axis=1))[0];tp=[]
    for i in ip:
        x,y,v=P[i]
        if (np.hypot(P[:,0]-x,P[:,1]-y)<R+3).sum()>1:continue
        st=stamp(d,x,y,R)
        if st is None:continue
        tp.append((v,st/np.sqrt((st**2).sum())))
    if len(tp)<4:return dict(status='nopsf',n=int(nm))
    tp.sort(key=lambda z:-z[0]);tm=np.median([z[1] for z in tp[1:26]],axis=0);tm=tm-np.median(np.r_[tm[0],tm[-1],tm[:,0],tm[:,-1]])
    rr=np.hypot(*np.mgrid[-R:R+1,-R:R+1]);tm=np.where(rr<=R,tm,0);tm/=np.sqrt((tm**2).sum())
    fwhm=2*np.sqrt((tm>tm.max()/2).sum()/np.pi)
    core=rr<=min(R,max(3.,1.1*fwhm))
    mf=fftconvolve(d,tm[::-1,::-1],mode='same');nz=1.4826*np.median(abs(mf-np.median(mf)))+1e-9;S=(mf-np.median(mf))/nz
    pk=(S==maximum_filter(S,2*int(max(2,fwhm/2))+1))&(S>thr);yy,xx=np.nonzero(pk);snr=S[pk]
    keep=(xx>R)&(yy>R)&(xx<H-R-1)&(yy<H-R-1);xx,yy,snr=xx[keep],yy[keep],snr[keep]
    cc=[]
    for x,y in zip(xx,yy):
        st=stamp(d,x,y,R);a=st[core]-st[core].mean();b=tm[core]-tm[core].mean();cc.append((a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum()+1e-30))
    cc=np.array(cc);X=np.column_stack([xx-sx,yy-sy])
    # astrometric scatter of the brightest matches, allowing a linear distortion
    def near(pts,mag):
        D=np.hypot(C[:,0][None]-pts[:,0][:,None],C[:,1][None]-pts[:,1][:,None]);return D
    if len(X)==0:return dict(status='nosrc')
    D=near(X,None);j=np.argmin(D+np.clip(C[:,2]-13,0,6)[None]*1.2,axis=1);sep=D[np.arange(len(X)),j]
    use=(sep<4.5)&(snr>8)
    if use.sum()>=8:
        A=np.column_stack([np.ones(use.sum()),X[use]-H/2]);dxy=C[j[use],:2]-X[use]
        for _ in range(4):
            co=np.linalg.lstsq(A,dxy,rcond=None)[0];r=np.hypot(*(dxy-A@co).T);g=r<max(1.,3*np.median(r))
            if g.sum()<7:break
            A,dxy=A[g],dxy[g]
        X=X+np.column_stack([np.ones(len(X)),X-H/2])@co;scat=np.median(r)
        D=near(X,None);j=np.argmin(D+np.clip(C[:,2]-13,0,6)[None]*1.2,axis=1);sep=D[np.arange(len(X)),j]
    else:scat=1.5
    rad=np.clip(max(3*scat,.45*fwhm),2.,6.)
    # magnitude scale from isolated matches
    use=(sep<rad)&(cc>.6)&(C[j,2]>7);
    if use.sum()<5:return dict(status='nocal',n=int(use.sum()))
    lx=np.log10(snr[use]);m=C[j[use],2];deg=1;W=np.ones(len(m));
    for _ in range(10):
        co=np.polyfit(lx,m,deg,w=np.sqrt(W));res=m-np.polyval(co,lx);sd=1.4826*np.median(abs(res-np.median(res)))+.03;W=1/(1+(res/(2*sd))**2)
    co[0]=np.clip(co[0],-4.,-.6);co[1]=np.median(m-co[0]*lx);mag=np.polyval(co,np.log10(snr))
    lim=np.polyval(co,np.log10(thr))
    # explained if any catalogue star within rad could plausibly make this source
    ex=((D<rad*1.35)&(C[:,2][None]<mag[:,None]+1.6)).any(axis=1)|((D<fwhm*1.2)&(C[:,2][None]<mag[:,None]-1.)).any(axis=1)
    td=np.hypot(X[:,0]-tx,X[:,1]-ty)
    src=np.column_stack([X[:,0]-tx,X[:,1]-ty,mag,snr,cc,ex,td]).astype('f4')
    # forced value at the target
    Tx,Ty=tx+sx,ty+sy
    fx=S[max(0,int(Ty)-2):int(Ty)+4,max(0,int(Tx)-2):int(Tx)+4].max()
    # recovery of catalogue stars near the limit
    dep=np.nan;dm=D.min(axis=0)<rad
    o=(C[:,0]>R+3)&(C[:,1]>R+3)&(C[:,0]<H-R-4)&(C[:,1]<H-R-4)
    for t in np.arange(9.,19.,.25):
        z=o&(abs(C[:,2]-t)<.5)
        if z.sum()>=4 and dm[z].mean()>=.5:dep=t
    x0,y0=int(round(Tx)),int(round(Ty));st=d[y0-30:y0+31,x0-30:x0+31].astype('f4')
    return dict(status='ok',n=int(use.sum()),fwhm=fwhm*PX,scat=scat*PX,rad=rad*PX,calrms=sd,lim=lim,depth=dep,forced=fx,nsrc=len(X),nun=int((~ex).sum()),src=src,stamp=st,psf=tm.astype('f4'),shift=float(np.hypot(sx,sy)*PX))
def summary(r):return {a:(round(float(b),2) if not isinstance(b,str) else b) for a,b in r.items() if a not in('src','stamp','psf')}
def target(r,rad=None):
    s=r['src'];q=s[(s[:,6]*PX<=(rad or max(5.,r['rad'])))];return q[np.argmax(q[:,3])] if len(q) else None
if __name__=='__main__':
    from targets import T;import sys,time
    for a in sys.argv[1:]:
        k,s,n=a.split(':')[:3];sol=int(a.split(':')[3]) if a.count(':')==3 else 0
        f=cutout(k,*T[k][:2],s,int(n),sol);t=time.time()
        if f is None:print(a,'no cutout');continue
        r=detect(k,f,*T[k][:2]);print(a,summary(r),round(time.time()-t,2))
        if r['status']=='ok':
            q=target(r);print('   TARGET',None if q is None else dict(zip(['dx','dy','mag','snr','cc','explained','sep'],np.round(q,2))))
            u=r['src'][r['src'][:,5]==0];g=u[u[:,4]>.7];print('   unexplained',len(u),'starlike',len(g),'brighter than target',0 if q is None else int((g[:,2]<=q[2]+.2).sum()))
