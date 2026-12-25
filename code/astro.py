"""Plate astrometry against Gaia with proper motions rewound to the plate epoch."""
from detect import *
from targets import T
import requests,sys
from scipy.optimize import least_squares
def gaia(k,rad=.17,g=17.):
    f=ROOT/'tables'/f'{k}_gaia.csv'
    if not f.exists():
        ra,dec=T[k][:2];q="SELECT source_id,ra,dec,parallax,pmra,pmra_error,pmdec,pmdec_error,ref_epoch,phot_g_mean_mag,phot_bp_mean_mag,bp_rp,ruwe FROM {}.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%f,%f,%f)) AND (phot_g_mean_mag<%f OR 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%f,%f,0.004)))"%(ra,dec,rad,g,ra,dec)
        for host,rel in (('https://gea.esac.esa.int/tap-server/tap/sync','gaiadr4'),('https://gaia.aip.de/tap/sync','gaiadr3'),('https://gaia.ari.uni-heidelberg.de/tap/sync','gaiadr3'),('https://gea.esac.esa.int/tap-server/tap/sync','gaiadr3')):
            try:
                r=requests.post(host,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q.format(rel)),timeout=100)
                if r.ok and r.text.startswith('source_id'):f.write_text(r.text);print(k,rel,r.text.count('\n'));break
                print(host,rel,r.status_code,r.text[:80].replace('\n',' '))
            except Exception as e:print(host,repr(e)[:90])
    return pd.read_csv(f)
def solve(k,s,n,sol=0,verbose=True,order=2,magterm=True):
    ra,dec=T[k][:2];G=gaia(k);e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False);ep=e[(e.series==s)&(e.platenum==n)].expdate.iloc[0];yr=pd.Timestamp(ep).year+(pd.Timestamp(ep).dayofyear-1)/365.25
    dt=yr-G.ref_epoch;x=(G.ra-ra)*np.cos(np.radians(dec))*3600+G.pmra.fillna(0)*dt/1e3;y=(G.dec-dec)*3600+G.pmdec.fillna(0)*dt/1e3
    f=cutout(k,ra,dec,s,n,sol);r=detect(k,f,ra,dec,thr=6.);d,h=load(f);d=d-background(np.nan_to_num(d,nan=np.nanmedian(d)));w=WCS(h);tx,ty=w.all_world2pix(ra,dec,0);src=r['src'];R=11;tm=r['psf']
    rr=np.hypot(*np.mgrid[-R:R+1,-R:R+1])
    def cen(px,py):
        # template-shift fit on the raw image
        x0,y0=int(round(px)),int(round(py));q=gaussian_filter(d,1.)[max(0,y0-7):y0+8,max(0,x0-7):x0+8];j=np.unravel_index(np.argmax(q),q.shape);x0,y0=max(0,x0-7)+j[1],max(0,y0-7)+j[0];st=stamp(d,x0,y0,R+3)
        if st is None:return None
        from scipy.ndimage import shift as sft
        P=np.pad(tm,3)
        def f_(p):return ((p[0]*sft(P,(p[2],p[1]),order=1)+p[3]-st)*(np.hypot(*np.mgrid[-R-3:R+4,-R-3:R+4])<R)).ravel()/st.std()
        z=least_squares(f_,[max(st.max(),1)/tm.max(),0,0,0],x_scale=[st.max()/tm.max()+1e-9,1,1,st.std()]);return x0+z.x[1],y0+z.x[2],z.cost
    # detected positions in arcsec (RA offset east positive)
    L=[];b=(G.phot_g_mean_mag<r['lim']+.6).values;gx,gy=x[b].values,y[b].values;gm=G.phot_g_mean_mag[b].values
    for q in src:
        if q[3]<8 or q[4]<.7:continue
        c=cen(q[0]+float(tx),q[1]+float(ty))
        if c is None:continue
        X,Y=-(c[0]-float(tx))*PX,(c[1]-float(ty))*PX;D=np.hypot(gx-X,gy-Y);j=np.argmin(D);iso=(np.hypot(gx-gx[j],gy-gy[j])<12).sum()==1
        if D[j]<9 and iso:L.append((X,Y,gx[j],gy[j],q[3],gm[j]))
    L=np.array(L);t=target(r,9.)
    c=cen(t[0]+float(tx),t[1]+float(ty));X,Y=-(c[0]-float(tx))*PX,(c[1]-float(ty))*PX
    m=np.median(L[:,2:4]-L[:,:2],0);g=np.hypot(*(L[:,2:4]-L[:,:2]-m).T)<6;L=L[g];lt=np.log10(t[3]);B=lambda X,Y,S=None:np.column_stack([np.ones_like(X),X/300,Y/300]+([X*X/9e4,X*Y/9e4,Y*Y/9e4] if order==2 else [])+([] if S is None or not magterm else [np.log10(S)-lt]))
    keep=np.ones(len(L),bool)
    for _ in range(6):
        A=B(L[keep,0],L[keep,1],L[keep,4]);co=np.linalg.lstsq(A,L[keep,2:4]-L[keep,:2],rcond=None)[0];res=L[:,2:4]-L[:,:2]-B(L[:,0],L[:,1],L[:,4])@co;sd=1.4826*np.median(abs(res[keep]));keep=np.hypot(*res.T)<3.2*max(sd,.3)
    rms=np.sqrt((res[keep]**2).mean(0));A1=B(np.array([X]),np.array([Y]),np.array([t[3]]));AA=B(L[keep,0],L[keep,1],L[keep,4]);cv=np.linalg.inv(AA.T@AA);fit=np.sqrt((A1@cv@A1.T)[0,0])*rms;P=np.array([X,Y])+(A1@co)[0];snr=t[3];ec=np.hypot(rms,fit)
    print(f'{k} {s}{n} {ep[:10]} mag slope {co[-1].round(2) if magterm else 0} S/N range refs {L[keep,4].min():.0f}-{L[keep,4].max():.0f} target {t[3]:.0f}: refs {keep.sum()} rms {rms.round(2)}"  source at E {P[0]:+.2f} N {P[1]:+.2f} from BH, error {ec.round(2)}"  ({np.sqrt(((P/ec)**2).sum()):.1f} sigma in 2D)')
    z=G.assign(x=x,y=y);z=z[np.hypot(z.x-P[0],z.y-P[1])<5.5];
    for q in z.itertuples():print('    Gaia G=%.2f bp_rp=%.2f at E %+.2f N %+.2f (epoch %.1f)  distance to source %.2f" = %.1f sigma'%(q.phot_g_mean_mag,q.bp_rp,q.x,q.y,yr,np.hypot(q.x-P[0],q.y-P[1]),np.sqrt((((np.array([q.x,q.y])-P)/ec)**2).sum())))
    return P,ec
if __name__=='__main__':
    for a in sys.argv[1:]:
        k,s,n=a.split(':');
        try:
            for o,mt in ((2,True),(1,True),(1,False)):print('order',o,'magterm',mt);solve(k,s,int(n),order=o,magterm=mt)
        except Exception as ex:print(a,repr(ex)[:200])
