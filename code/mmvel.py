from astro import *
from bulkrun import OUT
import pickle
k='MMVel';ra,dec=T[k][:2];G=gaia(k)
def refs(s,n):
    e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False);ep=pd.Timestamp(e[(e.series==s)&(e.platenum==n)].expdate.iloc[0]);yr=ep.year+(ep.dayofyear-1)/365.25;dt=yr-G.ref_epoch
    x=((G.ra-ra)*np.cos(np.radians(dec))*3600+G.pmra.fillna(0)*dt/1e3).values;y=((G.dec-dec)*3600+G.pmdec.fillna(0)*dt/1e3).values
    f=cutout(k,ra,dec,s,n,0);r=detect(k,f,ra,dec);d,h=load(f);d=d-background(d);w=WCS(h);tx,ty=map(float,w.all_world2pix(ra,dec,0));return x,y,r,d,tx,ty
x,y,r,d,tx,ty=refs('b',29873)
def cog(px,py,R=13,frac=.25):
    g=gaussian_filter(d,1.2);x0,y0=int(round(px)),int(round(py));q=g[y0-7:y0+8,x0-7:x0+8];j=np.unravel_index(np.argmax(q),q.shape);x0+=j[1]-7;y0+=j[0]-7;q=g[y0-R:y0+R+1,x0-R:x0+R+1];q=np.where(q>frac*q.max(),q-frac*q.max(),0)
    from scipy.ndimage import label
    l,_=label(q>0);q=q*(l==l[R,R]);yy,xx=np.mgrid[-R:R+1,-R:R+1];return x0+(q*xx).sum()/q.sum(),y0+(q*yy).sum()/q.sum()
t=target(r,9.);res=[]
for frac in (.15,.3,.5,.7):
    L=[]
    for q in r['src']:
        if q[3]<9 or q[4]<.75:continue
        try:c=cog(q[0]+tx,q[1]+ty,frac=frac)
        except Exception:continue
        X,Y=-(c[0]-tx)*PX,(c[1]-ty)*PX;b=(G.phot_g_mean_mag.values<16.3);D=np.hypot(x-X,y-Y);D=np.where(b,D,99);j=np.argmin(D)
        if D[j]<9 and ((np.hypot(x-x[j],y-y[j])<15)&(G.phot_g_mean_mag.values<G.phot_g_mean_mag.values[j]+1.7)).sum()==1:L.append((X,Y,x[j],y[j],q[3]))
    L=np.array(L);c=cog(t[0]+tx,t[1]+ty,frac=frac);X,Y=-(c[0]-tx)*PX,(c[1]-ty)*PX
    for rad in (180,300,600):
        m=np.hypot(L[:,0],L[:,1])<rad;l=L[m]
        if m.sum()<6:continue
        A=np.column_stack([np.ones(m.sum()),l[:,0]/300,l[:,1]/300]);dd=l[:,2:4]-l[:,:2];kp=np.ones(len(l),bool)
        for _ in range(5):co=np.linalg.lstsq(A[kp],dd[kp],rcond=None)[0];rs=dd-A@co;sd=1.4826*np.median(abs(rs[kp]));kp=np.hypot(*rs.T)<3.5*sd+.3
        P=np.array([X,Y])+np.array([1,X/300,Y/300])@co;print('threshold',frac,'radius',rad,'refs',kp.sum(),'rms',rs[kp].std(0).round(2),'source at E %.2f N %.2f ; minus MM Vel (E .72 N .04): %.2f %.2f'%(*P,P[0]-.72,P[1]-.04))
print('MM Vel own proper motion would move it by',-115.1*np.array([-6.06,2.90])/1e3,'arcsec by 1902 (already applied)')
n=a=0
for f in sorted(OUT.glob('*.pkl')):
    for v in pickle.loads(f.read_bytes()).values():
        if v['status']!='ok':continue
        s=v['src'];u=s[(s[:,5]==0)&(s[:,3]>=20)&(s[:,4]>=.92)&(s[:,6]*PX>30)];n+=len(u);a+=1
print('S/N>=20 and shape>=.92 unexplained sources in',a,'plates:',n,'-> expected chance hits within 4 arcsec over the whole programme: %.4f'%(n*np.pi*16/(835*PX)**2))
