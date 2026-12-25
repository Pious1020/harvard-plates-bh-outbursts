from detect import *
from targets import T
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
k='GUMus';ra,dec=T[k][:2];c=pd.read_csv(ROOT/'tables'/f'{k}_atlas.csv',low_memory=False)
c['dx']=(c.ra_deg-ra)*3600*np.cos(np.radians(dec));c['dy']=(c.dec_deg-dec)*3600;z=c[np.hypot(c.dx,c.dy)<75].sort_values('stdmag');print(z[['dx','dy','stdmag','color','num_matches']].round(2).to_string())
L=[('b',53658),('b',53572),('b',53574),('b',53501),('b',18865),('a',2390),('mf',8522),('mf',8487)];fig,ax=plt.subplots(2,4,figsize=(20,10.5))
for a,(s,n) in zip(ax.ravel(),L):
    f=cutout(k,ra,dec,s,n,0);d,h=load(f);r=detect(k,f,ra,dec,thr=4.);d=d-background(d);w=WCS(h);x,y=w.all_world2pix(ra,dec,0);H=65;X,Y=int(x),int(y);g=gaussian_filter(d,.8)[Y-H:Y+H+1,X-H:X+H+1]
    a.imshow(g,origin='lower',cmap='gray_r',vmin=-np.percentile(abs(g),60),vmax=np.percentile(g,99.7),extent=[H*PX,-H*PX,-H*PX,H*PX]);sh=r.get('src')
    q=z[z.stdmag<17.4];a.scatter(q.dx,q.dy,s=120,facecolors='none',edgecolors='c');[a.text(u+3,v+5,f'{m:.1f}',color='b') for u,v,m in zip(q.dx,q.dy,q.stdmag)];a.scatter([0],[0],s=160,facecolors='none',edgecolors='r')
    e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False);e=e[(e.series==s)&(e.platenum==n)];a.set_title(f"{s}{n} {e.expdate.iloc[0][:10]} exposures on plate: {e.expnum.nunique()}");
    if r['status']=='ok':
        u=r['src'];u=u[u[:,6]*PX<80];print(s,n,summary(r));print(np.round(np.column_stack([-u[:,0]*PX,u[:,1]*PX,u[:,2:6]]),2))
plt.tight_layout();plt.savefig('../figures/gumus.png',dpi=48)
