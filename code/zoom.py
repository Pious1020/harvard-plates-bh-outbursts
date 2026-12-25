from detect import *
from targets import T
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt,sys
k=sys.argv[1];out=sys.argv[2];L=[(a.split(':')[0],int(a.split(':')[1])) for a in sys.argv[3:]]
ra,dec=T[k][:2];c=pd.read_csv(ROOT/'tables'/f'{k}_atlas.csv',low_memory=False);c['dx']=(c.ra_deg-ra)*3600*np.cos(np.radians(dec));c['dy']=(c.dec_deg-dec)*3600
nc=min(4,len(L));nr=-(-len(L)//nc);fig,ax=plt.subplots(nr,nc,figsize=(5.5*nc,5.8*nr),squeeze=False);e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False)
for a in ax.ravel():a.axis('off')
for a,(s,n) in zip(ax.ravel(),L):
    f=cutout(k,ra,dec,s,n,0);d,h=load(f);d=d-background(d);w=WCS(h);x,y=w.all_world2pix(ra,dec,0);r=detect(k,f,ra,dec,thr=4.);H=42;X,Y=int(round(float(x))),int(round(float(y)));g=gaussian_filter(d,1.5);sd=1.4826*np.median(abs(g-np.median(g)));g=(g-np.median(g))/sd*(1 if g.max()>-g.min() else -1);st=g[Y-H:Y+H+1,X-H:X+H+1]
    a.imshow(st,origin='lower',cmap='gray_r',vmin=-3,vmax=9,extent=[H*PX,-H*PX,-H*PX,H*PX]);q=c[(c.stdmag<17.5)&(abs(c.dx)<58)&(abs(c.dy)<58)]
    a.scatter(q.dx,q.dy,s=200,facecolors='none',edgecolors='c');[a.text(u+2,v+4,f'{m:.1f}',color='b',fontsize=11) for u,v,m in zip(q.dx,q.dy,q.stdmag)];a.scatter([0],[0],s=330,facecolors='none',edgecolors='r')
    q=target(r,9.) if r['status']=='ok' else None;a.set_title(f"{s}{n} {e[(e.series==s)&(e.platenum==n)].expdate.iloc[0][:10]} depth {r.get('depth')}\n"+('no source' if q is None else f'mag {q[2]:.2f}, {q[3]:.1f} sigma, shape {q[4]:.2f}, {q[6]*PX:.1f}"'),fontsize=13)
plt.tight_layout();plt.savefig(out,dpi=50)
