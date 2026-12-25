from targets import T
from detect import *
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt,sys
def shp(k,s,n,out,sol=0):
    ra,dec=T[k][:2];f=cutout(k,ra,dec,s,n,sol);r=detect(k,f,ra,dec);d,h=load(f);w=WCS(h);d=d-background(d)
    tx,ty=w.all_world2pix(ra,dec,0);S=r['src'];o=np.argsort(S[:,2]);S=S[o]
    q=target(r);print(summary(r));print('dx" dy" mag snr cc explained');print(np.round(np.column_stack([S[:,0]*PX,S[:,1]*PX,S[:,2:6]]),2))
    fig,ax=plt.subplots(3,6,figsize=(15,8));R=20
    # measured pixel centres: recover by local peak near predicted
    it=[('PSF',None)]+[(f"m={x[2]:.2f} cc={x[4]:.2f} ex={int(x[5])}"+(' TARGET' if abs(x[2]-q[2])<1e-3 and abs(x[0]-q[0])<1e-3 else ''),x) for x in S[:17]]
    for a,(t,x) in zip(ax.ravel(),it):
        if x is None:a.imshow(r['psf'],origin='lower',cmap='gray_r')
        else:
            X=x[0]+tx;Y=x[1]+ty;g=gaussian_filter(d,3);x0,y0=int(X),int(Y);b=g[max(0,y0-14):y0+15,max(0,x0-14):x0+15];j=np.unravel_index(np.argmax(b),b.shape);x0,y0=max(0,x0-14)+j[1],max(0,y0-14)+j[0]
            st=d[max(0,y0-R):y0+R+1,max(0,x0-R):x0+R+1];a.imshow(st,origin='lower',cmap='gray_r',vmin=-.1*st.max(),vmax=st.max())
        a.set_title(t,fontsize=9);a.axis('off')
    plt.tight_layout();plt.savefig(out,dpi=60)
if __name__=='__main__':
    k,s,n=sys.argv[1].split(':');shp(k,s,int(n),sys.argv[2])
