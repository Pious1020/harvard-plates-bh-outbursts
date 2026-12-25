from targets import T
from phot import *
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt,sys
def show(items,out,half=75):
    n=len(items);nc=min(4,n);nr=-(-n//nc);fig,ax=plt.subplots(nr,nc,figsize=(4*nc,4.3*nr),squeeze=False)
    for a in ax.ravel():a.axis('off')
    for a,(k,s,num) in zip(ax.ravel(),items):
        ra,dec,*_=T[k];e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False)
        q=e[(e.series==s)&(e.platenum==num)&(e.wcssource=='imwcs')]
        for sol in q.solnum.unique():
            f=cutout(k,ra,dec,s,num,sol)
            if f is None:continue
            m=measure(k,f,ra,dec);d,h=load(f);tx,ty=WCS(h).all_world2pix(ra,dec,0);x,y=int(tx),int(ty);st=d[y-half:y+half+1,x-half:x+half+1]
            lo,hi=np.percentile(st,[1,99.7]);a.imshow(st,origin='lower',cmap='gray_r',vmin=lo,vmax=hi)
            a.plot([half-14,half-6],[half,half],'r',lw=1);a.plot([half,half],[half+6,half+14],'r',lw=1)
            c=cat(k);cx,cy=WCS(h).all_world2pix(c[:,0],c[:,1],0);z=(abs(cx-x)<half)&(abs(cy-y)<half)&(c[:,2]<(m or {}).get('depth',14)+.3 if m else True)
            a.scatter(cx[z]-x+half,cy[z]-y+half,s=60,facecolors='none',edgecolors='c',lw=.6)
            r=q[q.solnum==sol].iloc[0];a.set_title(f"{k} {s}{num} {str(r.expdate)[:10]}\nmag {m.get('mag',np.nan):.2f} snr {m.get('snr',np.nan):.1f} depth {m.get('depth',np.nan)} off {m.get('off',np.nan):.1f}\" fwhm {m.get('fwhm',np.nan):.1f}",fontsize=9)
            print(k,s,num,r.expdate,{a_:(round(float(b),2) if not isinstance(b,str) else b) for a_,b in m.items() if a_!='stamp'})
            break
    plt.tight_layout();plt.savefig(out,dpi=80);print(out)
if __name__=='__main__':
    show([tuple([*x.split(':')[:2],int(x.split(':')[2])]) for x in sys.argv[2:]],sys.argv[1])
