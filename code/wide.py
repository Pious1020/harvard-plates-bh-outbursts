from look import *
def big(k,items,out,half=130,step=3,magmax=14.2):
    n=len(items);nc=3;nr=-(-n//nc);fig,ax=plt.subplots(nr,nc,figsize=(6*nc,6.3*nr),squeeze=False)
    for a in ax.ravel():a.axis('off')
    ra,dec,*_=T[k];e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False)
    for a,(s,num) in zip(ax.ravel(),items):
        q=e[(e.series==s)&(e.platenum==num)&(e.wcssource=='imwcs')]
        for sol in sorted(q.solnum.unique()):
            f=cutout(k,ra,dec,s,num,sol)
            if f is None:print('no',s,num,sol);continue
            d,h=load(f);m=measure(k,f,ra,dec) or {};tx,ty=WCS(h).all_world2pix(ra,dec,0);x,y=int(tx),int(ty)
            st=gaussian_filter(d,1.)[y-half:y+half+1,x-half:x+half+1];lo,hi=np.percentile(st,[2,99.6])
            a.imshow(st,origin='lower',cmap='gray_r',vmin=lo,vmax=hi)
            c=cat(k);cx,cy=WCS(h).all_world2pix(c[:,0],c[:,1],0);z=(abs(cx-x)<half)&(abs(cy-y)<half)&(c[:,2]<magmax)
            for u,v,g,col in zip(cx[z]-x+half,cy[z]-y+half,c[z,2],c[z,3]):
                a.scatter(u,v,s=90,facecolors='none',edgecolors='c',lw=.7);a.text(u+5,v+5,f'{g:.1f}',color='b',fontsize=8)
            a.plot([half-22,half-9],[half,half],'r',lw=1.4);a.plot([half,half],[half+9,half+22],'r',lw=1.4)
            r=q[q.solnum==sol].iloc[0];a.set_title(f"{s}{num} s{sol} {str(r.expdate)[:16]} lim {r.limMagAtlas} \nmag {m.get('mag',np.nan):.2f} snr {m.get('snr',np.nan):.1f} off {m.get('off',np.nan):.1f}\"",fontsize=10)
            print(s,num,sol,r.expdate,{a_:(round(float(b),2) if not isinstance(b,str) else b) for a_,b in m.items() if a_!='stamp'})
            break
    plt.tight_layout();plt.savefig(out,dpi=60);print(out)
if __name__=='__main__':
    big(sys.argv[1],[(x.split(':')[0],int(x.split(':')[1])) for x in sys.argv[3:]],sys.argv[2])
