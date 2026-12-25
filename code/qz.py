from astro import *
from stack import aligned,blank
import contextlib,io
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
k='QZVul';on=[9749,9761,9771,9781,9786,9795];pre=[9182,9415,9552,9567,9609,9613,9665,9674,9695];post=[10506,10525,10555,10581,10597,10619,10649,10689,10728,10780,10860,10861,10886,10911,10912,10913,10929,10964,10965]
P=[]
for n in on:
    for o,mt in ((1,False),(2,False)):
        b=io.StringIO()
        try:
            with contextlib.redirect_stdout(b):p,e=solve(k,'mf',n,order=o,magterm=mt)
            r=detect(k,cutout(k,*T[k][:2],'mf',n,0),*T[k][:2],thr=4.);t=target(r,9.);ph=float(r['fwhm'])/2.355/float(t[3]);P.append((n,o,p[0],p[1],np.hypot(e.mean(),ph)));print(n,'order',o,'E %.2f N %.2f +/- %.2f'%(p[0],p[1],P[-1][4]))
        except Exception as x:print(n,repr(x)[:80])
P=np.array(P)
for o in (1,2):
    q=P[P[:,1]==o];w=1/q[:,4]**2;m=(q[:,2:4]*w[:,None]).sum(0)/w.sum();print('order',o,'mean E %.2f N %.2f +/- %.2f (scatter-based %.2f) ; minus QZ Vul Gaia (.91,.30): %.2f %.2f'%(*m,w.sum()**-.5,q[:,2:4].std(0,ddof=1).mean()/np.sqrt(len(q)),m[0]-.91,m[1]-.30))
G=gaia(k);ra,dec=T[k][:2];G['e']=(G.ra-ra)*3600*np.cos(np.radians(dec));G['n']=(G.dec-dec)*3600;print(G[np.hypot(G.e,G.n)<8][['e','n','phot_g_mean_mag','bp_rp','pmra','pmdec','parallax']].round(2).to_string())
S={}
for lab,L in (('4 months before: %d plates',pre),('8-13 Sep 1925: %d plates',on),('1926: %d plates',post)):
    M=[z[0] for z in (aligned(k,'mf',n,0) for n in L) if z is not None];m=np.sum(M,0)/np.sqrt(len(M));C=m.shape[0]//2;v=m[C-2:C+3,C-2:C+3].max();B=blank(k,m,mlim=17.8);S[lab%len(M)]=m;print(lab%len(M),'stack S/N at BH %.2f | blanks n=%d 99.9%% %.2f max %.2f, n>=BH %d'%(v,len(B),np.percentile(B,99.9),B.max(),(B>=v).sum()))
fig,ax=plt.subplots(1,3,figsize=(15,5.4))
for a,(l,m) in zip(ax,S.items()):
    C=m.shape[0]//2;H=60;a.imshow(m[C-H:C+H+1,C-H:C+H+1],origin='lower',cmap='gray_r',vmin=-3,vmax=12,extent=[H*PX,-H*PX,-H*PX,H*PX]);a.scatter([0],[0],s=600,facecolors='none',edgecolors='r');a.set_title(l)
plt.tight_layout();plt.savefig('../figures/qz_stack.png',dpi=55)
