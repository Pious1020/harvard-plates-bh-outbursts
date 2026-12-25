from multi import *
from stack import aligned
k='V821Ara';R=pickle.loads((OUT/f'{k}.pkl').read_bytes());d=z_of(R);d['yr']=d.date.str[:4].astype(int);g=d[d.dep>=15];print(g.groupby('yr').agg(n=('f','size'),f=('f','median'),mx=('f','max'),dep=('dep','median')).round(1).T.to_string())
print(d[(d.date>='1947-01-01')&(d.date<='1948-12-31')&(d.dep>=14.75)][['date','ser','key','dep','lim','f']].round(1).to_string())
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
sets={}
for y0,y1 in ((1925,1928),(1931,1934),(1935,1936),(1940,1940),(1942,1943),(1946,1946),(1947,1947),(1948,1950)):
    q=d[(d.yr>=y0)&(d.yr<=y1)&(d.dep>=15.25)&d.ser.isin(['mf','a','b'])].sort_values('dep',ascending=False).head(12);M=[z for z in (aligned(k,r.ser,int(r.key.split('_')[0][len(r.ser):]),0) for r in q.itertuples()) if z is not None]
    if len(M)<2:continue
    m=np.mean([z[0]*10**(-.4*(min(z[1]['lim'],z[1]['depth']+.5)-16)) for z in M],0);sets[f'{y0}-{y1} n={len(M)}']=m;C=m.shape[0]//2;print(y0,y1,len(M),'flux at GX 339-4 (S/N units at lim 16): %.2f'%m[C-2:C+3,C-2:C+3].max())
fig,ax=plt.subplots(1,len(sets),figsize=(4*len(sets),4.4))
for a,(l,m) in zip(ax,sets.items()):C=m.shape[0]//2;H=30;a.imshow(m[C-H:C+H+1,C-H:C+H+1],origin='lower',cmap='gray_r',vmin=-1,vmax=14,extent=[H*PX,-H*PX,-H*PX,H*PX]);a.scatter([0],[0],s=300,facecolors='none',edgecolors='r');a.set_title(l)
plt.tight_layout();plt.savefig('../figures/gx339.png',dpi=45)
