# Answer to the obvious attack: do blank positions on the same nine plates also run high?
from stack import *
from multi import z_of
k='GUMus';its=[('b',53498),('b',53501),('b',53526),('am',16197),('b',53562),('b',53572),('b',53574),('b',53658),('am',16258)]
c=cat(k);maps=[];
for s,n in its:
    z=aligned(k,s,n,0);maps.append(None if z is None else z[0]);print(s,n,'ok' if z is not None else 'not aligned')
M=[m for m in maps if m is not None];nm=[i for i,m in zip(its,maps) if m is not None]
H=M[0].shape[0];f=next((ROOT/'cut'/k).glob('*.fits.gz'));d,h=load(f);w=WCS(h);cx,cy=w.all_world2pix(c[:,0],c[:,1],0)
from scipy.spatial import cKDTree
t=cKDTree(np.column_stack([cx[c[:,2]<17.3],cy[c[:,2]<17.3]]));tb=cKDTree(np.column_stack([cx[c[:,2]<13],cy[c[:,2]<13]]));pts=[(x,y) for y in range(40,H-40,6) for x in range(40,H-40,6) if t.query((x,y))[0]>9 and tb.query((x,y))[0]>28]
mx=lambda m,x,y:m[y-1:y+2,x-1:x+2].max()
C=H//2;B=np.array([[mx(m,x,y) for m in M] for x,y in pts]);v=np.array([mx(m,C,C) for m in M]);sd=1.4826*np.median(abs(B-np.median(B,0)),0);z=(v-np.median(B,0))/sd;Z=(B-np.median(B,0))/sd
Zc,zc=np.clip(Z,-4,5),np.clip(z,-4,5)
print('per plate z at BH:',dict(zip([f'{a}{b}' for a,b in nm],z.round(1))));S=Zc.sum(1)/np.sqrt(len(M));print('sum over plates: BH %.2f ; blank n=%d, 99.9%% %.2f, max %.2f, fraction >= BH %.5f'%(zc.sum()/np.sqrt(len(M)),len(S),np.percentile(S,99.9),S.max(),np.mean(S>=zc.sum()/np.sqrt(len(M)))))
q=[i for i,x in enumerate(nm) if x!=('b',53658)];S=Zc[:,q].sum(1)/np.sqrt(len(q));b=zc[q].sum()/np.sqrt(len(q));print('without 53658: BH %.2f ; blank 99.9%% %.2f max %.2f fraction >= BH %.5f'%(b,np.percentile(S,99.9),S.max(),np.mean(S>=b)))
