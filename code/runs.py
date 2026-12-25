from stack import *
from astro import gaia
from scipy.spatial import cKDTree
SETS={'QZVul':('mf',[9749,9761,9771,9781,9786,9795],[9415,9552,9567,9609,9613,9665,9674,9695,10506,10525,10555,10581,10597,10619,10689,10728,10780,10860,10861,10886],3.4),'J0637':('mf',[27329,27339,27345],[27048,27198,27230,27240,27250,27267,27277,27286,27297,27306,28440,28517,28611,28613,28634],7.)}
for k,(s,on,off,thr) in SETS.items():
    e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False);q=e[(e.series==s)&e.platenum.isin(on)].drop_duplicates('platenum');print(k,'plate centres on event nights:',[(round(a,2),round(b,2)) for a,b in zip(q.ra,q.dec)])
    ra,dec=T[k][:2];G=gaia(k);dd=np.hypot((G.ra-ra)*np.cos(np.radians(dec)),G.dec-dec)*3600;print('  Gaia G<19 within 10":',G[(dd<10)&(G.phot_g_mean_mag<19)][['phot_g_mean_mag']].values.ravel().round(1).tolist())
    A=[aligned(k,s,n,0) for n in on];B=[aligned(k,s,n,0) for n in off];A=[maximum_filter(a[0],3) for a in A if a];B=[maximum_filter(b[0],3) for b in B if b];print('  aligned',len(A),len(B));md=np.median(B,0);H=md.shape[0];C=H//2
    pts=[(C,C)]+[(x,y) for y in range(40,H-40,4) for x in range(40,H-40,4) if np.hypot(x-C,y-C)>25];X=np.array(pts);a=np.array([m[X[:,1],X[:,0]] for m in A]);b=md[X[:,1],X[:,0]]
    empty=b<3.;D=a-b;mn=D.min(0);print('  at the black hole: S/N per night',a[:,0].round(1),'other years median',b[0].round(1));hit=empty&(mn>=mn[0]);print('  positions normally empty:',empty.sum(),'; of these with every night at least as high above normal as the black hole (min excess %.1f): %d'%(mn[0],hit[1:].sum()))
