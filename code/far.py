from bulkrun import *
A=(835*PX)**2;tot=0
print('target plates | unexplained sources with snr>=7.5, shape>=.8 | expected chance hits within 3 arcsec')
for f in sorted(OUT.glob('*.pkl')):
    R=pickle.loads(f.read_bytes());n=pl=0;m=0
    for v in R.values():
        if v['status']!='ok':continue
        pl+=1;s=v['src'];u=s[(s[:,5]==0)&(s[:,3]>=7.5)&(s[:,4]>=.8)&(s[:,6]*PX>30)];n+=len(u)
    ex=n*np.pi*9/A;tot+=ex;print(f.stem,pl,n,'%.4f'%ex)
print('all targets %.4f'%tot)
R=pickle.loads((OUT/'GUMus.pkl').read_bytes());v=R['b53658_0'];s=v['src'];u=s[s[:,5]==0];print('b53658: sources',len(s),'unexplained',len(u));print(np.round(np.column_stack([-u[:,0]*PX,u[:,1]*PX,u[:,2:5]]),2));e=s[(s[:,5]==1)];print('shape of real stars at S/N 6.5-10: median %.2f, 10-90%% %s'%(np.median(e[(e[:,3]>6.5)&(e[:,3]<10),4]),np.percentile(e[(e[:,3]>6.5)&(e[:,3]<10),4],[10,90]).round(2)))
