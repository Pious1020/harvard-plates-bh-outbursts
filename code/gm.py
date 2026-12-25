from multi import *
d=z_of(pickle.loads((OUT/'GUMus.pkl').read_bytes()));m=(d.date>='1923-01-01')&(d.date<='1924-06-30');print(d[m][['date','ser','key','dep','f','z']].round(2).to_string())
e=d[d.key!='b53658_0'].reset_index(drop=True);rng=np.random.default_rng(1);W,hi=windows(e,45.);i=np.argmax(np.where(e.date.str.startswith('1923'),W,-9));null=[]
for _ in range(20000):
    q=e.copy(deep=False);z=rng.permutation(e.z.values);c=np.r_[0,np.cumsum(z)];n=len(e);null.append(((c[hi]-c[np.arange(n)])/np.sqrt(hi-np.arange(n))).max())
null=np.array(null);print('without discovery plate: best 1923 window',e.date[i],'W=%.2f n=%d ; overall best window %s W=%.2f ; p(any window anywhere >= 1923) = %.5f'%(W[i],hi[i]-i,e.date[np.argmax(W)],W.max(),np.mean(null>=W[i])))
# same-window only: probability for this one window with fixed n
k=hi[i]-i;s=[rng.choice(e.z.values,k,replace=False).sum()/np.sqrt(k) for _ in range(200000)];print('fixed window p = %.6f'%np.mean(np.array(s)>=W[i]))
