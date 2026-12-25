from targets import T
from api import *
import time,gzip,io
from astropy.io import fits
k='J1820';ra,dec,pk,*_=T[k]
e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False)
e['lim']=e[['limMagApass','limMagAtlas']].max(axis=1)
e=e[(e.wcssource=='imwcs')&(e.lim>pk)].sort_values('expdate')
print(e[['series','platenum','solnum','expnum','exptime','expdate','lim']].iloc[::400].to_string())
for r in e.iloc[[5,900,2000]].itertuples():
    t=time.time();f=cutout(k,ra,dec,r.series,r.platenum,r.solnum)
    if f is None:print('none');continue
    h=fits.open(io.BytesIO(gzip.decompress(f.read_bytes())))
    print(r.series,r.platenum,time.time()-t,f.stat().st_size,h[0].data.shape,h[0].data.dtype,h[0].header.get('CTYPE1'),h[0].header.get('CD1_1'),h[0].header.get('CDELT1'))
print(repr(h[0].header)[:2500])
