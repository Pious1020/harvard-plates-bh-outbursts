"""Measure comparison stars and control positions with the saved plate PSFs.
All input cutouts must already exist. No write access needed outside this folder.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys, time, gzip, io, pickle, warnings
import numpy as np, pandas as pd
from scipy.ndimage import median_filter, zoom
from scipy.spatial import cKDTree
from scipy.signal import fftconvolve
from astropy.io import fits
from astropy.wcs import WCS
from apass import ROOT, KEYS, T
DATA=ROOT.parent/'data'
CAL=ROOT/'calibration'
CAL.mkdir(exist_ok=True)
warnings.filterwarnings('ignore', module='astropy')
def stars(k):
    c=pd.read_csv(DATA/f'tables/{k}_atlas.csv', low_memory=False)
    rad=np.hypot(c.dra_asec,c.ddec_asec)
    c=c[(c.stdmag.between(5,20.5))&(rad<580)].copy()
    pts=c[['dra_asec','ddec_asec']].to_numpy()
    tr=cKDTree(pts)
    g=c.stdmag.to_numpy()
    for r in (12,22,35):
        c[f'nb{r}']=[min([g[i]-g[j] for i in a if i!=j]+[100]) for j,a in enumerate(tr.query_ball_point(pts,r))]
    ap=pd.read_csv(ROOT/f'standards/{k}.csv',low_memory=False)
    ap=ap[ap.ref_text.str.startswith('APASS')&ap.stdmag.between(7,19)&ap.color.between(-.5,2.6)]
    d,i=cKDTree(ap[['dra_asec','ddec_asec']].to_numpy()).query(pts)
    for src,dst in [('stdmag','B'),('color','bv'),('v_flag','apflag')]:
        c[dst]=np.where(d<2.,ap[src].values[i],np.nan)
    return c[(np.hypot(*pts.T)<518)&(c.stdmag<19)&(c.nb12>-.1)&(c.color.between(-.5,2.6))].sort_values('stdmag').reset_index(drop=True)
def meta(k):
    e=pd.read_csv(DATA/f'tables/{k}_exps.csv',low_memory=False)
    e=e.sort_values('expnum').drop_duplicates(['series','platenum','solnum'])
    e.index=e.series+e.platenum.astype(str).str.zfill(5)+'_'+e.solnum.astype(str)
    r=pickle.loads((ROOT.parent/f'results/det/{k}.pkl').read_bytes())
    cols=['series','date','jd','depth','lim','forced','fwhm','shift','calrms','scat','plim']
    m=pd.DataFrame.from_dict({i:{j:v[j] for j in cols} for i,v in r.items() if v['status']=='ok'},orient='index').sort_values('jd')
    m['ct']=e.loc[m.index].medianColortermApass
    m['ctg']=e.loc[m.index].medianColortermAtlas
    return r,m
def bg(d): # detect.background, on the 835 x 835 fixed cutouts
    n=d.shape[0]//16
    s=d[:n*16,:n*16].reshape(n,16,n,16).transpose(0,2,1,3).reshape(n,n,-1)
    b=median_filter(np.median(s,axis=2),5,mode='nearest')
    B=zoom(b,16,order=1,mode='nearest',grid_mode=True)
    return np.pad(B,((0,d.shape[0]-B.shape[0]),(0,d.shape[1]-B.shape[1])),mode='edge')
def read(k,key):
    f=DATA/f'cut/{k}/{key}.fits.gz'
    h=fits.open(io.BytesIO(gzip.decompress(f.read_bytes())))[0]
    d=h.data
    if not np.isfinite(d).all(): d=np.nan_to_num(d,nan=np.nanmedian(d))
    assert d.shape==(835,835) and h.header['CRPIX1']==418. and h.header['CRPIX2']==418.
    return d,h.header
def controls():
    # fixed grid in cutout coordinates, 23 arcsec steps
    xy=np.mgrid[-352:353:16,-352:353:16].reshape(2,-1)
    return xy[:,np.hypot(*xy)>30].T
def measure(k,n=None):
    t=time.monotonic()
    path=CAL/f'{k}.npz'
    if path.exists() and not n: return
    r,m=meta(k)
    c=stars(k)
    _,h=read(k,m.index[0])
    xy=WCS(h).all_world2pix(c[['ra_deg','dec_deg']].to_numpy(),0)-417
    xy=np.vstack(([0,0],xy,controls()))
    allF=[]; dif=[]; offs=[]
    for key in m.index[:n]:
        v=r[key]
        d,h=read(k,key)
        d-=bg(d)
        # Recover the integer translation used for the original target stamp.
        offset=np.array(np.unravel_index(fftconvolve(d[342:493,342:493],v['stamp'][::-1,::-1],mode='valid').argmax(),(91,91)))-45
        def good(o):
            y,x=o+417
            return np.max(abs(d[y-30:y+31,x-30:x+31]-v['stamp']))<1
        if not good(offset):
            # Local matched inner products alone can favour a brighter neighbour.
            # Match many pixels directly to the stored stamp, then verify all.
            s=v['stamp']; err=np.zeros((91,91))
            for j,l in [(11,23),(32,24),(24,48),(15,16),(26,33),(48,8),(48,49)]:
                err+=abs(d[342+j:433+j,342+l:433+l]-s[j,l])
            offset=np.array(np.unravel_index(err.argmin(),err.shape))-45
            assert good(offset), (key,k,offset)
        sy,sx=offset
        mf=fftconvolve(d,v['psf'][::-1,::-1],mode='same')
        mf-=np.median(mf)
        mf/=1.4826*np.median(abs(mf))+1.e-9
        # Marginalize the missing subpixel sign by matching the saved target value.
        opts=np.array([[0,0],[0,1],[1,0],[1,1]])
        tx,ty=417+sx,417+sy
        fopts=np.array([mf[ty-2-b:ty+4-b,tx-2-a:tx+4-a].max() for a,b in opts])
        p=np.argmin(abs(fopts-v['forced']))
        base=np.array([tx,ty])-opts[p]
        x,y=np.rint(xy+base).astype(int).T
        f=np.maximum.reduce([mf[y+a,x+b] for a in range(-2,4) for b in range(-2,4)])
        allF.append(f)
        dif.append(f[0]-v['forced'])
        offs.append([sx,sy,*opts[p]])
    print(k,len(allF), len(c), 'APASS',c.B.notna().sum(),'max delta',max(abs(np.array(dif))), 'sec',round(time.monotonic()-t,1), flush=True)
    if not n:
        c.to_csv(CAL/f'{k}_stars.csv',index=False)
        m.to_csv(CAL/f'{k}_plates.csv',index_label='key')
        np.savez(path,f=np.array(allF,dtype='f4'),offsets=np.array(offs,dtype='i2'),keys=m.index.to_numpy(str))
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(measure,sys.argv[1:] or KEYS))
