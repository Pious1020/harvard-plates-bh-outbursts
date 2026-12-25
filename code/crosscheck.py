"""Independent check: does DASCH's own photometry pipeline see the same outbursts?"""
from api import *
from targets import T
import numpy as np
EV={'QZVul':('1925-09-05','1925-09-20'),'J0637':('1940-02-05','1940-02-20'),'GUMus':('1923-03-20','1923-05-05'),'MMVel':('1902-05-20','1902-06-05'),'V616Mon':('1917-11-01','1917-12-20')}
for k,(a,b) in EV.items():
    ra,dec=T[k][:2]
    try:
        c=table('querycat',dict(refcat='apass',ra_deg=ra,dec_deg=dec,radius_arcsec=90.),f'{k}_cc_apass')
    except Exception as e:print(k,'querycat failed',repr(e)[:80]);continue
    c['sep']=np.hypot(c.dra_asec,c.ddec_asec);near=c[c.sep<4].sort_values('sep')
    print('==',k,'| APASS reference stars within 4 arcsec of the black hole:',len(near))
    if not len(near):print('   none: DASCH has no catalogue entry there, so its pipeline produces no light curve');continue
    for r in near.head(2).itertuples():
        try:
            d=table('lightcurve',dict(refcat='apass',ref_number=int(r.ref_number),gsc_bin_index=int(r.gsc_bin_index)),f'{k}_cc_lc_{r.ref_number}')
        except Exception as e:print('   lightcurve failed',repr(e)[:70]);continue
        d=d[np.isfinite(d.magcal_magdep)&(d.sextractor_number>0)&(d.magcal_magdep<30)].copy()
        d['date']=pd.to_datetime(2451545+ (d.date_jd-2451545),origin='julian',unit='D',errors='coerce')
        w=d[(d.date>=a)&(d.date<=b)]
        print('   ref %s sep %.1f" stdmag %.2f : %d detections in the whole archive, %d inside the event window'%(r.ref_text,r.sep,r.stdmag,len(d),len(w)))
        if len(w):print(w[['date','series','plate_number','magcal_magdep','magcal_local_rms','limiting_mag_local']].round(2).to_string(index=False))
