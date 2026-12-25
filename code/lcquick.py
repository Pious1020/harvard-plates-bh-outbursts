from targets import T
from api import *
import numpy as np
pd.set_option('display.width',220)
for k in ['V616Mon','V404Cyg','V1033Sco','ILLup','MMVel','V821Ara','J1753','J1910','J1357','V822Cen','V4641Sgr','J1305']:
    c=table('querycat',{},k+'_atlas');c['sep']=np.hypot(c.dra_asec,c.ddec_asec)
    for r in c[c.sep<4.5].sort_values('sep').itertuples():
        if not r.num_matches>0:continue
        d=table('lightcurve',dict(refcat='atlas',ref_number=int(r.ref_number),gsc_bin_index=int(r.gsc_bin_index)),f'{k}_lc_{r.ref_number}')
        g=d[np.isfinite(d.magcal_magdep)&(d.sextractor_number>0)&(d.magcal_magdep<40)].copy()
        g['yr']=2000+(g.date_jd-2451545)/365.25
        g['off']=np.hypot(3600*(g.ra_deg-T[k][0])*np.cos(np.radians(T[k][1])),3600*(g.dec_deg-T[k][1]))
        print('==',k,'sep',round(r.sep,2),'mag',r.stdmag,'n',len(g),'med',round(g.magcal_magdep.median(),2))
        b=g.sort_values('magcal_magdep').head(12 if k!='V4641Sgr' else 25)
        print(b.sort_values('yr')[['yr','series','plate_number','magcal_magdep','magcal_local_rms','limiting_mag_local','off','aflags','bflags']].round(3).to_string(index=False))
