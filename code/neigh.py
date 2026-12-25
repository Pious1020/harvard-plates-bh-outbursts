from detect import *
from targets import T
import requests
ra,dec=T['J1820'][:2];c=pd.read_csv(ROOT/'tables'/'J1820_atlas.csv',low_memory=False);c['dx']=(c.ra_deg-ra)*3600*np.cos(np.radians(dec));c['dy']=(c.dec_deg-dec)*3600
for i in (4421,4425,4419):
    r=c.loc[i];d=table('lightcurve',dict(refcat='atlas',ref_number=int(r.ref_number),gsc_bin_index=int(r.gsc_bin_index)),f'J1820_n{i}')
    g=d[np.isfinite(d.magcal_magdep)&(d.sextractor_number>0)&(d.magcal_magdep<40)].copy();g['yr']=2000+(g.date_jd-2451545)/365.25;g['ox']=3600*(g.ra_deg-r.ra_deg);g['oy']=3600*(g.dec_deg-r.dec_deg);print(i,r.ra_deg,r.dec_deg,r.stdmag);print(g[['yr','series','plate_number','magcal_magdep','magcal_local_rms','limiting_mag_local','ox','oy']].round(3).to_string())
q=f"SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,phot_variable_flag FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra-3.5/3600},{dec+44.3/3600},0.0025))"
r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=90);print(r.text[:2500])
