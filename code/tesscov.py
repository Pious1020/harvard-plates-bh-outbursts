from bs4 import BeautifulSoup
import re,sys,requests,numpy as np
from astropy.coordinates import SkyCoord
S=sys.argv[1]
s=BeautifulSoup(open(S+'/blackcat.html').read(),'html.parser');rows=[]
for r in s.find('table').find_all('tr')[1:]:
    c=[re.sub(r'\s+',' ',x.get_text(' ')).strip() for x in r.find_all(['td','th'])]
    rows.append(c)
from concurrent.futures import ThreadPoolExecutor
def f(c):
    p=SkyCoord(c[2],c[3],unit=('hourangle','deg'))
    r=requests.get('https://mast.stsci.edu/tesscut/api/v0.1/sector',params=dict(ra=p.ra.deg,dec=p.dec.deg,radius='0m'),timeout=60)
    if not r.text.startswith('{'):return c,p,[-1]
    return c,p,[int(x['sector']) for x in r.json().get('results',[])]
with ThreadPoolExecutor(4) as ex:
    for c,p,z in ex.map(f,rows):print(c[1][:30].ljust(31),f'{p.ra.deg:.4f} {p.dec.deg:.4f} b={p.galactic.b.deg:.1f}',c[6][:12],'|',c[7][:12],'| P',c[10][:12],'| S',z,flush=True)
