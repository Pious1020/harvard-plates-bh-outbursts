from targets import T
from api import *
import sys
k,d0,w=sys.argv[1],sys.argv[2],float(sys.argv[3])
e=pd.read_csv(ROOT/'tables'/f'{k}_exps.csv',low_memory=False)
e['t']=pd.to_datetime(e.expdate,utc=True,format='ISO8601',errors='coerce')
q=e[abs((e.t-pd.Timestamp(d0,tz='UTC')).dt.total_seconds()/86400)<w].sort_values('t')
print(q[['series','platenum','scannum','mosnum','expnum','solnum','class','exptime','expdate','wcssource','centerdist','edgedist','limMagApass','limMagAtlas']].to_string())
