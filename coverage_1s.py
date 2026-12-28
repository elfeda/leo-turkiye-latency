"""Coverage at 1 s resolution over 24 h: min visible satellites and outage count per city/mask."""
import sys, json, time; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
import numpy as np
from sgp4.api import SatrecArray
from leo_tr import orbits as O, analysis as A, config as C
const=sys.argv[1]; out=sys.argv[2]
cfg=C.CONSTELLATIONS[const]
sats=O.filter_operational(O.load_tle(f'data/{const}_20261129T1639Z.tle'),cfg['alt_range_km'])
start=O.median_epoch(sats).replace(minute=0,second=0,microsecond=0)
arr=SatrecArray([s for _,s in sats]); jd,fr,_=O.time_grid(start,24,1.0)
cities={n:(O.geodetic_to_ecef(*ll),O.up_vector(*ll)) for n,ll in C.CITIES.items()}
masks=[25.,35.,40.]; res={n:{m:[10**9,0] for m in masks} for n in cities}
t0=time.time(); CH=300
for c in range(0,len(jd),CH):
    _,_,ecef=O.propagate(arr,jd[c:c+CH],fr[c:c+CH])
    for n,(e,u) in cities.items():
        el,_=A.elevation_and_range(ecef,e,u)
        for m in masks:
            with np.errstate(invalid='ignore'): cnt=(el>=m).sum(axis=0)
            res[n][m][0]=min(res[n][m][0],int(cnt.min())); res[n][m][1]+=int((cnt==0).sum())
    if c%7200==0: print(c,time.time()-t0,flush=True)
json.dump({'start':str(start),'n_sats':len(sats),'steps':len(jd),'res':{n:{str(m):v for m,v in d.items()} for n,d in res.items()}},open(out,'w'),indent=1)
print('done',time.time()-t0)
