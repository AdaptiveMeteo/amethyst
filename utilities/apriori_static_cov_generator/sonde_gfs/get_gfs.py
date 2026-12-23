"""GFS 0.5 deg forecasts (TMP, SPFH on isobaric levels) from the NOAA open-data bucket via byte ranges,
cropped to 34-52N, 8W-26E, saved as gfs/<valid>_f<lead>.npz.  usage: get_gfs.py VALID(YYYYMMDDHH) LEAD [LEAD ...]"""
import sys, os, re, urllib.request, datetime as dt, numpy as np, eccodes
B="https://noaa-gfs-bdp-pds.s3.amazonaws.com"
def fetch(valid, lead):
    v=dt.datetime.strptime(valid,"%Y%m%d%H"); i=v-dt.timedelta(hours=lead)
    out=f"gfs/{valid}_f{lead:03d}.npz"
    if os.path.exists(out): return out
    u=f"{B}/gfs.{i:%Y%m%d}/{i:%H}/atmos/gfs.t{i:%H}z.pgrb2.0p50.f{lead:03d}"
    idx=urllib.request.urlopen(u+".idx",timeout=60).read().decode().splitlines()
    off=[int(l.split(":")[1]) for l in idx]
    want=[]
    for k,l in enumerate(idx):
        m=re.match(r"\d+:\d+:d=\d+:(TMP|SPFH):([0-9.]+) mb:",l)
        if m: want.append((m.group(1),float(m.group(2)),off[k],off[k+1]-1))
    T={};Q={}
    from concurrent.futures import ThreadPoolExecutor
    def get(w):
        r=urllib.request.Request(u,headers={"Range":f"bytes={w[2]}-{w[3]}"})
        for k in range(5):
            try: return urllib.request.urlopen(r,timeout=120).read()
            except Exception as e: err=e
        raise err
    with ThreadPoolExecutor(12) as ex: raws=list(ex.map(get,want))
    for (var,p,a,b),raw in zip(want,raws):
        g=eccodes.codes_new_from_message(raw)
        nj,ni=eccodes.codes_get(g,"Nj"),eccodes.codes_get(g,"Ni")
        x=eccodes.codes_get_values(g).reshape(nj,ni); eccodes.codes_release(g)
        lat=90-0.5*np.arange(nj); lon=0.5*np.arange(ni); lon=np.where(lon>180,lon-360,lon)
        iy=np.where((lat>=34)&(lat<=52))[0]; ix=np.where((lon>=-8)&(lon<=26))[0]; ix=ix[np.argsort(lon[ix])]
        c=x[iy][:,ix]; (T if var=="TMP" else Q)[p]=c
    pT=np.array(sorted(T,reverse=True)); pQ=np.array(sorted(Q,reverse=True))
    np.savez_compressed(out,pT=pT,T=np.array([T[p] for p in pT],np.float32),pQ=pQ,Q=np.array([Q[p] for p in pQ],np.float32),
        lat=lat[iy],lon=lon[ix],init=f"{i:%Y%m%d%H}",lead=lead)
    return out
if __name__=="__main__":
    if sys.argv[1]=="--season":
        # all 00/12 UTC valid times in June-August of the given years, leads 6 and 12, the case days 2022-07-13..17 excluded
        import itertools
        todo=[]
        for y in map(int,sys.argv[2].split(",")):
            d=dt.datetime(y,6,1)
            while d<dt.datetime(y,9,1):
                if not (dt.datetime(2022,7,13)<=d<dt.datetime(2022,7,18)):
                    for h in (0,12):
                        for L in (6,12): todo.append(((d+dt.timedelta(hours=h)).strftime("%Y%m%d%H"),L))
                d+=dt.timedelta(days=1)
        print("todo",len(todo),flush=True)
        for n,(v,L) in enumerate(todo):
            try: print(n,fetch(v,L),flush=True)
            except Exception as e: print(n,"FAILED",v,L,repr(e),flush=True)
    else:
        for L in sys.argv[2:]:
            print(fetch(sys.argv[1],int(L)),flush=True)
