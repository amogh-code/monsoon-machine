"""Download ERA5 single-level fields from the public ARCO archive and reduce
them to the engine's 96 x 48 Gaussian grid (and a 1-degree grid for display).
Usage: fetch_era5.py JOB   where JOB is sst | clim
"""
import sys, os, io, time, json, datetime as dt
import numpy as np, numcodecs
from concurrent.futures import ThreadPoolExecutor
import requests
BASE='https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3'
T0=dt.datetime(1900,1,1)
codec=numcodecs.Blosc(cname='lz4',clevel=5,shuffle=1)
sess=requests.Session()
ad=requests.adapters.HTTPAdapter(pool_connections=16,pool_maxsize=16,max_retries=3); sess.mount('https://',ad)

def chunk(var,when):
    idx=int((when-T0).total_seconds()//3600)
    url=f'{BASE}/{var}/{idx}.0.0'
    for k in range(5):
        try:
            r=sess.get(url,timeout=60)
            if r.status_code==200:
                return np.frombuffer(codec.decode(r.content),'<f4').reshape(721,1440)
            err=r.status_code
            if err==404: return None
        except Exception as e: err=e
        time.sleep(1+2*k)
    print('failed',var,when,err); return None

# ---- area averaging onto the Gaussian grid ---------------------------------
def gauss(n=48):
    x,w=np.polynomial.legendre.leggauss(n)
    return np.degrees(np.arcsin(x)),w      # south to north
glat,gw=gauss()
edges=np.concatenate([[-1],np.cumsum(gw)-1]); edges=np.clip(edges,-1,1)   # in sin(lat)
lat=np.linspace(90,-90,721); lon=np.arange(1440)*0.25
def lat_matrix(edge_sin):
    n=len(edge_sin)-1; M=np.zeros((n,721))
    lo=np.sin(np.radians(np.clip(lat-0.125,-90,90))); hi=np.sin(np.radians(np.clip(lat+0.125,-90,90)))
    for j in range(n):
        M[j]=np.clip(np.minimum(hi,edge_sin[j+1])-np.maximum(lo,edge_sin[j]),0,None)
    return M
def lon_matrix(n):
    d=360/n; M=np.zeros((n,1440))
    for i in range(n):
        c=i*d; a,b=c-d/2,c+d/2
        for s in (-360,0,360):
            M[i]+=np.clip(np.minimum(lon+s+0.125,b)-np.maximum(lon+s-0.125,a),0,None)
    return M
G=(lat_matrix(edges),lon_matrix(96))
D=(lat_matrix(np.sin(np.radians(np.arange(-90,91,2.0)))),lon_matrix(180))   # 2-degree display grid, S->N, centres at 0,2,..
def regrid(f,mask,M):
    """area mean of f where mask (0..1 weight); returns mean and weight fraction"""
    A,B=M
    w=mask*np.isfinite(f); num=A@(np.where(np.isfinite(f),f,0)*w)@B.T; den=A@w@B.T
    tot=A@np.ones_like(f)@B.T
    with np.errstate(all='ignore'): return (num/den).astype('f4'),(den/tot).astype('f4')

if __name__=='__main__':
    job=sys.argv[1]; os.makedirs('era5',exist_ok=True)
    lsm=chunk('land_sea_mask',dt.datetime(2000,1,1)); z=chunk('geopotential_at_surface',dt.datetime(2000,1,1))
    if job=='static':
        hv=chunk('high_vegetation_cover',dt.datetime(2000,1,1)); lv=chunk('low_vegetation_cover',dt.datetime(2000,1,1))
        one=np.ones_like(lsm); land=(lsm>=0.5).astype('f4')
        np.savez('era5/static.npz',lsm=regrid(lsm,one,G)[0],oro=regrid(z/9.80665,one,G)[0],
                 veg=np.nan_to_num(regrid(np.clip(hv+0.8*lv,0,1),land,G)[0]),glat=glat,
                 lsm025=lsm.astype('f2'),oro025=(z/9.80665).astype('f4'))
        print('static done'); sys.exit()
    sea=(lsm<0.5).astype('f4'); land=(lsm>=0.5).astype('f4')
    if job=='sst':
        jobs=[(y,m,d) for y in range(1950,2027) for m in range(4,10) for d in (5,15,25)]
        def do(j):
            y,m,d=j; fn=f'era5/sst_{y}_{m:02d}_{d:02d}.npz'
            if os.path.exists(fn): return 0
            f=chunk('sea_surface_temperature',dt.datetime(y,m,d,0))
            if f is None: return -1
            a,wa=regrid(f,np.ones_like(f),G); b,wb=regrid(f,np.ones_like(f),D)
            np.savez(fn,g=a,gw=wa,d=b,dw=wb); return 1
        with ThreadPoolExecutor(10) as ex:
            t=time.time(); n=0
            for r in ex.map(do,jobs):
                n+=1
                if n%100==0: print(n,len(jobs),round(time.time()-t),flush=True)
    if job=='clim':
        V=dict(sea_surface_temperature=np.ones_like(lsm),sea_ice_cover=np.ones_like(lsm),skin_temperature=sea,
               soil_temperature_level_1=land,soil_temperature_level_2=land,volumetric_soil_water_layer_1=land,
               volumetric_soil_water_layer_2=land,snow_depth=land,forecast_albedo=None)
        jobs=[(v,y,m,h) for v in V for y in range(1991,2021,3) for m in range(1,13) for h in ((0,12) if 'temperature' in v and 'sea' not in v else (6,))]
        def do(j):
            v,y,m,h=j; fn=f'era5/clim_{v}_{y}_{m:02d}_{h:02d}.npz'
            if os.path.exists(fn): return 0
            f=chunk(v,dt.datetime(y,m,15,h))
            if f is None: return -1
            if v=='forecast_albedo':
                a,w=regrid(f,land,G); b,w2=regrid(f,sea,G); np.savez(fn,land=a,lw=w,sea=b,sw=w2)
            else:
                a,w=regrid(f,V[v],G); np.savez(fn,g=a,w=w)
            return 1
        with ThreadPoolExecutor(10) as ex:
            t=time.time(); n=0
            for r in ex.map(do,jobs):
                n+=1
                if n%100==0: print(n,len(jobs),round(time.time()-t),flush=True)
    print('done',job)
