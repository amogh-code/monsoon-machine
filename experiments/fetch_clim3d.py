"""ERA5 1990-2019 climatology (public WeatherBench 2 archive): monthly means March-October on the engine's grid."""
import numpy as np, numcodecs, requests, time, datetime as dt
from concurrent.futures import ThreadPoolExecutor
W='https://storage.googleapis.com/weatherbench2/datasets/era5-hourly-climatology/1990-2019_6h_240x121_equiangular_with_poles_conservative.zarr'
codec=numcodecs.Blosc(cname='lz4',clevel=5,shuffle=1); s=requests.Session(); s.mount('https://',requests.adapters.HTTPAdapter(pool_maxsize=16,max_retries=3))
def raw(p):
    for k in range(6):
        r=s.get(f'{W}/{p}',timeout=120)
        if r.status_code==200: return codec.decode(r.content)
        time.sleep(1+k)
    raise RuntimeError((p,r.status_code))
lat=np.frombuffer(raw('latitude/0'),'<f8'); lon=np.frombuffer(raw('longitude/0'),'<f8'); lev=np.frombuffer(raw('level/0'),'<i8')
def gauss(n=48):
    x,w=np.polynomial.legendre.leggauss(n); return np.degrees(np.arcsin(x)),w
glat,gw=gauss(); E=np.clip(np.concatenate([[-1],np.cumsum(gw)-1]),-1,1)
A=np.zeros((48,121)); lo=np.sin(np.radians(np.clip(lat-.75,-90,90))); hi=np.sin(np.radians(np.clip(lat+.75,-90,90)))
for j in range(48): A[j]=np.clip(np.minimum(hi,E[j+1])-np.maximum(lo,E[j]),0,None)
A/=A.sum(1,keepdims=True); B=np.zeros((96,240))
for i in range(96):
    a,b=i*3.75-1.875,i*3.75+1.875
    for k in (-360,0,360): B[i]+=np.clip(np.minimum(lon+k+.75,b)-np.maximum(lon+k-.75,a),0,None)
B/=B.sum(1,keepdims=True)
ends=np.cumsum([31,29,31,30,31,30,31,31,30,31,30,31]); mon=np.searchsorted(ends,np.arange(366),side='right')
V3=['u_component_of_wind','v_component_of_wind','temperature','specific_humidity','geopotential']
V2=['total_precipitation_24hr','mean_top_net_long_wave_radiation_flux','mean_surface_net_short_wave_radiation_flux','mean_surface_latent_heat_flux','mean_surface_sensible_heat_flux','total_cloud_cover','surface_pressure']
C=range(2,11)
S3=np.zeros((5,12,13,48,96)); S2=np.zeros((7,12,48,96)); N=np.zeros(12)
for c in C:
    for d in range(30): 
        if c*30+d<366: N[mon[c*30+d]]+=1
def do(j):
    if j[0]==3:
        _,v,c,l=j; a=np.frombuffer(raw(f'{V3[v]}/0.{c}.{l}.0.0'),'<f4').reshape(4,30,3,240,121).mean(0); out={}
        for m in set(mon[c*30:c*30+30]):
            dd=[d for d in range(30) if c*30+d<366 and mon[c*30+d]==m]; f=a[dd].sum(0,dtype='f8')
            out[m]=np.einsum('jy,lxy,ix->lji',A,f,B,optimize=True)
        return j,out
    _,v,c=j; a=np.frombuffer(raw(f'{V2[v]}/0.{c}.0.0'),'<f4').reshape(4,30,240,121).mean(0); out={}
    for m in set(mon[c*30:c*30+30]):
        dd=[d for d in range(30) if c*30+d<366 and mon[c*30+d]==m]; f=a[dd].sum(0,dtype='f8'); out[m]=A@f.T@B.T
    return j,out
jobs=[(3,v,c,l) for v in range(5) for c in C for l in range(5)]+[(2,v,c) for v in range(7) for c in C]
t=time.time()
with ThreadPoolExecutor(8) as ex:
    for n,(j,o) in enumerate(ex.map(do,jobs)):
        for m,f in o.items():
            if j[0]==3: L=slice(j[3]*3,min(13,j[3]*3+3)); S3[j[1],m,L]+=f[:L.stop-L.start]
            else: S2[j[1],m]+=f
        if n%40==0: print(n,len(jobs),round(time.time()-t),flush=True)
ok=N>=28; S3[:,ok]/=N[ok][:,None,None,None]; S2[:,ok]/=N[ok][:,None,None]
np.savez('clim3d.npz',f3=S3.astype('f4'),f2=S2.astype('f4'),lev=lev,months=np.where(ok)[0],glat=glat); print('done',np.where(ok)[0],time.time()-t)
