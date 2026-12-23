"""Turn the ERA5 climatology samples into the engine's boundary file."""
import numpy as np, glob, os
from scipy.interpolate import griddata
from scipy.ndimage import distance_transform_edt
st=np.load('era5/static.npz')
YR=range(1991,2021,3)
def clim(v,key='g',hours=None):
    out=[]
    for m in range(1,13):
        fs=[f for y in YR for f in glob.glob(f'era5/clim_{v}_{y}_{m:02d}_*.npz')]
        a=np.stack([np.load(f)[key] for f in fs]); out.append(np.nanmean(a,0))
    return np.stack(out)
import warnings; warnings.filterwarnings('ignore')
def fill(a):
    """nearest-neighbour fill of NaN cells, wrapping in longitude"""
    b=np.concatenate([a,a,a],-1); bad=~np.isfinite(b)
    idx=distance_transform_edt(bad,return_distances=False,return_indices=True)
    return b[tuple(idx)][...,a.shape[-1]:2*a.shape[-1]]
land=np.clip(st['lsm'],0,1); land=np.where(land<0.1,0,np.where(land>0.9,1,land)).astype('f4')
oro=st['oro'].astype('f4')
sst=clim('sea_surface_temperature'); ice=np.nan_to_num(clim('sea_ice_cover')); skin=clim('skin_temperature')
tsea=np.where(ice>0.05,(1-ice)*np.where(np.isfinite(sst),sst,271.4)+ice*np.minimum(skin,271.4),sst)
tsea=np.stack([fill(x) for x in tsea]); 
stl=np.stack([fill(x) for x in 0.5*(clim('soil_temperature_level_1')+clim('soil_temperature_level_2'))])
w1=np.stack([fill(x) for x in clim('volumetric_soil_water_layer_1')]); w2=np.stack([fill(x) for x in clim('volumetric_soil_water_layer_2')])
veg=st['veg']
cap,wil=0.30,0.17
avail=np.clip((w1+veg*3*np.clip(w2-wil,0,None))/(cap+3*(cap-wil)),0,1)
al=np.stack([fill(x) for x in clim('forecast_albedo','land')]); as_=np.stack([fill(x) for x in clim('forecast_albedo','sea')])
np.savez('bc_t30.npz',oro=oro,land=land,al=al,as_=as_,sst=tsea,stl=stl,avail=avail,ice=ice,sstraw=sst)
np.concatenate([a.astype('<f4').ravel() for a in (oro,land,al,as_,tsea,stl,avail)]).tofile('bc_t30.bin')
print('finite',[bool(np.isfinite(a).all()) for a in (oro,land,al,as_,tsea,stl,avail)], os.path.getsize('bc_t30.bin'))
g=st['glat']; j=np.argmin(abs(g-20)); i=int(round(78/3.75))
print('near 20N 78E: oro',oro[j,i],'land',land[j,i],'alb',al[[4,6,8],j,i],'stl',stl[[4,6,8],j,i],'avail',avail[[2,4,5,6,7,8],j,i])
print('sst range',tsea.min(),tsea.max(),'alb',al.min(),al.max())
