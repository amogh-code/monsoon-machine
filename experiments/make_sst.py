"""Observed ocean temperature anomalies per year, April-September, on the engine grid -> sst_years.bin [77][12][48][96]"""
import numpy as np
from concurrent.futures import ThreadPoolExecutor
D='/home/user/data/era5/'
def one(a):
    y,m=a; g=[]
    for d in (5,15,25):
        z=np.load(f'{D}sst_{y}_{m:02d}_{d:02d}.npz'); g.append(np.where(z['gw']>0.15,z['g'],np.nan))
    return np.nanmean(g,0)
import warnings; warnings.filterwarnings('ignore')
Y=list(range(1950,2027)); K=[(y,m) for y in Y for m in range(4,10)]
with ThreadPoolExecutor(4) as ex: A=np.array(list(ex.map(one,K))).reshape(77,6,48,96)
cl=np.nanmean(A[41:71],0); an=np.nan_to_num(A-cl)
ice=np.load('/home/user/data/bc_t30.npz')['ice']; an=np.where(ice[3:9]>0.15,0,an)
O=np.zeros((77,12,48,96),'<f4'); O[:,3:9]=an; O[:,:3]=an[:,:1]; O[:,9:]=an[:,-1:]
O.tofile('/home/user/data/sst_years.bin'); 
glat=np.load(D+'static.npz')['glat']; n34=(abs(glat)<5); lon=np.arange(96)*3.75; b=O[:,5:9].mean(1)[:,n34][:,:,(lon>=190)&(lon<=240)].mean((1,2))
print({y:round(float(v),2) for y,v in zip(Y,b)}); print(abs(O).max())
