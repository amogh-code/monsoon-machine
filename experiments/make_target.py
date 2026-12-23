"""ERA5 monthly climate -> the engine's sigma levels, on the engine's own mountains."""
import numpy as np
D='/home/user/data/'; c=np.load(D+'clim3d.npz'); f3=c['f3']; lev=c['lev'].astype(float); mon=c['months']
phis=np.fromfile('/home/user/run/phis.bin','<f4').reshape(48,96)
sh=np.array([0,.05,.14,.26,.42,.60,.77,.90,1.0]); sf=.5*(sh[1:]+sh[:-1]); lp=np.log(lev)
out=np.zeros((12,4,8,48,96),'<f4'); PS=np.zeros((12,48,96))
def interp(F,x):            # F[lev,j,i], x[j,i] in ln p, linear, flat beyond the ends
    k=np.clip(np.searchsorted(lp,x)-1,0,len(lp)-2); w=np.clip((x-lp[k])/(lp[k+1]-lp[k]),0,1)
    J,I=np.indices(x.shape); return F[k,J,I]*(1-w)+F[k+1,J,I]*w
for m in mon:
    u,v,t,q,z=f3[:,m]
    # surface pressure where the real geopotential meets the engine's ground
    ps=np.zeros((48,96)); J,I=np.indices(ps.shape)
    for j in range(48):
        for i in range(96):
            zz=z[:,j,i]; g=phis[j,i]
            if g<=zz[-1]: ps[j,i]=lp[-1]+(zz[-1]-g)/(287*t[-1,j,i])
            else:
                k=np.where(zz>=g)[0][-1]; ps[j,i]=lp[k]+(lp[k+1]-lp[k])*(zz[k]-g)/(zz[k]-zz[k+1])
    PS[m]=np.exp(ps)
    for k in range(8):
        x=np.log(sf[k])+ps
        tt=interp(t,x); below=np.maximum(x-lp[-1],0); tt=tt*np.exp(below*287*0.0065/9.81)
        out[m,0,k],out[m,1,k],out[m,2,k],out[m,3,k]=interp(u,x),interp(v,x),tt,interp(q,x)*1000
out.tofile(D+'target_grid.bin'); print('ps',PS[6].min(),PS[6].max(),'T low',out[6,2,7].mean(),'q',out[6,3,7].max())
