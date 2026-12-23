"""Find the steady seasonal push that removes the model's average error (free-running, repeated until it settles)."""
import sys; sys.path.insert(0,'/home/user/data'); from calib import *
out=sys.argv[1]; niter=int(sys.argv[2]); start=sys.argv[3] if len(sys.argv)>3 else None; params=sys.argv[4:]
TG=np.fromfile(D+'target_spec.bin','<f4').reshape(12,4,NS,2,8)
F=np.fromfile(start,'<f4').reshape(12,4,NS,2,8).copy() if start and start!='-' else np.zeros((12,4,NS,2,8),'<f4')
tau=np.array([12,12,12,0.])*86400; lev=np.array([0,1,1,1,1,1,1,1.])
for it in range(niter):
    F.tofile(out)
    res=many([dict(tag=f'fx{k}',args=['fix='+out]+params,init=INIT[(k+it)%len(INIT)],seed=1000*it+k+1) for k in range(8)])
    good=[r for r,e in res if r]; 
    if not good: print('all failed',res[0][1]); break
    ms=sorted(good[0]); X={m:np.mean([g[m][1] for g in good],0) for m in ms}; M=np.mean([np.mean([g[m][0] for m in (5,6,7,8)],0) for g in good],0)
    err=[]
    for m in ms:
        b=X[m]-TG[m]; err.append([np.sqrt((b[v][...,1:]**2).sum()) for v in range(4)])
        for v in range(3): F[m,v]-=(b[v]/tau[v]*lev*(1.0 if it<niter*0.6 else 0.5)).astype('<f4')
    for a,b in ((0,3),(1,3),(2,3),(11,9-1),(10,8),(9,8)): F[a]=F[b]
    e=np.mean(err,0); print(it,len(good),'err vor %.2e div %.2e T %.1f q %.1f |'%tuple(e),score(M),flush=True)
F.tofile(out)
