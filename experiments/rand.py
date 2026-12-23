"""Seasons with random oceans, to learn how rain answers each patch of sea.  rand.py OUT.npz FIRST N FIX"""
import sys,time; sys.path.insert(0,'/home/user/data'); from calib import *; from basis import B,project
out,first,n,fx=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]
S=np.fromfile(D+'sst_years.bin','<f4').reshape(77,12,48,96); Sm=S-S[:].mean(0)
JOB=[]; X=[]
fn=out.replace('.npz','_sst.bin'); f=open(fn,'wb')
for k in range(n):
    r=np.random.default_rng(first+k); y=r.integers(77); c=r.normal(0,.8,len(B))*(r.random(len(B))<.6); amp=r.normal(0,1.1)
    F=amp*Sm[y]+np.tensordot(c,B,1)[None]; F=np.clip(F,-4.5,4.5).astype('<f4'); F.tofile(f); X.append(F[5:9].mean(0))
    JOB.append(dict(tag=f'r{first+k}',args=['fix='+fx,f'sst={fn}:{k}'],init=INIT[(first+k)%len(INIT)],seed=7000+first+k,day=90,days=183))
f.close(); X=np.array(X); keep=[0,1,2]; A=np.full((n,5,3,48,96),np.nan,'f4'); t=time.time()
def go(j):
    r,e=season(**j); return None if r is None else np.stack([r[m][0][keep] for m in (4,5,6,7,8)]).astype('f4')
with ThreadPoolExecutor(4) as ex:
    for i,r in enumerate(ex.map(go,JOB)):
        if r is not None: A[i]=r
        if (i+1)%60==0: np.savez(out,A=A[:i+1],X=X[:i+1]); print(i+1,round(time.time()-t),int(np.isnan(A[:i+1,0,0,0,0]).sum()),flush=True)
np.savez(out,A=A,X=X); os.remove(fn)
