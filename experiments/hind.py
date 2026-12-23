"""Replay the years with their real oceans.  hind.py OUT.npz MEMBERS FIX [first last] [PARAM=VALUE...]"""
import sys,time; sys.path.insert(0,'/home/user/data'); from calib import *
out,nm,fx=sys.argv[1],int(sys.argv[2]),sys.argv[3]; rest=[a for a in sys.argv[4:] if '=' in a]; yr=[int(a) for a in sys.argv[4:] if '=' not in a] or [1950,2026]
st0=int(os.environ.get('SEED0','0')); Y=list(range(yr[0],yr[1]+1)); t=time.time()
keep=[0,1,2,3,4,7]
jobs=[dict(tag=f'h{os.path.basename(out)}_{y}_{k}',args=['fix='+fx,f'sst={D}sst_years.bin:{y-1950}']+rest,init=INIT[(k+st0+y)%len(INIT)],seed=y*100+k+st0+1) for k in range(nm) for y in Y]
def go(j):
    r,e=season(**j)
    return None if r is None else np.stack([r[m][0][keep] for m in (4,5,6,7,8)]).astype('f4')
A=np.full((nm,len(Y),5,len(keep),48,96),np.nan,'f4')
with ThreadPoolExecutor(4) as ex:
    for n,r in enumerate(ex.map(go,jobs)):
        if r is not None: A[n//len(Y),n%len(Y)]=r
        if (n+1)%len(Y)==0: np.savez(out,A=A[:n//len(Y)+1],Y=Y); print(n+1,round(time.time()-t),'failed',int(np.isnan(A[:n//len(Y)+1,:,0,0,0,0]).sum()),flush=True)
