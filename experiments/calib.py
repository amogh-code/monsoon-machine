"""Shared helpers: run seasons in parallel, read their records, score against observations."""
import numpy as np, subprocess, os, glob, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
R='/home/user/run/'; D='/home/user/data/'; NS=527; MAPS=['rain','u850','v850','u200','v200','t850','q850','olr','cloud','lnps','evap','ts']
c=np.load(D+'clim3d.npz'); glat=c['glat']; w=np.cos(np.radians(glat))[:,None]*np.ones(96); glon=np.arange(96)*3.75; LO,LA=np.meshgrid(glon,glat)
st=np.load(D+'era5/static.npz'); land=st['lsm']
O2=c['f2'].copy(); O2[0]*=1000; O2[1]*=-1            # rain mm/day, olr
T3=np.fromfile(D+'target_grid.bin','<f4').reshape(12,4,8,48,96) if os.path.exists(D+'target_grid.bin') else None
def read(fn):
    a=np.fromfile(fn,'<f4'); n=2+12*48*96+4*NS*2*8; a=a.reshape(-1,n)
    return {int(r[0]):(r[2:2+12*4608].reshape(12,48,96),r[2+12*4608:].reshape(4,NS,2,8)) for r in a}
def season(tag,args,init,seed,day=90,days=183,bc=D+'bc_t30.bin'):
    o=f'{R}tmp/{tag}.bin'; os.makedirs(R+'tmp',exist_ok=True)
    p=subprocess.run([R+'bin/season','bc='+bc,'out='+o,'init='+init,f'seed={seed}',f'day={day}',f'days={days}',*args],capture_output=True,text=True)
    if p.returncode: return None,p.stdout+p.stderr
    r=read(o); os.remove(o); return r,''
def many(jobs,workers=4):
    with ThreadPoolExecutor(workers) as ex: return list(ex.map(lambda j:season(**j),jobs))
def corr(a,b,m):
    ww=w*m; am=(a*ww).sum()/ww.sum(); bm=(b*ww).sum()/ww.sum(); return ((a-am)*(b-bm)*ww).sum()/np.sqrt((((a-am)**2)*ww).sum()*(((b-bm)**2)*ww).sum()),am,bm
REG=dict(tropics=(abs(LA)<30),monsoon=(LA>-10)&(LA<35)&(LO>40)&(LO<130),india=(LA>8)&(LA<30)&(LO>70)&(LO<90)&(land>0.5))
SJ=(LA>5)&(LA<15)&(LO>48)&(LO<72)
def score(M,months=(5,6,7,8)):
    """M: maps averaged over JJAS [12,48,96]"""
    ob=O2[0][list(months)].mean(0); s=[]
    for r in REG: x=corr(M[0],ob,REG[r]); s.append(f'{r} r={x[0]:.2f} {x[1]:.1f}/{x[2]:.1f}')
    tu=T3[list(months)].mean(0); u8=tu[0,6]; g=lambda a,m=SJ:(a*w*m).sum()/(w*m).sum()
    s.append(f'jet {g(M[1]):.1f}/{g(u8):.1f}'); G=np.ones((48,96)); s.append(f'olr {g(M[7],G):.0f}/{g(O2[1][list(months)].mean(0),G):.0f}')
    s.append(f'rms u850 {np.sqrt(g((M[1]-u8)**2,REG["tropics"])):.1f} u200 {np.sqrt(g((M[3]-tu[0,2])**2,REG["tropics"])):.1f}')
    return '  '.join(s)
INIT=sorted(glob.glob(R+'init/a*.bin'))
