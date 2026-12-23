"""Pack everything the page needs: docs/data.bin, data.json, regions.json, coast.json, relief.png"""
import sys,json,shutil; sys.path.insert(0,'/home/user/data'); from calib import *; from skill2 import index; from imd import IMD
from PIL import Image
OUT='/home/user/monsoon-machine/docs/'; FIX,HIND,EMU=sys.argv[1:4]
fields=[];blob=bytearray();levels=[]
def put(name,a,blocks,bits=16,offset=False):
    a=np.asarray(a,'f8').reshape(blocks,-1); base=((a.max(1)+a.min(1))/2) if offset else np.zeros(blocks); mx=np.abs(a-base[:,None]).max(1); q=32767 if bits==16 else 127; s=np.where(mx>0,mx/q,1)
    r=np.round((a-base[:,None])/s[:,None]).astype('<i2' if bits==16 else 'i1'); 
    while len(blob)%2: blob.append(0)
    fields.append(dict(name=name,bits=bits,at=len(blob),n=int(r.size),scale=[float(f'{x:.6g}') for x in s],**({'base':[float(f'{x:.7g}') for x in base]} if offset else {}))); blob.extend(r.tobytes())
def put_levels(name,a):           # (blocks, 527, 2, 8) one scale per block and level
    a=np.asarray(a,'f8').reshape(-1,NS,2,8); mx=np.abs(a).max((1,2)); s=np.where(mx>0,mx/32767,1); r=np.round(a/s[:,None,None,:]).astype('<i2')
    while len(blob)%2: blob.append(0)
    fields.append(dict(name=name,bits=16,at=len(blob),n=int(r.size),scale=[float(f'{x:.6g}') for x in s.ravel()])); blob.extend(r.tobytes()); levels.append(name)
bc=np.fromfile(D+'bc_t30.bin','<f4').reshape(62,48,96); put('orography',bc[0],1); put('land',bc[1],1)
for v,k in enumerate(['albedo_land','albedo_sea','sst','soil_t','soil_w']): put(k,bc[2+12*v:2+12*v+12][4:10],6,offset=True)
put_levels('fix',np.fromfile(FIX,'<f4').reshape(12,4,NS,2,8)[4:10,:3])
st1=sorted(glob.glob(R+'init/june*.bin')); S=[np.fromfile(f,'<f4') for f in st1]; n=NS*16
put_levels('state',np.stack([s[:4*n] for s in S])); put('state_ps',np.stack([s[4*n:4*n+2*NS] for s in S]),len(S)); put('state_soil',np.stack([s[4*n+2*NS:] for s in S]),len(S))
E=np.load(EMU); W8=np.load(D+'weights.npz'); RW=W8['RW']
win=[8,78,14,34]; ii=[j*96+i for j in range(48) for i in range(8,78) if abs(glat[j])<34 and land[j,i]<.75]
put('kernel',E['K'].reshape(36,-1)[:,ii],36)
sst=np.fromfile(D+'sst_years.bin','<f4').reshape(77,12,48,96)[:,5:9].mean(1); mean=sst.mean(0)   # against the 1950-2026 average, like the check itself
put('year_sst',np.clip(sst-mean,-4,4)[:,win[2]:win[3],win[0]:win[1]],77,8)
put('finger',E['finger'][:,win[2]:win[3],win[0]:win[1]],2,8)
cells=[];wts=[]
for k in range(36):
    f=RW[k].ravel(); o=np.argsort(-f); m=np.searchsorted(np.cumsum(f[o]),.97)+1; o=o[:m]; cells.append([int(x) for x in o]); wts.append([round(float(x),4) for x in f[o]/f[o].sum()])
Y=list(range(1950,2027)); plain=dict(starts=len(S),kernel_cells=ii,control=[round(float(x),3) for x in E['control'].ravel()],weights_cells=cells,weights=wts,window=win,years=Y,measured=[IMD[y] for y in Y],machine=[round(float(x),1) for x in E['machine']],score_line=str(E['score_line']),damp=float(E['damp']),
 moods=json.loads(str(E['moods'])),dares=json.loads(str(E['dares'])))
json.dump(dict(plain=plain,fields=fields,levels=levels),open(OUT+'data.json','w'),separators=(',',':')); open(OUT+'data.bin','wb').write(blob)
rr=json.load(open(D+'regions.json')); json.dump([dict(name=r['name'],normal=r['normal'],area=r['area'],at=r['at'],rings=[[[round(x,2),round(y,2)] for x,y in q] for q in r['rings'] if len(q)>4]) for r in rr],open(OUT+'regions.json','w'),separators=(',',':'),ensure_ascii=False)
shutil.copy(D+'coast.json',OUT+'coast.json')
o=st['oro025']; la=np.linspace(90,-90,721); lo=np.arange(1440)*.25; o=o[(la<=55)&(la>=-30)][:,(lo<=150)]; Image.fromarray(np.clip(o/6000*255,0,255).astype('u1')).save(OUT+'relief.png'); shutil.copy(R+'bin/monsoon.wasm',OUT+'monsoon.wasm')
print('bin',len(blob),'json',os.path.getsize(OUT+'data.json'),os.path.getsize(OUT+'relief.png'))
