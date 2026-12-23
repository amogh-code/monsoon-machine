"""How much each engine cell counts for each of the 36 rain regions (engine cells are ~400 km, regions ~300 km)."""
import sys,json; sys.path.insert(0,'/home/user/data'); from calib import *; from shapely.geometry import Polygon,Point; from shapely.ops import unary_union
from shapely.prepared import prep
R36=json.load(open(D+'regions.json')); RW=np.zeros((36,48,96))
for k,r in enumerate(R36):
    g=unary_union([Polygon(q).buffer(0) for q in r['rings'] if len(q)>3]); a,b,c2,d=g.bounds; p=prep(g); pts=[(x,y) for x in np.arange(a,c2,.25) for y in np.arange(b,d,.25) if p.contains(Point(x,y))] or [tuple(r['at'])]
    for x,y in pts:                       # a broad bell around each point: the engine cannot see finer
        q=np.exp(-.5*(((LA-y)/1.9)**2+((LO-x)*np.cos(np.radians(y))/1.9)**2)); RW[k]+=q/q.sum()/len(pts)
AREA=np.array([r['area'] for r in R36],float); NORM=np.array([r['normal'] for r in R36]); np.savez(D+'weights.npz',RW=RW.astype('f4'),area=AREA,normal=NORM); print(RW.sum((1,2)).round(2)[:4],(AREA*NORM).sum()/AREA.sum())
