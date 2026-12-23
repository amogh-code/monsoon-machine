"""India's 36 meteorological subdivisions, assembled from district shapes.

Input : DataMeet "Districts/Census_2011" shapefile (CC BY 4.0).
Output: regions.json with simplified, gap-free outlines and each region's
        normal June-September rain (IMD, 1971-2020, in mm).
"""
import json, sys
import numpy as np
import shapefile, shapely
from shapely.geometry import shape, mapping
from shapely.ops import unary_union

SRC, OUT = sys.argv[1], sys.argv[2]
REG = [  # code, name, normal mm
 ('AN','Andaman & Nicobar',1631.7),('AR','Arunachal Pradesh',1675.1),('AM','Assam & Meghalaya',1762.2),
 ('NM','Nagaland, Manipur, Mizoram, Tripura',1301.7),('SW','North Bengal & Sikkim',1889.5),
 ('GW','Gangetic West Bengal',1166.8),('OR','Odisha',1150.2),('JH','Jharkhand',1022.9),('BR','Bihar',992.2),
 ('EU','East Uttar Pradesh',799.2),('WU','West Uttar Pradesh',672.0),('UK','Uttarakhand',1162.7),
 ('HR','Haryana & Delhi',430.7),('PB','Punjab',439.8),('HP','Himachal Pradesh',734.4),
 ('JK','Jammu, Kashmir & Ladakh',549.1),('WR','West Rajasthan',283.6),('ER','East Rajasthan',626.6),
 ('WM','West Madhya Pradesh',877.3),('EM','East Madhya Pradesh',1043.4),('GJ','Gujarat',927.5),
 ('SK','Saurashtra & Kutch',539.9),('KG','Konkan & Goa',2870.8),('MM','Madhya Maharashtra',747.4),
 ('MW','Marathwada',642.8),('VB','Vidarbha',937.3),('CG','Chhattisgarh',1132.2),
 ('CA','Coastal Andhra',601.4),('TG','Telangana',734.8),('RY','Rayalaseema',408.6),
 ('TN','Tamil Nadu & Puducherry',328.4),('CK','Coastal Karnataka',3093.9),
 ('NK','North Interior Karnataka',480.8),('KA','South Interior Karnataka',678.4),
 ('KL','Kerala',2018.7),('LK','Lakshadweep',1026.6)]
S = lambda s: set(x.strip() for x in s.split(','))
EMP=S('Anuppur,Balaghat,Chhatarpur,Chhindwara,Damoh,Dindori,Jabalpur,Katni,Mandla,Narsimhapur,Panna,Rewa,Sagar,Satna,Seoni,Shahdol,Sidhi,Singrauli,Tikamgarh,Umaria')
WRJ=S('Barmer,Bikaner,Churu,Hanumangarh,Jaisalmer,Jalor,Jodhpur,Nagaur,Pali,Ganganagar')
WUP=S('Agra,Aligarh,Auraiya,Baghpat,Bareilly,Bijnor,Budaun,Bulandshahr,Etah,Etawah,Firozabad,Gautam Buddha Nagar,Ghaziabad,Hamirpur,Mahamaya Nagar,Jalaun,Jhansi,Jyotiba Phule Nagar,Kansiram Nagar,Lalitpur,Mahoba,Mainpuri,Mathura,Meerut,Moradabad,Muzaffarnagar,Pilibhit,Rampur,Saharanpur,Shahjahanpur')
KON=S('Mumbai,Mumbai Suburban,Raigarh,Ratnagiri,Sindhudurg,Thane')
MMH=S('Ahmadnagar,Dhule,Jalgaon,Kolhapur,Nandurbar,Nashik,Pune,Sangli,Satara,Solapur')
MTW=S('Aurangabad,Bid,Hingoli,Jalna,Latur,Nanded,Osmanabad,Parbhani')
CKA=S('Dakshina Kannada,Udupi,Uttara Kannada')
NIK=S('Bagalkot,Belgaum,Bidar,Bijapur,Dharwad,Gadag,Gulbarga,Haveri,Koppal,Raichur,Yadgir')
TEL=S('Adilabad,Hyderabad,Karimnagar,Khammam,Mahbubnagar,Medak,Nalgonda,Nizamabad,Rangareddy,Warangal')
RAY=S('Anantapur,Chittoor,Y.s.r.,Kurnool')
SHB=S('Darjiling,Jalpaiguri,Koch Bihar,Uttar Dinajpur,Dakshin Dinajpur,Maldah')
SAU=S('Amreli,Bhavnagar,Jamnagar,Junagadh,Kachchh,Porbandar,Rajkot,Surendranagar')
WHOLE={'Andaman & Nicobar Island':'AN','Arunanchal Pradesh':'AR','Assam':'AM','Meghalaya':'AM','Nagaland':'NM','Manipur':'NM',
 'Mizoram':'NM','Tripura':'NM','Sikkim':'SW','Odisha':'OR','Jharkhand':'JH','Bihar':'BR','Uttarakhand':'UK','Haryana':'HR',
 'Chandigarh':'HR','NCT of Delhi':'HR','Punjab':'PB','Himachal Pradesh':'HP','Jammu & Kashmir':'JK','Goa':'KG',
 'Chhattisgarh':'CG','Tamil Nadu':'TN','Kerala':'KL','Lakshadweep':'LK','Dadara & Nagar Havelli':'GJ'}
def region(st,d):
    if st in WHOLE: return WHOLE[st]
    if st=='Uttar Pradesh': return 'WU' if d in WUP else 'EU'
    if st=='Madhya Pradesh': return 'EM' if d in EMP else 'WM'
    if st=='Rajasthan': return 'WR' if d in WRJ else 'ER'
    if st=='Maharashtra': return 'KG' if d in KON else 'MM' if d in MMH else 'MW' if d in MTW else 'VB'
    if st=='Karnataka': return 'CK' if d in CKA else 'NK' if d in NIK else 'KA'
    if st=='Andhra Pradesh': return 'TG' if d in TEL else 'RY' if d in RAY else 'CA'
    if st=='West Bengal': return 'SW' if d in SHB else 'GW'
    if st=='Gujarat': return 'SK' if d in SAU else 'GJ'
    if st=='Daman & Diu': return 'SK' if d=='Diu' else 'GJ'
    if st=='Puducherry': return {'Mahe':'KL','Yanam':'CA'}.get(d,'TN')
    raise KeyError((st,d))

r=shapefile.Reader(SRC); parts={c:[] for c,_,_ in REG}
for sr in r.iterShapeRecords():
    d=sr.record.as_dict(); g=shape(sr.shape.__geo_interface__)
    parts[region(d['ST_NM'],d['DISTRICT'])].append(g if g.is_valid else g.buffer(0))
geo=[shapely.set_precision(unary_union(parts[c]),0.002) for c,_,_ in REG]
# drop slivers left by the dissolve, then simplify all borders together so neighbours still touch
def clean(g,code):
    ps=[p for p in (g.geoms if g.geom_type=='MultiPolygon' else [g]) if p.geom_type=='Polygon']
    big=max(p.area for p in ps); keep=[p for p in ps if p.area>(0.0002 if code in('AN','LK') else 0.004)]
    return shapely.MultiPolygon([shapely.Polygon(p.exterior,[h for h in p.interiors if shapely.Polygon(h).area>0.05]) for p in keep]) if keep else g
geo=[clean(g,c) for g,(c,_,_) in zip(geo,REG)]
try: simp=list(shapely.coverage_simplify(np.array(geo,dtype=object),0.035))
except Exception as e: print('coverage',e); simp=[g.simplify(0.02) for g in geo]
from pyproj import Geod
gd=Geod(ellps='WGS84'); out=[]
for (c,n,mm),g,f in zip(REG,simp,geo):
    rings=[]
    for p in (g.geoms if g.geom_type=='MultiPolygon' else [g]):
        rings.append([[round(x,3),round(y,3)] for x,y in p.exterior.coords[:-1]])
    area=abs(gd.geometry_area_perimeter(f)[0])/1e6; pt=f.representative_point() if c not in('AN','LK') else f.centroid
    out.append(dict(id=c,name=n,normal=mm,area=round(area),at=[round(pt.x,2),round(pt.y,2)],rings=rings))
json.dump(out,open(OUT,'w'),separators=(',',':'))
tot=sum(o['area'] for o in out); print('area',tot,'normal all-India',sum(o['area']*o['normal'] for o in out)/tot,'points',sum(len(r) for o in out for r in o['rings']))
