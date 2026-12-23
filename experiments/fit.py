"""Turn the experiments into the instant answer and the year check.  fit.py HIND.npz OUT.npz [RAND.npz ...]"""
import sys,json; sys.path.insert(0,'/home/user/data'); from calib import *; from skill2 import index; from basis import B,project,M,G; from imd import IMD
hind,out=sys.argv[1:3]; W8=np.load(D+'weights.npz'); RW,AR,NM=W8['RW'],W8['area'],W8['normal']; da=np.array([30,31,31,30.])
z=np.load(hind); A,Y=z['A'],z['Y']; a,tot,c=index(A,Y); m=a.mean(0); o=np.array([IMD[int(y)] for y in Y])
S=np.fromfile(D+'sst_years.bin','<f4').reshape(77,12,48,96)[:,5:9].mean(1); Sm=S.mean(0); S=S-Sm
X=[project(S)]*len(A); Yr=[(tot[k]/c-1) for k in range(len(A))]
for f in sys.argv[3:]:
    q=np.load(f); r=np.einsum('yoji,rji->yor',q['A'][:,1:,0],RW); r=(r*da[None,:,None]).sum(1)/c-1; ok=~np.isnan(r[:,0]); X.append(project(q['X'][ok])); Yr.append(r[ok])
X=np.concatenate(X); T=np.concatenate(Yr); wv=AR*NM/(AR*NM).sum(); TT=np.clip(T,-1,2)
def fit(X,T,lam): return np.linalg.solve(X.T@X+lam*len(X)*np.eye(X.shape[1])*np.diag(X.T@X).mean()/len(X),X.T@(T-T.mean(0)))
rng=np.random.default_rng(0); idx=rng.permutation(len(X)); best=None
for lam in (.003,.01,.03,.1,.3,1,3):
    e=np.zeros(len(X)); 
    for f in range(8): te=idx[f::8]; tr=np.setdiff1d(idx,te); C=fit(X[tr],TT[tr],lam); e[te]=(X[te]@C)@wv
    r=np.corrcoef(e,TT@wv)[0,1]; print('lam',lam,'cv r all-India single seasons',round(r,3)); best=max(best or (0,0),(r,lam))
C=fit(X,TT,best[1]); K=(C.T@np.linalg.solve(G,M)).reshape(36,48,96)
pe=100*(X[:77]@C)@wv; print('instant vs ensemble mean',np.corrcoef(pe,m)[0,1].round(2),'instant vs measured',np.corrcoef(pe,o)[0,1].round(2),'sd instant',pe.std().round(1),'ensemble mean',m.std().round(1))
# one honest scaling number: the engine swings more than the real monsoon
r=np.corrcoef(m,o)[0,1]; damp=float(o.std()/a.std()); mach=(m-m.mean())*damp
print('r',r.round(2),'damp',round(damp,2),'machine sd',mach.std().round(1)); n34=S[:,abs(glat)<5][:,:,(glon>=190)&(glon<=240)].mean((1,2)); print('nino34 vs machine',np.corrcoef(n34,m)[0,1].round(2),'obs',np.corrcoef(n34,o)[0,1].round(2))
dry=o<=-10; wet=o>=10; print('droughts called below normal',int((mach[dry]<0).sum()),dry.sum(),'wet called above',int((mach[wet]>0).sum()),wet.sum(),'sign all',int((np.sign(mach)==np.sign(o)).sum()))
ctl=(np.nanmean(A[:,:,1:,0],(0,1))[None]*1); ctl=np.einsum('oji,rji->or',ctl[0],RW)
for y in (1965,1972,1982,1987,1988,1994,1997,2002,2009,2010,2015,2019,2023,2026): i=y-1950; print(y,'obs',round(o[i]),'ens',round(mach[i]),'instant',round(pe[i]*damp))
cor=lambda v:np.nan_to_num(np.tensordot((v-v.mean())/v.std(),S,1)/77/S.std(0)); fp=np.stack([cor(o),cor(m)]); wo=(np.cos(np.radians(LA))*(land<.5)*(abs(LA)<30)*(LO>40)*(LO<285)); print('fingerprint pattern r',corr(fp[0],fp[1],wo/w)[0].round(2))
line=f'The machine was told only the sea temperatures. It got {int((mach[dry]<0).sum())} of {int(dry.sum())} big droughts on the dry side.'
miss=[int(y) for y,x,k in zip(Y,o,mach) if x<=-10 and k>=0]; line+=' It missed '+(', '.join(map(str,miss[:-1]))+' and ' if len(miss)>1 else '')+str(miss[-1])+'.' if miss else ''
moods=[['El Niño',1972],['La Niña',1988],['Indian dipole',1994]]
dares=[dict(say='Dry out India',hint='Find the warm spot that starves India of rain',below=-12,cheer='Bone dry',art='dry'),dict(say='Make it pour',hint='Get India 12% more rain than normal',above=12,cheer='It pours',art='wet'),dict(say='El Niño is here. Save the rain.',hint='The Pacific is locked. Use the Indian Ocean.',above=0,locked=True,year=1972,cheer='Monsoon saved',art='nino')]
np.savez(out,finger=fp.astype('f4'),K=(K*damp).astype('f4'),control=ctl,machine=mach,score_line=line,damp=damp,moods=json.dumps(moods),dares=json.dumps(dares)); np.save(out.replace('.npz','_map.npy'),np.tensordot(wv,K,1)*damp)
