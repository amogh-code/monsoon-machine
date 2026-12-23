import sys; sys.path.insert(0,'/home/user/data'); from calib import *; from imd import IMD
w8=np.load(D+'weights.npz'); RW,AR,NM=w8['RW'],w8['area'],w8['normal']
def index(A,Y,ref=None):
    R=A[:,:,1:,0]; d=np.array([30,31,31,30.])[None,None,:,None]; q=np.einsum('myoji,rji->myor',R,RW); tot=(q*d).sum(2)   # member,year,region
    c=np.nanmean(tot,(0,1)) if ref is None else ref
    return 100*(((tot/c)*(AR*NM)).sum(-1)/(AR*NM).sum()-1),tot,c
if __name__=='__main__':
    for fn in sys.argv[1:]:
        z=np.load(fn); A,Y=z['A'],z['Y']; a,t,c=index(A,Y); m=np.nanmean(a,0); o=np.array([IMD[int(y)] for y in Y]); g=lambda k:np.corrcoef(m[k],o[k])[0,1]
        print(fn,'n',len(a),'all',round(g(Y>0),2),'50-99',round(g(Y<2000),2),'2000+',round(g(Y>=2000),2),'sd mean',m.std().round(1),'member noise',(a-m).std().round(1),'obs',o.std().round(1)); print({int(y):(round(x),round(k)) for y,x,k in zip(Y,o,m) if abs(x)>10})
