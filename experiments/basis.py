import numpy as np
st=np.load('/home/user/data/era5/static.npz'); glat=st['glat']; glon=np.arange(96)*3.75; LO,LA=np.meshgrid(glon,glat); sea=st['lsm']<0.5
SY,SX=7.0,12.0
C=[]
for la in (-26,-13,0,13,26):
    for lo in np.arange(40 if la%2==0 else 40,292,20):
        P=np.exp(-.5*((LA-la)/SY)**2-.5*((LO-lo)/SX)**2)
        if (P*sea).sum()/P.sum()>0.45: C.append((la,float(lo)))
C=np.array(C); B=np.stack([np.exp(-.5*((LA-a)/SY)**2-.5*((LO-o)/SX)**2) for a,o in C])   # n,48,96
W=(np.cos(np.radians(glat))[:,None]*sea*(abs(LA)<36)*(LO>32)*(LO<292))
M=(B*W).reshape(len(C),-1); G=M@B.reshape(len(C),-1).T+0.02*np.eye(len(C))*np.diag(M@B.reshape(len(C),-1).T).mean()
def project(F): return np.linalg.solve(G,M@F.reshape(-1,48*96).T).T
if __name__=='__main__': print(len(C)); print(C.tolist())
