import numpy as np,sys,csv
import os
early=os.getenv('EARLY')=='1'
data=np.load(os.getenv('PANEL','h8_1.6.npz'))
F,D,N,b,ref,n,d=[data[k] for k in 'F D N b ref n d'.split()]
m=len(b)
def H(x):
 x=x.reshape(m,m)
 return (F@x+x@F.T+N*x+(D@x@D.transpose(0,2,1)).sum(0)).ravel()
def ritz(B,depth):
 A=np.array([H(x) for x in B])
 vals=[]
 for k in range(depth+1):
  e,U=np.linalg.eigh(B@A.T)
  psi=U[:,0]@B
  vals.append(e[0])
  if k==depth:break
  r=U[:,0]@A-e[0]*psi
  if early and depth==3:
   diag=(F.diagonal()[:,None]+F.diagonal()+N+np.einsum("iaa,ibb->ab",D,D)).ravel()
   r/=np.maximum(diag-e[0],.2)
  for _ in range(2):r-=(B@r)@B
  if np.linalg.norm(r)<1e-10:
   vals.extend([e[0]]*(depth-k));break
  r/=np.linalg.norm(r)
  B=np.vstack((B,r));A=np.vstack((A,H(r)))
 return psi,(np.array(vals)-ref)*627.509
hf=np.eye(1,m*m)
seed,_=ritz(hf,3)
lam,Q=np.linalg.eigh(seed.reshape(m,m))
ix=np.argsort(-abs(lam))
Q=Q[:,ix].T[:20];lam=lam[ix][:20]
_,base=ritz(hf,54)
parity=np.array([sum(i for i in range(int(n)) if x>>i&1)%2 for x in b])
allowed=parity[None,:]==parity[np.argmax(abs(Q),axis=1),None]
