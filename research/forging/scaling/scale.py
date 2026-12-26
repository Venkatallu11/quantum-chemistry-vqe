import numpy as np, chem, sys
from scipy.sparse.linalg import LinearOperator,eigsh
n=int(sys.argv[1]);d=float(sys.argv[2])
S,T,V,g,N=chem.integrals([('H',(i*d,0.,0.)) for i in range(n)])
hf,C,h=chem.rhf(S,T,V,g,N,n)
g=np.einsum('pi,qj,pqrs,rk,sl->ijkl',C,C,g,C,C,optimize=True)
b=[i for i in range(2**n) if i.bit_count()==n//2]
m=len(b)
E=np.zeros((n,n,m,m))
for t,v in enumerate(b):
 for j in range(n):
  if not v>>j&1:continue
  a=v^(1<<j)
  for i in range(n):
   if a>>i&1:continue
   E[i,j,b.index(a|(1<<i)),t]=(-1)**((v%(1<<j)).bit_count()+(a%(1<<i)).bit_count())
F=np.einsum('ij,ijab->ab',C.T@h@C-.5*np.einsum('ijjl->il',g),E)+.5*np.einsum('ijkl,ijac,klcb->ab',g,E,E,optimize=True)
w,Y=np.linalg.eigh(g.reshape(n*n,-1))
D=((Y[:,w>1e-13]*np.sqrt(w[w>1e-13])).T@E.reshape(n*n,-1)).reshape(-1,m,m)
def H(x):
 x=x.reshape(m,m)
 return (F@x+x@F.T+N*x+(D@x@D.transpose(0,2,1)).sum(0)).ravel()
v=np.zeros(m*m);v[0]=1
assert abs(H(v)[0]-hf)<1e-6
def ritz(B):
 A=np.array([H(x) for x in B])
 a,W=np.linalg.eigh(B@A.T)
 return a[0],W[:,0]@B,W[:,0]@A
B=v[None]
for k in range(1,11):
 if k in [4,10]:
  energy,psi,_=ritz(B)
  if k==4:seed=psi.copy()
 r=H(B[-1])
 for _ in range(2):r-=(B@r)@B
 B=np.vstack([B,r/np.linalg.norm(r)])
a,Q=np.linalg.eigh(seed.reshape(m,m))
Q=Q[:,np.argsort(-abs(a))].T
out=[]
for rank in sorted(set([6,min(20,m),m])):
 P=np.array([np.kron(q,q) for q in Q[:rank]])
 e,x,_=ritz(P)
 extra=[(np.kron(q,Q[0])+np.kron(Q[0],q))/np.sqrt(2) for q in Q[1:rank]]
 P=np.vstack([P,extra])
 f,x,y=ritz(P)
 r=y-f*x
 vals=[e,f]
 for j in range(6):
  r-=(P@r)@P
  if np.linalg.norm(r)>1e-10:
   P=np.vstack([P,r/np.linalg.norm(r)])
   f,x,y=ritz(P)
   r=y-f*x
  vals.append(f)
 out.append([rank,vals])
ref,q=eigsh(LinearOperator((m*m,m*m),matvec=H,dtype=float),k=1,which='SA',tol=1e-11,v0=np.random.default_rng(88).normal(size=m*m))
assert np.linalg.norm(H(q[:,0])-ref[0]*q[:,0])<1e-8
for rank,vals in out:
 print(n,d,m,rank,ref[0],*np.round((np.array([energy,*vals])-ref[0])*627.509,7))
