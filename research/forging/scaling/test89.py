import numpy as np,sys,csv
data=np.load(sys.argv[1])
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
assert np.max(abs(Q[~allowed]))<1e-5
def measure(rng,shots,p,raw=False):
 # computational readout with independent symmetric bit flips
 bins=np.arange(2**int(n))
 dist=np.array([int(i).bit_count() for i in bins])[b[:,None]^bins]
 T=p**dist*(1-p)**(int(n)-dist)
 counts=rng.multinomial(shots,(Q**2)@T)[:,b]*allowed
 if raw:return np.sqrt(counts/shots)
 X=np.sqrt(counts/shots)*np.where(Q<0,-1,1)
 u,s,v=np.linalg.svd(X,full_matrices=False)
 assert min(s)>1e-6
 return u@v,counts.sum()/(shots*len(Q))
def models(X):
 # low-cost compressed restart vs full cross space
 start=((X.T*lam)@X).reshape(1,-1)
 _,small=ritz(start/np.linalg.norm(start),10)
 B=np.array([np.outer(q,q).ravel() for q in X]+[((np.outer(q,X[0])+np.outer(X[0],q))/np.sqrt(2)).ravel() for q in X[1:]])
 _,full=ritz(B,10)
 return small,full
if __name__ == '__main__':
 with open(sys.argv[1]+'.csv','w') as f:
  w=csv.writer(f);w.writerow('n d shots flip rep retained restart6 restart10 cross6 cross10 hf11 hf15 hf49 hf53'.split())
  for shots,p in [(0,0),(1100,0),(1100,.02),(4400,.02)]:
   for rep in range(50 if shots else 1):
    rng=np.random.default_rng([89,int(n),int(10*d),shots,int(100*p),rep])
    X,rate=measure(rng,shots,p) if shots else (Q,1.)
    a,c=models(X)
    w.writerow([n,d,shots,p,rep,rate,a[6],a[10],c[6],c[10],*base[[10,14,48,52]]])
   f.flush()
   print(n,d,shots,p,rate,a[6],a[10],c[6],c[10],base[10],base[14],flush=True)
