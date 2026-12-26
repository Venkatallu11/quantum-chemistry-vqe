import numpy as np,json,glob,itertools
from scipy.optimize import least_squares
import chem
from functools import reduce
load=lambda pat:json.load(open(glob.glob(pat)[0]))
rows=load('task82*.json')['rows']
labels=sorted({r['label'] for r in rows})
S,T,V,g,N=chem.integrals([('H',(i,0.,0.)) for i in range(4)])
_,C,h=chem.rhf(S,T,V,g,N,4)
g=np.einsum('pi,qj,pqrs,rk,sl->ijkl',C,C,g,C,C)
a=np.zeros((4,16,16))
for i,j in itertools.product(range(4),range(16)):
 if j>>i&1:a[i,j-2**i,j]=(-1)**((j%(2**i)).bit_count())
b=[3,5,6,9,10,12]
E=np.einsum('pji,qjk->pqik',a,a)[:,:,b][:,:,:,b]
F=np.einsum('ij,ijab->ab',C.T@h@C,E)+.5*np.einsum('ijkl,ijac,klcb->ab',g,E,E)-.5*np.einsum('ijjl,ilab->ab',g,E)
I=np.eye(6)
W=np.einsum('ijkl,ijab,klcd->acbd',g,E,E).reshape(36,36)
H=np.kron(I,F)+np.kron(F,I)+W+N*np.eye(36)
ev,v=np.linalg.eigh(H)
L,U=np.linalg.eigh(v[:,0].reshape(6,6))
ix=np.argsort(-abs(L));L=L[ix];U=U[:,ix]
for i,(j,s) in enumerate([(3,-1),(5,-1),(6,-1),(10,-1),(9,1),(12,-1)]):U[:,i]*=s*np.sign(U[b.index(j),i])
pa=dict(I=np.eye(2),Z=np.diag([1,-1]),X=np.eye(2)[::-1],Y=np.array([[0,-1j],[1j,0]]))
P=np.array([reduce(np.kron,map(pa.get,l))[b][:,b].real for l in labels])
pairs=list(itertools.combinations(range(6),2))
names=['u_'+str(i) for i in range(6)]+[f'(u{i}+u{j})' for i,j in pairs]
R=np.vstack([I,[(I[i]+I[j])/np.sqrt(2) for i,j in pairs]])
pred=lambda x:np.einsum('ni,lij,nj->nl',x,P,x)
A=np.zeros((4,16,len(labels)))
def counts(pat):
 d=load(pat)['counts'];q=load('task49*json')
 for n,c in zip(q['target_slots'],q['counts_list']):d.setdefault(n+'|g3',c)
 return np.array([[[d[n+'|g'+str(k)].get(f'{i:05b}',0) for i in range(16)] for k in range(4)] for n in names])
hw=counts('task73*counts*')
for j,l in enumerate(labels):
 rs=[r for r in rows if r['label']==l]
 k=rs[0]['group']
 vals=np.array([[s*(-1)**((i&m).bit_count()) for i in range(16)] for s in [1,-1] for m in range(1,16)])
 x=hw[[names.index(r['slot']) for r in rs],k]
 good=np.max(abs(x@vals.T/x.sum(1,keepdims=True)-np.array([r['raw_exp'] for r in rs])[:,None]),0)<1e-7
 assert good.sum()==1
 A[k,:,j]=vals[good][0]
def observe(c):
 return np.einsum('ngi,gil->nl',c/c.sum(2,keepdims=True),A)
rat=np.zeros((21,36))
for r in rows:
 i,j=names.index(r['slot']),labels.index(r['label'])
 assert abs(observe(hw)[i,j]-r['raw_exp'])<1e-7
 rat[i,j]=r['correction_ratio']
raw=observe(hw)
sigma=np.full_like(raw,np.inf)
for row in rows:
 sigma[names.index(row['slot']),labels.index(row['label'])]=row['sigma']
def frame(train,obs):
 # only training outcomes enter each fit, exact classical Schmidt frame as prior
 def unpack(t):
  G=np.zeros((6,6)); G[np.triu_indices(6,1)]=t
  W=G-G.T
  return U@np.linalg.solve(I-W,I+W)
 ans=least_squares(lambda t:(pred(R[train]@unpack(t).T)-obs[train]).ravel(),np.zeros(15),ftol=1e-10)
 assert ans.success and np.linalg.matrix_rank(ans.jac)==15
 return pred(R@unpack(ans.x).T)
def scan(train,test,mode):
 use=np.isfinite(sigma)
 if mode=='unclipped':use&=abs(raw*rat)<.999999
 if mode=='fresh':use[:3,A[3,0]!=0]=False
 if mode=='fresh':
  # Remove reused GC3 from fitting too by dropping their three slots.
  train=train[train>=3];test=test[test>=3]
 def evaluate(a):
  obs=np.clip(raw*(1+a*(rat-1)),-1,1)
  e=((frame(train,obs)-obs)/sigma)**2
  return e
 grid=np.arange(31)/10
 scores=[evaluate(a) for a in grid]
 selected=np.argmin([e[train][use[train]].mean() for e in scores])
 old,new=scores[10],scores[selected]
 print(mode,len(test),grid[selected],old[test][use[test]].mean(),new[test][use[test]].mean(),use[test].sum())
 return old,new
slots=np.arange(21)
old,new=scan(slots,slots,'full')
print('locked chi2/dof',old.sum()/717)
assert abs(old.sum()/717-5.9286)<.003
for mode in ['all','unclipped','fresh']:
 for part in [0,1]:scan(slots[part::2],slots[1-part::2],mode)
# Four Z expectations must sum to zero at two-particle occupation.
single=np.array([l.count('Z')==1 and set(l)<=set('IZ') for l in labels])
assert single.sum()==4 and np.max(abs(P[single].sum(0)))==0
for model in ['task73*counts.json','task80*forte-1_counts.json','task80*ideal_counts.json']:
 c=counts(model)[:,0]
 deficit=(c@(2-np.array([i.bit_count() for i in range(16)])))/c.sum(1)
 print(model,deficit.mean(),deficit.min(),deficit.max(),sum(deficit>0))
for alpha in [1.,1.8]:
 y=np.clip(raw*(1+alpha*(rat-1)),-1,1)
 sq=((frame(slots,y)-y)/sigma)**2
 floor=(y[:,single].sum(1)**2/(sigma[:,single]**2).sum(1))
 print(alpha,'Z floor',floor.sum(),'Z total',sq[:,single].sum(),'GC0',sq[:,A[0,0]!=0].sum(),'total',sq.sum())
 print('per group',[round(float(sq[:,A[k,0]!=0].sum()),2) for k in range(4)])
