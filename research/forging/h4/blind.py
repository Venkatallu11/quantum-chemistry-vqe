import sys
import numpy as np,json,glob,itertools
from scipy.optimize import least_squares
import chem
from functools import reduce
load=lambda pat:json.load(open(glob.glob(pat)[0]))
rows=load('task82*.json')['rows']
labels=sorted({r['label'] for r in rows})
distance=float(__import__("sys").argv[1])
S,T,V,g,N=chem.integrals([('H',(i*distance,0.,0.)) for i in range(4)])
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
odd=np.array([1,0,1,1,0,1],bool)
def symmetry(c,mode):
 c=c.copy()
 if mode!='locked':c[:,0,[i for i in range(16) if i not in b]]=0
 y=observe(c)
 r=rat.copy()
 if mode!='locked':r[:,A[0,0]!=0]=1
 if mode!='raw':y=np.clip(y*r,-1,1)
 d=c[:6,0][:,b]
 sector=np.argsort((d@odd)/d.sum(1))[:2]
 even=np.isin(np.arange(6),sector)
 B=np.zeros_like(I)
 from scipy.optimize import linear_sum_assignment
 i,j=linear_sum_assignment(-d.astype(float)+1e6*(even[:,None]==odd))
 B[i,j]=1
 signs=np.array([[1,*s] for s in itertools.product([-1,1],repeat=5)])
 bases=signs[:,:,None]*B
 J=min(bases,key=lambda z:np.sum((pred(R@z)-y)**2))
 ij=[(i,j) for i,j in pairs if even[i]==even[j]]
 def fun(t):
  Q=J.copy()
  for a,(i,j) in zip(t,ij):
   c,s=np.cos(a),np.sin(a)
   Q[[i,j]]=[[c,s],[-s,c]]@Q[[i,j]]
  return R@Q
 sol=least_squares(lambda t:(pred(fun(t))-y).ravel(),np.zeros(len(ij)),max_nfev=40)
 return fun(sol.x)
def solve(Q):
    # Paired determinants, then symmetry-allowed couplings to dominant pair.
    D=np.array([np.kron(q,q) for q in Q])
    e,w=np.linalg.eigh(D@H@D.T)
    lead=np.argmax(abs(w[:,0]))
    sectors=(Q**2@odd)>.5
    S=np.array([(np.kron(q,Q[lead])+np.kron(Q[lead],q))/np.sqrt(2)
                for i,q in enumerate(Q) if i!=lead and sectors[i]==sectors[lead]])
    B=np.vstack([D,S])
    assert np.allclose(B@B.T,np.eye(len(B)))
    f,u=np.linalg.eigh(B@H@B.T)
    # add a single normalized residual direction to this subspace
    psi=u[:,0]@B
    r=H@psi-f[0]*psi
    if np.linalg.norm(r)<1e-10:return np.array([e[0],f[0],f[0]])
    T=np.vstack([B,r/np.linalg.norm(r)])
    return np.array([e[0],f[0],np.linalg.eigvalsh(T@H@T.T)[0]])

Q=symmetry(hw,'raw')[:6]
estimate=solve(Q)
print(distance,*estimate)
if '--plan' in sys.argv: np.savez('plan.npz',Q=Q,A=A,labels=labels)
