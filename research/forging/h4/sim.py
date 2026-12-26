import numpy as np,json,glob,itertools
from scipy.optimize import least_squares
import chem
from functools import reduce
plan=np.load('plan.npz')
A,labels=plan['A'],plan['labels']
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
def observe(c):
 return np.einsum('ngi,gil->nl',c/c.sum(2,keepdims=True),A)
odd=np.array([1,0,1,1,0,1],bool)
def symmetry(c,mode):
 c=c.copy()
 if mode!='locked':c[:,0,[i for i in range(16) if i not in b]]=0
 y=observe(c)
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

def simulator():
    # Joint eigenspaces of each commuting Pauli family on full four-qubit space.
    M=np.array([reduce(np.kron,map(pa.get,l)) for l in labels])
    X=np.zeros((21,16));X[:,b]=R@U.T
    probs=np.zeros((21,4,16))
    for k in range(4):
        for a in np.unique(A[k],axis=0):
            Y=X.astype(complex)
            for j in np.flatnonzero(a):Y=(Y+a[j]*Y@M[j])/2
            bins=(A[k]==a).all(1)
            probs[:,k,bins]=(abs(Y)**2).sum(1)[:,None]/bins.sum()
    assert np.allclose(probs.sum(2),1)
    assert np.allclose(observe(probs),pred(R@U.T))
    return probs
# Generate a new approximate preparation for every geometry, without FCI input
B=np.kron(I[0],I[0])[None,:]
for step in range(10):
    vals,V=np.linalg.eigh(B@H@B.T)
    if step==3:
        psi=V[:,0]@B
        seed_energy=vals[0]
    r=H@B[-1]
    for _ in range(2): r-=(B@r)@B
    B=np.vstack([B,r/np.linalg.norm(r)])
w,U=np.linalg.eigh(psi.reshape(6,6))
U=U[:,np.argsort(-abs(w))]
probs=simulator()
rng=np.random.default_rng(87000+round(distance*100))
out=[]
for p in [0.,.05]:
    for rep in range(100):
        draws=rng.multinomial(1100,(1-p)*probs+p/16)
        out.append([p,rep,*solve(symmetry(draws,'raw')[:6])])
controls=[solve(plan['Q'])[-1],seed_energy,solve(U.T)[-1],vals[0]]
ref=np.linalg.eigvalsh(H)[0]
z=np.array(out)
z[:,2:]=(z[:,2:]-ref)*627.509
assert z[:,2:].min()>-1e-6
np.savetxt(f'runs_{distance}.csv',z,delimiter=',',header='uniform_noise,trial,paired,cross,residual')
print(distance,*((np.array(controls)-ref)*627.509),*[v for a in np.split(z,2) for v in [np.median(a[:,-1]),np.percentile(a[:,-1],95),max(a[:,-1]),sum(a[:,-1]<.25)]])
