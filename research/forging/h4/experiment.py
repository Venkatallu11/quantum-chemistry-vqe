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
print(ev[0],L,U.round(3))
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
print('ideal rmse',np.sqrt(np.mean((observe(counts('task80*ideal*'))-pred(R@U.T))**2)))
def energy(x,parts=False):
 D=x[:,:,None]*x[:,None,:]
 V=np.array([D[t+6]-(D[i]+D[j])/2 for t,(i,j) in enumerate(pairs)])
 def quad(d):return (np.kron(d,d)*W).sum()
 diag=sum(L[i]**2*(2*(F*D[i]).sum()+quad(D[i])) for i in range(6))+N
 off=2*sum(L[i]*L[j]*quad(d) for (i,j),d in zip(pairs,V))
 return np.array([diag,off]) if parts else (diag+off-ev[0])*627.509
truth=energy(R@U.T,True)
assert abs(energy(R@U.T))<1e-7
def fit(y,w):
 M=np.vstack([P.reshape(36,36),np.eye(6).reshape(1,36)])
 z=np.linalg.lstsq(M,np.vstack([y.T,np.ones(21)]),rcond=None)[0].T.reshape(-1,6,6)
 x=np.linalg.eigh(z)[1][:,:,-1]
 def polar(x):
  u,s,v=np.linalg.svd(x,False)
  return u@v
 # align signs using all pair projectors
 signs=np.array([[1,*s] for s in itertools.product([-1,1],repeat=5)])
 B=polar(x[:6])
 bases=signs[:,:,None]*B
 projected=np.einsum('si,bij->bsj',R,bases)
 score=np.einsum('bsi,sij,bsj->bs',projected,z,projected)
 J=bases[np.argmin(((score-1)**2).sum(1))]
 def joint(J,w):
  def fun(t):
   Q=J.copy()
   for a,(i,j) in zip(t,pairs):
    c,s=np.cos(a),np.sin(a)
    Q[[i,j]]=[[c,s],[-s,c]]@Q[[i,j]]
   return Q
  sol=least_squares(lambda t:((pred(R@fun(t))-y)*w).ravel(),np.zeros(15),max_nfev=35,ftol=1e-8)
  return R@fun(sol.x)
 return joint(J,1),joint(J,w)
def run(c,mode):
 c=c.copy()
 if mode!='locked':c[:,0,[i for i in range(16) if i not in b]]=0
 y=observe(c)
 if mode!='raw':
  r=rat.copy()
  if mode!='locked':r[:,A[0,0]!=0]=1
  y=np.clip(y*r,-1,1)
 return fit(y,1/np.sqrt(np.maximum(1-y*y,.05)))
print('truth',truth)
for mode in ['locked','raw','hybrid']:
 for x in run(hw,mode):
  print(mode,energy(x),(energy(x,True)-truth)*627.509)
# Inversion sectors from occupied orbital parities, assigned by measured GC0 votes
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
for m in ['locked','raw','hybrid']:
 x=symmetry(hw,m)
 print('sym',m,energy(x),(energy(x,True)-truth)*627.509)
rng=np.random.default_rng(8501)
def sample(c):
 n=c.sum(2)
 return rng.multinomial(n,c/n[:,:,None])
def trial(c):
 return [energy(run(c,'locked')[0])]+[energy(symmetry(c,m)) for m in ['locked','raw','hybrid']]
def summary(z):
 print('median, 5/95, below 1, below .25, max')
 print(np.vstack([np.percentile(z,[50,5,95],axis=0),(z<1).mean(0),(z<.25).mean(0),z.max(0)]).round(4),flush=True)
if __name__=='__main__':
 for p in ['hw','ideal','forte']:
  c=hw if p=='hw' else counts('task80*'+p+'*')
  print(p if p=='hw' else p+' plus three hardware circuits',trial(c),flush=True)
  z=np.array([trial(sample(c)) for _ in range(100)])
  np.savetxt(p+'.csv',z,delimiter=',',header='joint_locked,sym_locked,sym_filtered_raw,sym_filtered_hybrid')
  summary(z)
