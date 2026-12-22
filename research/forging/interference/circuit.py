from core import *
# bit order: index zero is least significant
size=1<<int(n)
z=np.arange(size)
pc=np.array([int(x).bit_count() for x in z])
diag=np.zeros((20,size));diag[:,b]=Q
def flip(P,bit,p):
 return (1-p)*P+p*P[:,z^bit]
def read(P,r):
 for t in range(int(n)):P=flip(P,1<<t,r)
 return P
def compile_pair(a,j):
 delta=int(a)^int(j)
 pivot=delta&-delta
 targets=[1<<t for t in range(int(n)) if (1<<t)&(delta^pivot)]
 return pivot,targets
def run(p2,p1,r,prep,phase,drift):
 # After each CNOT a complete local depolarization with probability p2.
 # Push each Pauli component through remaining Clifford gates to output XOR.
 # phase is independent pre-circuit Z probability. drift is pivot Rz per CX
 # (commuting with CX and covariant depolarization).
 out=np.zeros((20,m,m,2))
 pop=read((1-prep)*diag**2+prep/size,r)
 for pivot in [1<<t for t in range(int(n))]:
  ii,kk,jj=np.where(allowed[:,:,None]&allowed[:,None,:] & (np.arange(m)[None,:,None]!=np.arange(m)))
  diff=b[kk]^b[jj]
  sel=(diff&-diff)==pivot
  ii,kk,jj=ii[sel],kk[sel],jj[sel]
  diff=diff[sel]
  for delta in np.unique(diff):
   ids=diff==delta
   i,k,j=ii[ids],kk[ids],jj[ids]
   _,targets=compile_pair(0,delta)
   # CNOT fanout is its own inverse
   idx=z.copy()
   for t in targets: idx^=np.where(z&pivot,t,0)
   x=diag[i][:,idx]
   V=(1-2*phase)**int(pc[delta])*np.cos(drift*len(targets))
   P=(x*x+x[:,z^pivot]**2)/2+np.where(z&pivot,-1,1)*V*x*x[:,z^pivot]
   plus=idx[b[k]]&~pivot
   minus=plus|pivot
   rows=np.arange(len(i))
   if not any([p2,p1,r,prep,phase,drift]):
    assert np.allclose(P[rows,plus],(Q[i,k]+Q[i,j])**2/2,atol=1e-12,rtol=0)
    assert np.allclose(P[rows,minus],(Q[i,k]-Q[i,j])**2/2,atol=1e-12,rtol=0)
   P=(1-prep)*P+prep/size
   suffix=0
   for t in reversed(targets):
    # X on control flips subsequent targets. Z on control flips H result.
    T=flip(flip(flip(P,t,.5),pivot,.5),suffix,.5)
    P=(1-p2)*P+p2*T
    suffix^=t
   P=read(flip(P,pivot,p1/2),r)
   assert np.allclose(P.sum(1),1) and P.min()>-1e-12
   out[i,k,j]=np.stack([P[rows,plus],P[rows,minus]],1)
 return pop,out
if __name__=='__main__':
 run(0,0,0,0,0,0)
 print('zero noise checks passed',sum(allowed.sum(1)*(allowed.sum(1)-1)))
