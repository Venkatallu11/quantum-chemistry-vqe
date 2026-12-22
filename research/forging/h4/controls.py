from task86 import *
# Classical Krylov sequence from Hartree-Fock
vec=I[0]; V=np.kron(vec,vec)[None,:]
for k in range(1,11):
 print('Krylov',k,(np.linalg.eigvalsh(V@H@V.T)[0]-ev[0])*627.509)
 r=V[-1]@H
 for _ in range(2):r-=(V@r)@V
 V=np.vstack([V,r/np.linalg.norm(r)])
rng=np.random.default_rng(861)
z=[]
for _ in range(500):
 Q=np.zeros_like(I)
 for m in [odd,~odd]:
  Q[np.ix_(m,m)]=np.linalg.qr(rng.normal(size=(m.sum(),m.sum())))[0]
 z.append((solve(Q)-ev[0])*627.509)
print('random')
summary(np.array(z))
print('exact symmetry space dimension',sum(odd)*(sum(odd)+1)//2+3)
