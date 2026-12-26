from experiment import *
for backend in ["ideal","forte-1"]:
 d=load('task59*.json')['done']
 c=np.array([[[q.get(f'{i:05b}',0) for i in range(16)] for q in d[backend+'|'+n]['counts']] for n in names])
 print(backend,'high shot filtered raw',energy(symmetry(c,'raw')),flush=True)
 for shots in [1100,4400]:
  z=[]
  for _ in range(100):
   x=rng.multinomial(shots,np.concatenate([c,20000-c.sum(2,keepdims=True)],2)/20000)[:,:,:16]
   z.append(energy(symmetry(x,'raw')))
  print(backend,shots)
  summary(np.array(z)[:,None])
parity=np.kron(1-2*odd,1-2*odd)
assert np.max(abs(H*parity[:,None]-H*parity))<1e-8
for k in range(1,7):
 psi=((U[:,:k]*L[:k])@U[:,:k].T).flatten()
 print('rank',k,'error',(psi@H@psi/(psi@psi)-ev[0])*627.509)
