from core import *
# Remove orbital bits 6,7. Even and odd orbital parities fix them uniquely.
code=b%64
assert all(len(np.unique(code[s]))==sum(s) for s in allowed)
z=np.arange(64)
def prep(x):
 gates=[]
 for k in range(6):
  y=x.reshape(2**k,2,-1)
  u,v=(y[:,:,0] if k==5 else np.linalg.norm(y,axis=2)).T
  theta=2*np.arctan2(v,u)
  for j in range(2**k):
   gray=j^(j>>1)
   a=sum(t*(-1)**((i&gray).bit_count()) for i,t in enumerate(theta))/len(theta)
   if abs(a)>1e-13:gates.append(('ry',5-k,a))
   if k:
    h=(j+1)%len(theta)
    gates.append(('cx',6-k+(gray^h^(h>>1)).bit_length()-1,5-k))
 return gates
# Rz frames are virtual; Rx(+pi/2), Rz(theta), Rx(-pi/2) implements Ry
def native(gates):
 for op,i,t in gates:
  if op=='ry':
   yield ('gpi2',i,0);yield ('rz',i,t);yield ('gpi2',i,.5)
  elif op=='h':
   yield ('rz',i,np.pi);yield ('gpi2',i,.25)
  else:
   yield from native([('h',t,0)])
   yield ('zz',i,t)
   for q in [i,t]:yield ('rz',q,-np.pi/2)
   yield from native([('h',t,0)])
def twirl(r,q):
 a=1<<q
 return .5*(r+r[np.ix_(z^a,z^a)])*(((z[:,None]^z)&a)==0)
def apply(r,gates,p1,p2):
 for op,i,t in native(gates):
  bit=1<<i
  s=1-2*((z&bit)>0)
  if op=='gpi2':
   u=-1j*np.exp(-2j*np.pi*t*s)
   r=(r+u[:,None]*r[z^bit])/np.sqrt(2)
   r=(r+u.conj()*r[:,z^bit])/np.sqrt(2)
   if p1:r=(1-p1)*r+p1*twirl(r,i)
  else:
   phase=t/2 if op=='rz' else np.pi/4*(1-2*((z&(1<<t))>0))
   v=np.exp(-1j*s*phase)
   r=v[:,None]*r*v.conj()
   if op=='zz' and p2:r=(1-p2)*r+p2*twirl(twirl(r,i),t)
 return r
def read(r,p):
 x=r.diagonal().real.clip(0)
 for j in range(6):x=(1-p)*x+p*x[z^(1<<j)]
 assert abs(x.sum()-1)<1e-10
 return x/x.sum()
def mixer(delta):
 pivot=int(delta&-delta).bit_length()-1
 return [('cx',pivot,i) for i in range(6) if (delta>>i)&1 and i!=pivot]+[('h',pivot,0)]
def panel(p1,p2,p):
 pop=[];mix=[];cost=[]
 for idx,s in enumerate(allowed):
  x=np.zeros(64);x[code[s]]=Q[idx,s]
  gates=prep(x)
  cost.append([sum(o==g for o,*_ in native(gates)) for g in ['gpi2','zz']])
  r=apply(np.diag((z==0)*1.),gates,p1,p2)
  if not (p1 or p2):assert np.allclose(r,np.outer(x,x),atol=1e-10)
  pop.append(read(r,p))
  settings=[np.zeros(64)]
  for delta in range(1,64):
   y=read(apply(r,mixer(delta),p1,p2),p)
   if not (p1 or p2 or p):
    a=z[(z&(delta&-delta))==0]
    assert np.allclose(y[a],(x[a]+x[a^delta])**2/2,atol=1e-10)
    assert np.allclose(y[a|int(delta&-delta)],(x[a]-x[a^delta])**2/2,atol=1e-10)
   settings.append(y)
  mix.append(settings)
 return np.array(pop),np.array(mix),np.array(cost)
if __name__=='__main__':
 name=sys.argv[1]
 params={'ideal':(0,0,0),'read':(0,0,.02),'light':(.0002,.003,.02),'moderate':(.001,.015,.02),'stress':(.005,.04,.04)}
 pop,mix,cost=panel(*params[name])
 print(name,cost.mean(0),cost.min(0),cost.max(0))
 np.savez(name+'.npz',pop=pop,mix=mix,cost=cost)
