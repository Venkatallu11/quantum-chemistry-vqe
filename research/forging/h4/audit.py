import json,numpy as np
from pathlib import Path
rng=np.random.default_rng(74)
h,s=[json.loads(Path(p).read_text())['counts'] for p in ['task73_hw_counts.json','task80_sim_forte-1_counts.json']]
for g in range(4):
 keys=sorted(k for k in h.keys()&s.keys() if k.endswith('g'+str(g)))
 a,b=[np.array([[d[k].get(f'{i:05b}',0) for i in range(32)] for k in keys]) for d in (h,s)]
 assert np.all(a.sum(1)==1100) and np.all(b.sum(1)==1100)
 print(g,len(keys),'rejected',*[x[:,16:].sum() for x in (a,b)])
 for n in (16,32):
  null=np.zeros(3000)
  obs=[]
  for x,y in zip(a[:,:n],b[:,:n]):
   t=x+y
   t=t[t>0]
   p=x.sum()/t.sum()
   def stat(z):return (((z-p*t)**2)/(t*p*(1-p))).sum(-1)
   obs.append(stat(x[(x+y)>0]))
   null+=stat(rng.multivariate_hypergeometric(t,x.sum(),size=len(null)))
  print(n,round(sum(obs),1),round(null.mean(),1),(1+sum(null>=sum(obs)))/3001,keys[np.argmax(obs)],round(max(obs),1))
 if g==0:
  for x in (a,b):print(x[:,:16].sum(0))
 if g==0:
  w=np.array([i.bit_count() for i in range(16)])
  for x in (a,b):print('weight histogram',[x[:,:16][:,w==j].sum().item() for j in range(5)])
  for mask in [w>=0,w%2==0,w==2]:
   x,y=[z[:,:16][:,mask] for z in (a,b)]
   def norm(z):return z/z.sum(1,keepdims=True)
   tv=abs(norm(x)-norm(y)).sum(1)/2
   p=norm(x+y)
   def draw(z):return rng.multinomial(z.sum(1),p,size=(3000,len(z)))/z.sum(1)[:,None]
   sim=abs(draw(x)-draw(y)).sum(2).mean(1)/2
   print('mean TV',tv.mean(),'null',sim.mean(),'p',(1+sum(sim>=tv.mean()))/3001)
ideal=json.loads(Path('task80_sim_ideal_counts.json').read_text())['counts']
keys=sorted(k for k in h if k.endswith('g0'))
for d in (h,s):
 def freq(data,k,mask):
  v=np.array([data[k].get(f'{i:05b}',0) for i in range(16)])*mask
  return v/v.sum()
 for mask in (w>=0,w==2):
  delta=np.array([freq(d,k,mask)-freq(ideal,k,w>=0) for k in keys])
  print('mean TV to sampled ideal', 'hardware' if d is h else 'sim',mask.sum(),abs(delta).sum(1).mean()/2)
  signs=np.array([[(-1)**((i&j).bit_count()) for j in range(1,16)] for i in range(16)])
  err=abs(delta@signs)
  print('Z string MAE all / singles / pairs',err.mean(),*[err[:,w[1:]==j].mean() for j in [1,2]])
