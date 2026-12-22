# Simulate ideal two-level Hadamard mixing of the largest observed basis
# component with each other allowed component. Include readout flips.
import numpy as np,sys
from pathlib import Path
from test89 import *
p=.02
bins=np.arange(2**int(n))
dist=np.array([int(i).bit_count() for i in bins])[b[:,None]^b]
T=p**dist*(1-p)**(int(n)-dist)
out=[]
for rep in range(50):
 rng=np.random.default_rng([89,int(n),int(10*d),1100,2,rep])
 X=measure(rng,1100,p,True)
 i,j=np.where((X>0)&(np.arange(m)!=X.argmax(1)[:,None]))
 k=X.argmax(1)[i]
 mix=Q[i].copy()
 mix[np.arange(len(i)),k]=(Q[i,k]+Q[i,j])/np.sqrt(2)
 mix[np.arange(len(i)),j]=(Q[i,k]-Q[i,j])/np.sqrt(2)
 pk=np.sum(mix**2*T[:,k].T,1)
 pj=np.sum(mix**2*T[:,j].T,1)
 for budget in [16,64,256]:
  z=rng.multinomial(budget,np.stack([pk,pj,1-pk-pj],1))
  Y=X.copy()
  Y[i,j]*=np.where(z[:,0]>=z[:,1],1,-1)
  u,s,v=np.linalg.svd(Y,full_matrices=False)
  frame=u@v
  start=((frame.T*lam)@frame).reshape(1,-1)
  _,a=ritz(start/np.linalg.norm(start),10)
  out.append([rep,budget,len(i),22000+budget*len(i),a[10]])
np.savetxt('interference.csv',out,delimiter=',',header='rep,pair_shots,extra_settings,total_shots,error')
for a in range(3):
 z=np.array(out)[a::3]
 print(z[0,1],z[:,3].mean(),np.median(z[:,4]),np.percentile(z[:,4],95),sum(z[:,4]<.25))
