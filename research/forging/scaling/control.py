# Use the same preparation and random draws with seed signs removed
import numpy as np
import sys
from pathlib import Path
from test89 import *
errors=[]
for rep in range(50):
 rng=np.random.default_rng([89,int(n),int(10*d),1100,2,rep])
 X=measure(rng,1100,.02,True)
 for case,frame in enumerate([X*np.where(Q<0,-1,1),X,X*rng.choice([-1,1],X.shape)]):
  u,s,v=np.linalg.svd(frame,full_matrices=False)
  frame=u@v
  start=((frame.T*lam)@frame).reshape(1,-1)
  _,a=ritz(start/np.linalg.norm(start),10)
  errors.append([case,rep,a[10]])
np.savetxt('signs.csv',errors,delimiter=',',header='case,rep,error')
for case in range(3):
 z=np.array(errors)[case::3,2]
 print(case,np.median(z),np.percentile(z,95),sum(z<.25))
