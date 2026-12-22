import numpy as np
for n in ['ideal','read','light','moderate','stress']:
 z=np.loadtxt(n+'.csv',delimiter=',',skiprows=1)[:,2:]
 print(n,np.median(z,0).round(4),np.percentile(z,95,axis=0).round(4),(z<.25).sum(0))
