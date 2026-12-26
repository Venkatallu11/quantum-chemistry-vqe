import numpy as np
for name in ['moderate','stress']:
 a,b=[np.loadtxt('hold_'+name+x+'.csv',delimiter=',',skiprows=1) for x in ['','_adaptive']]
 assert a.shape==b.shape==(200,10) and np.all(a[:,2]==b[:,2])
 for z in [a,b]:
  print(name,z[:,2].mean(),np.median(z[:,9]),np.percentile(z[:,9],95),sum(z[:,9]<.25),sum(z[:,8]<.25))
 print('wins',sum(a[:,9]>b[:,9]))
