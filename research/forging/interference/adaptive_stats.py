import numpy as np
for name in ['read','gate','moderate','stress']:
 z=np.loadtxt(name+'_adaptive.csv',delimiter=',',skiprows=1)
 assert z.shape==(300,10)
 for budget in [16,64,256]:
  a=z[z[:,1]==budget]
  print(name,budget,*a[:,2:7].mean(0).round(4),np.median(a[:,7:10],0).round(5),np.percentile(a[:,9],95).round(5),sum(a[:,9]<.25))
