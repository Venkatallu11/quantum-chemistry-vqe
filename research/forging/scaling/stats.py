import glob,numpy as np
for path in sorted(glob.glob('h*.npz.csv')):
 x=np.loadtxt(path,delimiter=',',skiprows=1)
 print(path,'HF11/15/49/53',x[0,10:])
 for shots,p in [(0,0),(1100,0),(1100,.02),(4400,.02)]:
  y=x[(x[:,2]==shots)&(x[:,3]==p)]
  if not len(y):continue
  a=y[:,6:10]
  print(shots,p,len(y),round(y[:,5].mean(),3),np.median(a,0).round(6),np.percentile(a,95,axis=0).round(6),(a<.25).sum(0))
