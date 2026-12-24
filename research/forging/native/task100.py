"""Same simulated measurements as Task 99, with a modified classical step."""
import csv
import numpy as np
from response import solve,d,D
from sparse_spin import solve as baseline
from sample_spin import filtered

assert len(D)>=8
assert abs(solve('bounded',10100,0,0)-filtered('bounded',10100,noise=.02))<1e-8
no_filter=lambda C,k: np.zeros_like(C)
with open('response.csv','w') as out:
    writer=csv.writer(out)
    names=['base11','base12','base15','off','full','rank8','rank8full']
    fixed=[baseline(no_filter,0,n) for n in (11,12,15)]
    fixed.extend(solve(method,0,rank,.5) for rank in [0,8] for method in ['none','full'])
    arms=[('previous','bounded',0,.75),('bounded','bounded',.5,.75),
          ('random','bounded_random',.5,.75),('pop075','allpop',.5,.75),('pop1','allpop',.5,1.)]
    writer.writerow(['seed',*names,*[a[0] for a in arms]])
    for seed in range(10100,10200):
        writer.writerow([seed,*fixed,*[solve(mode,seed,0,beta,w) for _,mode,beta,w in arms]])
print(d,fixed)
