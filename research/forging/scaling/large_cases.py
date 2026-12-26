"""Reproduce factor-count and damping transfers without reading the scoring reference."""
from large import n,run
for name,rank,steps,beta in [('base',-1,16,.5),('off',0,11,.5),('fixed',8,32,.5),
                             ('scaled',n,20,.5),('tuned',n,24,.45)]:
    for k,e,r in run(rank,steps,beta):
        print(name,k,e,r,flush=True)
