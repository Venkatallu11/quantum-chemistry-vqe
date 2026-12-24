"""H10 exploratory screen. The chosen coefficient 0.45 is fixed for transfer."""
from large import n,d,run,np
import csv
assert (n,d)==(10,2.08)
ref=np.loadtxt('ref10_2.08.txt')[0]
with open('damping.csv','w') as f:
    out=csv.writer(f)
    out.writerow(['beta','step10','step11','step12','step13'])
    for beta in [.2,.3,.4,.45,.5,.55,.6,.65]:
        out.writerow([beta,*[(e-ref)*627.509 for k,e,r in run(n,13,beta) if k>=10]])
