"""Run in the analysis folder. Optional paired files from matched.py."""
import json,numpy as np
from pathlib import Path
def counts(path):return json.loads(Path(path).read_text())['counts']
hw=counts('task73_hw_counts.json')
ideal=counts('task80_sim_ideal_counts.json')
def stats(c):
 assert set(hw)==set(c) and all(sum(v.values())==1100 for v in c.values())
 w=np.array([[v.get(f'{x:05b}',0) for x in range(16)] for k,v in sorted(c.items()) if k.endswith('|g0')])
 return (w/w.sum(1,keepdims=True))@(2-np.array([i.bit_count() for i in range(16)]))
def tv(x,y):
 v=np.array([[x.get(f'{i:05b}',0),y.get(f'{i:05b}',0)] for i in range(16)])
 a,b=(v/v.sum(0)).T
 return abs(a-b).sum()/2
def compare(path):
 c=counts(path)
 print(path,'mean deficit',stats(c).mean(),'mean TV vs HW by group',[np.mean([tv(hw[k],c[k]) for k in hw if k.endswith('g'+str(i))]).item() for i in range(4)])
for p in ['task80_sim_ideal_counts.json','task80_sim_forte-1_counts.json','paired_forte-1.json','paired_forte-enterprise-1.json']:
 if Path(p).exists():compare(p)
