"""Paired across methods and across spacings within each seed."""
import csv, sys
import numpy as np
from spin_run import previous, fresh, root

def report(spacings,name):
    writer = csv.writer(sys.stdout,lineterminator='\n')
    if name=='previous': writer.writerow('panel A method mean median passes comparator wins mean_gain lo95 hi95'.split())
    panel = []
    for d in spacings:
        folder = root/'work'/('spin-'+d)
        t = np.genfromtxt(folder/'panel.csv',delimiter=',',names=True)
        assert np.array_equal(t['seed'],np.arange(100)+(5000 if name=='fresh' else 0))
        rows = {k:t[k] for k in t.dtype.names[1:]}
        controls = np.loadtxt(folder/'controls.txt')
        assert controls[0]==float(d)
        for label,col in [('baseline',1),('full05',4),('diag05',5)]:
            rows[label] = np.full(100,controls[col])
        assert all(np.isfinite(a).all() and a.min()>-1e-7 for a in rows.values())
        panel.append(rows)
    panel.append({k:np.mean([p[k] for p in panel],axis=0) for k in panel[0]})
    idx = np.random.default_rng(98).integers(100,size=(10000,100))
    for d,p in zip(spacings+['mean'],panel):
        for method in p:
            controls = ['allpop']
            if method in ['bounded','measured','avg_measured','avg_bounded']:
                controls.extend(['full05',method.replace('measured','random') if 'measured' in method else method+'_random'])
                if method.startswith('avg_'):
                    controls.append('avg_allpop')
            for comp in controls:
                a = p[method]
                gain = p[comp]-a
                lo,hi = np.quantile(gain[idx].mean(axis=1),[.025,.975])
                writer.writerow([name,d,method,round(a.mean(),8),round(np.median(a),8),
                                 sum(a<.25) if d!='mean' else '',comp,sum(gain>0),
                                 *np.round([gain.mean(),lo,hi],8)])

if __name__=='__main__':
    report(previous,'previous')
    report(fresh,'fresh')

def stress():
    writer = csv.writer(sys.stdout,lineterminator='\n')
    stack = []
    for d in fresh:
        t = np.genfromtxt(root/'work'/('spin-'+d)/'stress.csv',delimiter=',',names=True)
        assert np.array_equal(t['seed'],np.arange(9000,9100))
        stack.append({k:t[k] for k in t.dtype.names[1:]})
    stack.append({k:np.mean([p[k] for p in stack],axis=0) for k in stack[0]})
    idx = np.random.default_rng(99).integers(100,size=(10000,100))
    for d,p in zip(fresh+['mean'],stack):
        for key,v in p.items():
            assert np.isfinite(v).all() and np.min(v)>-1e-7
            for comp in (['pop05','pop075','pop1','random','full075'] if key=='bounded' else ['pop075']):
                gain = p[comp]-v
                lo,hi = np.quantile(gain[idx].mean(axis=1),[.025,.975])
                writer.writerow(['stress',d,key,round(v.mean(),8),round(np.median(v),8),
                                 sum(v<.25) if d!='mean' else '',comp,sum(gain>0),
                                 *np.round([gain.mean(),lo,hi],8)])

if __name__=='__main__':
    stress()
