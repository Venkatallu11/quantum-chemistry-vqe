"""Generate convergence results only after all trial energies have been computed."""
from large_run import w
import numpy as np
import csv,sys
out=csv.writer(sys.stdout,lineterminator='\n')
out.writerow('atoms,method,applications,energy_Ha,residual_Ha,reference_Ha,reference_residual_Ha,error_kcal_mol'.split(','))
for n in [8,10,12]:
    reference,check=np.loadtxt(w/f'ref{n}_2.08.txt')
    assert 0<=check<1e-8
    prev={}
    for row in (w/f'{n}.cases').read_text().splitlines():
        label,k,e,r=row.split()
        k,e,r=int(k),float(e),float(r)
        assert np.isfinite(r) and reference-1e-8<=e<=prev.get(label,np.inf)+1e-10
        prev[label]=e
        error=(e-reference)*627.509
        if n==8 and k==11 and label=='fixed':
            assert abs(error-.015638123)<1e-6
        out.writerow([n,label,k,e,r,reference,check,error])
    assert set(prev)=={'base','off','fixed','scaled','tuned'}
x=np.vstack([np.loadtxt(w/f'trial{k}') for k in range(3)])
x=x[np.argsort(x[:,0])]
assert np.array_equal(x[:,0],np.arange(24)) and np.min(x[:,1:])>=0
np.savetxt(w/'measure.csv',x,header='seed,bounded,population,random',comments='',delimiter=',',fmt=['%i']+['%.10f']*3)
print('H10 mean errors',x[:,1:].mean(0),'bounded wins vs population and random',np.sum(x[:,1,None]<x[:,2:],axis=0),file=sys.stderr)
with (w/'transfer.csv').open('w') as f:
    table=csv.writer(f)
    table.writerow('spacing rank beta steps energy_Ha reference_Ha residual_ref_Ha error_kcal_mol'.split())
    for d in ('1.98','2.18'):
        rows=np.loadtxt(w/f'transfer{d}')
        assert rows.shape==(6,8) and np.max(rows[:,6])<1e-8
        np.testing.assert_allclose(rows[:,7],627.509*(rows[:,4]-rows[:,5]))
        table.writerows(rows)
