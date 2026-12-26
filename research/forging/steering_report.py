"""Paired comparisons within each geometry. Positive gains favor measured signs."""
from pathlib import Path
import numpy as np

for d in ['1.8','1.9','2.0','2.1']:
    data = np.genfromtxt(Path('work')/('steer-'+d)/'steering.csv', delimiter=',', names=True)
    assert np.array_equal(data['rep'],np.arange(2000,2100))
    assert all(np.isfinite(data[k]).all() for k in data.dtype.names)
    for name in ['measured','random']:
        for k in ['fidelity','alignment2']:
            assert np.all((data[name+'_'+k]>=0)&(data[name+'_'+k]<=1+1e-10))
    control = data['control']
    assert np.ptp(control)==0
    print(d,'A control %.8f'%control[0])
    for k in ['fidelity','alignment2']:
        a,b = data['measured_'+k],data['random_'+k]
        print(k,'medians measured/random %.7f %.7f wins %d'%(np.median(a),np.median(b),sum(a>b)))
    idx = np.random.default_rng(93).integers(100,size=(10000,100))
    for k in ['replace','boost','damp']:
        a,b = data['measured_'+k],data['random_'+k]
        assert min(a.min(),b.min()) >= -1e-7
        print(k,'median %.8f passes %d'%(np.median(a),sum(a<.25)))
        for label,other in [('control',control),('random',b)]:
            gain = other-a
            lo,hi = np.quantile(gain[idx].mean(axis=1),[.025,.975])
            print('  vs %s wins %d mean gain %+.8f CI [%+.8f, %+.8f]'%(label,sum(gain>0),gain.mean(),lo,hi))

print('Spin filter, new draws')
for d in ['1.8','1.9','2.0','2.1']:
    data = np.genfromtxt(Path('work')/('steer-'+d)/'spin.csv', delimiter=',', names=True)
    assert np.array_equal(data['rep'],np.arange(3000,3100))
    assert all(np.isfinite(data[k]).all() for k in data.dtype.names)
    idx = np.random.default_rng(94).integers(100,size=(10000,100))
    for k in ['boost','damp']:
        a = data['measured_'+k]
        print(d,k,'median %.8f passes %d'%(np.median(a),sum(a<.25)))
        for label in ['control','random','pop','classical','diag']:
            other = data[label if label=='control' else label+'_'+k]
            gain = other-a
            lo,hi = np.quantile(gain[idx].mean(axis=1),[.025,.975])
            print('  vs %s median %.8f wins %d mean gain %+.8f CI [%+.8f, %+.8f]'%(label,np.median(other),sum(gain>0),gain.mean(),lo,hi))
