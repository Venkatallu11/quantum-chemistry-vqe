"""Verify measurement normalization, signs and a seeded solver replay."""
import numpy as np
from sample_spin import i,j,keep,m,exact,sample,solve,filtered

rng = np.random.default_rng(154)
C = rng.normal(size=(m,m))
C /= np.linalg.norm(C)
p = C@C.T
np.testing.assert_allclose(exact(C,1),p*(keep|np.eye(m,dtype=bool)),atol=1e-14)
for x,y in zip(i,j):
    # Explicit real two-level basis rotations, independently of the sampler.
    U = np.eye(m)
    U[x,x] = U[x,y] = U[y,x] = 1/np.sqrt(2)
    U[y,y] = -1/np.sqrt(2)
    np.testing.assert_allclose(U@U.T,np.eye(m),atol=1e-14)
    prob = np.diag(U@p@U.T)
    np.testing.assert_allclose((prob[x]-prob[y])/2,p[x,y],atol=1e-14)

for noise in [0,.02]:
    measured = sample(C,1,'bounded',0,noise=noise)
    bound = np.sqrt(np.outer(measured.diagonal(),measured.diagonal()))
    assert np.all(abs(measured)<=bound+1e-14)
    assert abs(measured.trace()-1)<1e-14
    assert np.allclose(measured,measured.T)

fresh = np.genfromtxt('panel.csv',names=True,delimiter=',')
stress = np.genfromtxt('stress.csv',names=True,delimiter=',')
for seed in [5000,5099]:
    row = fresh[seed-5000]
    for mode in ['measured','random','pop','allpop','bounded','bounded_random']:
        value = solve(lambda C,k:sample(C,k,mode,seed),.75)
        assert abs(row[mode]-value)<1e-8
    assert abs(row['avg_bounded']-filtered('bounded',seed))<1e-8
for seed in [9000,9099]:
    assert abs(stress[seed-9000]['bounded']-filtered('bounded',seed,noise=.02))<1e-8
print('Rotation identities, bounds and replay passed')
