"""Validate the off-diagonal algebra and bracket the matrix product budget."""
from response import np, d, m, D, F, off, diag, H, solve
from sparse_spin import solve as baseline

assert len(D)>=8
r=np.random.default_rng(100).normal(size=(m,m))
v=D.diagonal(axis1=1,axis2=2)
all_off=off@r+r@off.T+(D@r@D.transpose(0,2,1)).sum(0)-(v.T@v)*r
np.testing.assert_allclose(all_off.ravel(),H(r.ravel())-diag*r.ravel(),atol=1e-12)
z=np.genfromtxt('response.csv',delimiter=',',names=True)
a=solve('none',0,8,.5)
assert abs(a-z['rank8'][0])<1e-8
longer=baseline(lambda C,k:np.zeros_like(C),0,16)
assert longer<=z['base15'][0]+1e-8
print(float(d),len(D),a,longer)
