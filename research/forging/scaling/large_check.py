"""Check selected output entries using unfactored integrals and explicit excitations."""
from large import np,n,d,m,b,index,g,h,N,H
from functools import lru_cache

@lru_cache(None)
def entries(t):
    # Row of the excitation operator, derived by applying its adjoint to the bra.
    x=b[t]
    rows=[]
    for i in range(n):
        if not x>>i&1:continue
        for j in range(n):
            if i!=j and x>>j&1:continue
            lo,hi=sorted((i,j))
            changes=sum((x>>k)&1 for k in range(lo+1,hi))
            rows.append((i,j,index[x^(1<<i)^(1<<j)],(-1)**changes))
    return rows

def side(t,u,C):
    val=0.
    for i,j,a,s in entries(t):
        val+=s*h[i,j]*C[a,u]
        for k,l,c,v in entries(a):
            val+=.5*s*v*g[i,j,k,l]*C[c,u]
        val-=.5*s*sum(g[i,k,k,j] for k in range(n))*C[a,u]
    return val

def element(t,u,C):
    val=side(t,u,C)+side(u,t,C.T)+N*C[t,u]
    for i,j,a,s in entries(t):
        for k,l,c,v in entries(u):
            val+=s*v*g[i,j,k,l]*C[a,c]
    return val

rng=np.random.default_rng(101)
C=rng.normal(size=(m,m))
output=H(C).reshape(m,m)
pairs=[(0,0),(0,m-1),(m-1,m-1),*rng.integers(m,size=(29,2))]
err=max(abs(output[t,u]-element(t,u,C)) for t,u in pairs)
assert err<1e-8
print(n,len(pairs),err)
