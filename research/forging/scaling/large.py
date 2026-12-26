"""Sparse lifted operators for Tasks 101–102. Run after large_setup.py."""
import sys,time
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator,eigsh

n,d=int(sys.argv[1]),float(sys.argv[2])
z=np.load(f'chain{n}_{d}.npz')
g,h,N,hf=(z[k] for k in ['g','h','N','hf'])
b=[x for x in range(1<<n) if x.bit_count()==n//2]
m=len(b)
index={x:i for i,x in enumerate(b)}
row,col,oi,oj,sign=[],[],[],[],[]
for t,x in enumerate(b):
    for j in range(n):
        if not x>>j&1: continue
        a=x^(1<<j)
        for i in range(n):
            if a>>i&1: continue
            row.append(index[a|(1<<i)])
            col.append(t)
            oi.append(i)
            oj.append(j)
            sign.append((-1)**((x%(1<<j)).bit_count()+(a%(1<<i)).bit_count()))
def lift(mat):
    A=csr_matrix((mat[oi,oj]*sign,(row,col)),shape=(m,m))
    A.eliminate_zeros()
    return A
w,Y=np.linalg.eigh(g.reshape(n*n,-1))
modes=(Y[:,w>1e-13]*np.sqrt(w[w>1e-13])).T.reshape(-1,n,n)
D=[lift(mat) for mat in modes]
F=lift(h-.5*np.einsum('ijjl->il',g))
for V in D:
    F=F+.5*(V@V)
F=F.tocsr()
fd=F.diagonal()
v=np.array([V.diagonal() for V in D])
diag=fd[:,None]+fd+N+v.T@v
assert abs(diag[0,0]-hf)<1e-7
def action(X,factors):
    out=F@X+(F@X.T).T
    for V in factors:
        out+=V@(V@X.T).T
    return out
def H(x):
    X=x.reshape(m,m)
    return (action(X,D)+N*X).ravel()
def run(rank,steps,beta=.5,filter_fn=None):
    B=np.zeros((steps,m*m))
    A=np.empty_like(B)
    B[0,0]=1
    factors=D[-rank:] if rank else []
    subdiag=fd[:,None]+fd+(v[-rank:].T@v[-rank:] if rank else 0.)
    for k in range(steps):
        A[k]=H(B[k])
        a=A[:k+1]
        q=B[:k+1]
        e,u=np.linalg.eigh(q@a.T)
        psi=u[:,0]@q
        r=u[:,0]@a-e[0]*psi
        norm=np.linalg.norm(r)
        yield k+1,e[0],norm
        if norm<1e-10 or k+1==steps:break
        den=np.maximum(diag-e[0],.2)
        R=r.reshape(m,m)/den
        if rank>=0:
            R-=beta*(action(R,factors)-subdiag*R)/den
        if filter_fn is not None:
            p=filter_fn(psi.reshape(m,m),k)
            R+=.75*(p@R+R@p)
        r=R.ravel()
        for _ in range(2):r-=(q@r)@q
        B[k+1]=r/np.linalg.norm(r)

if __name__=='__main__':
    start=time.perf_counter()
    x=np.random.default_rng(101).normal(size=m*m)
    y=H(x)
    print('n,dim,modes,time',n,m*m,len(D),time.perf_counter()-start,flush=True)
    if sys.argv[3]=='ref':
        E,Q=eigsh(LinearOperator((m*m,m*m),matvec=H,dtype=float),k=1,which='SA',tol=1e-10,v0=x,ncv=40)
        residual=np.linalg.norm(H(Q[:,0])-E[0]*Q[:,0])
        print('ref',E[0],residual,flush=True)
        assert residual<1e-8
        np.savetxt(f'ref{n}_{d}.txt',[E[0],residual])
    else:
        for rank,steps in [(8,32),(-1,16),(0,11)]:
            for k,e,r in run(rank,steps):
                print(rank,k,e,r,round(time.perf_counter()-start,3),flush=True)
