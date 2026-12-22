"""Compressed density updates, with a fixed Hartree-Fock anchor."""
import numpy as np
from density import H, hf, ref, m, diag, d

def solve(filt, weight=.5, count=11):
    B = hf.copy()
    A = H(B[0])[None]
    for k in range(count):
        e, u = np.linalg.eigh(B @ A.T)
        if k == count-1:
            return (e[0]-ref)*627.509
        C = (u[:,0] @ B).reshape(m,m)
        p = filt(C,k)
        r = (u[:,0] @ (A-e[0]*B))/np.maximum(diag-e[0],.2)
        R = r.reshape(m,m)
        r += weight*(p@R + R@p).ravel()
        for _ in range(2):
            r -= (B @ r) @ B
        r /= np.linalg.norm(r)
        B = np.vstack([B,r])
        A = np.vstack([A,H(r)])

def approx(C,method):
    if method=='column':
        return np.outer(C[:,0],C[:,0])
    if method=='full':
        return C@C.T
    if method=='hf':
        return np.outer(hf[0,:m],hf[0,:m])
    v = C@C[0]
    if method=='rank':
        return np.outer(v,v)/v[0]
    if method=='star':
        p = np.diag(np.sum(C*C,axis=1))
        p[0] = p[:,0] = v
        return p
    if method=='coherence':
        v[0]=0
        p = np.zeros((m,m))
        p[0] = p[:,0] = v
        return p
    raise ValueError(method)

if __name__=='__main__':
    for method in ['hf','column','rank','star','coherence','full']:
        print(d,method,*[round(solve(lambda C,k:approx(C,method),w),6) for w in [.25,.5,1,1.5,2]])
