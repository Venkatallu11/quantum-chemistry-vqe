"""Task 95. Classical reduced-density preconditioning, 11 applications."""
import numpy as np
from core import H, hf, ref, m, F, N, D, d

diag = (F.diagonal()[:,None]+F.diagonal()+N+np.einsum('iaa,ibb->ab',D,D)).ravel()

def run(alpha, diagonal=False):
    B = hf.copy()
    A = H(B[0])[None]
    for k in range(11):
        e, u = np.linalg.eigh(B @ A.T)
        if k == 10:
            return (e[0]-ref)*627.509
        psi = (u[:,0] @ B).reshape(m,m)
        p = psi @ psi.T
        if diagonal:
            p = np.diag(p.diagonal())
        r = (u[:,0] @ (A - e[0]*B)) / np.maximum(diag-e[0],.2)
        R = r.reshape(m,m)
        r = r + alpha*(p@R + R@p).ravel()
        for _ in range(2):
            r -= (B @ r) @ B
        r /= np.linalg.norm(r)
        B = np.vstack([B,r])
        A = np.vstack([A,H(r)])

if __name__ == '__main__':
    print(float(d),run(0),*[run(a,flag) for a in [.25,.5,1,2] for flag in [False,True]])
