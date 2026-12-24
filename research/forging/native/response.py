"""Task 100. Approximate the off-diagonal action in the Davidson step."""
import numpy as np
from core import F,D,m,H,hf,ref,d
from density import diag
from sample_spin import sample
off = F - np.diag(F.diagonal())

def solve(mode,seed,rank,beta,weight=.75):
    B=hf.copy()
    A=H(B[0])[None]
    V=D[-rank:] if rank else D[:0]
    v=V.diagonal(axis1=1,axis2=2)
    subdiag=v.T@v
    history=[]
    for k in range(11):
        e,u=np.linalg.eigh(B@A.T)
        if k==10:
            return (e[0]-ref)*627.509
        C=(u[:,0]@B).reshape(m,m)
        if mode=='full':
            p=C@C.T
        elif mode=='none':
            p=np.zeros_like(C)
        else:
            p=sample(C,k,mode,seed,noise=.02)
            if k>=3:
                history.append(p)
                p=np.mean(history,axis=0)
        den=np.maximum(diag-e[0],.2).reshape(m,m)
        R=(u[:,0]@(A-e[0]*B)).reshape(m,m)/den
        if beta:
            correction=off@R+R@off.T
            if rank:
                correction+=(V@R@V.transpose(0,2,1)).sum(0)-subdiag*R
            R-=beta*correction/den
        r=(R+weight*(p@R+R@p)).ravel()
        for _ in range(2):
            r-=(B@r)@B
        r/=np.linalg.norm(r)
        B=np.vstack([B,r])
        A=np.vstack([A,H(r)])

if __name__=='__main__':
    print(d,len(D))
    for rank in [0,1,2,4,6,8,12]:
        print(rank,*[round(solve('none',0,rank,b),6) for b in [-.5,.25,.5,.75,1.]])
