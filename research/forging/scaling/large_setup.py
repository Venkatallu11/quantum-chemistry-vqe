import sys
import numpy as np
import chem
n,d=int(sys.argv[1]),float(sys.argv[2])
S,T,V,G,N=chem.integrals([('H',(i*d,0.,0.)) for i in range(n)])
hf,C,h=chem.rhf(S,T,V,G,N,n)
g=np.einsum('pi,qj,pqrs,rk,sl->ijkl',C,C,G,C,C,optimize=True)
np.savez(f'chain{n}_{d}.npz',g=g,h=C.T@h@C,hf=hf,N=N)
print(n,d,hf)
