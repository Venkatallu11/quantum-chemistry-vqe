"""Task 94. Apply a spin density filter to the residual on each side."""
import csv
import numpy as np
from steer import step, finish, control
from trials import Q, lam, trial, d

def density(y):
    u = y / np.maximum(np.linalg.norm(y, axis=1, keepdims=True),1e-12)
    return (u.T * (lam**2)) @ u

def score(p):
    r = step.reshape(p.shape)
    update = (p @ r + r @ p).ravel()
    return finish(step + update), finish(step - .5*update)

with open('spin.csv','w',newline='') as out:
    writer = csv.writer(out)
    writer.writerow(['rep','control']+[s+'_'+k for s in ('measured','random','pop','classical','diag') for k in ['boost','damp']])
    exact = density(Q)
    classical = [*score(exact),*score(np.diag(exact.diagonal()))]
    for rep in range(3000,3100):
        y, rng = trial(rep)
        p = density(y)
        random = density(y*rng.choice([-1,1],y.shape))
        assert np.allclose(p.diagonal(),random.diagonal())
        writer.writerow([rep,control,*score(p),*score(random),*score(np.diag(p.diagonal())),*classical])
