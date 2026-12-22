"""Task 93. Compare steering a residual to replacing it, with paired draws."""
import csv
import numpy as np
from trials import A, B, H, Q, build, diag, extend, seed, trial, early, d

if not early:
    raise ValueError("Use EARLY=1 for the Task 92 seed")

def project(x):
    for _ in range(2):
        x = x - (B @ x) @ B
    norm = np.linalg.norm(x)
    if norm < 1e-12:
        raise ValueError("No independent direction")
    return x / norm

e, u = np.linalg.eigh(B @ A.T)
residual = u[:, 0] @ (A - e[0] * B)
step = project(residual / np.maximum(diag - e[0], .2))

def finish(direction):
    x = project(direction)
    return extend(np.vstack([B, x]), np.vstack([A, H(x)]), 6, True)[0]

control = extend(B, A, 7, True)[0]
assert abs(finish(step) - control) < 1e-8

def score(y):
    x = build(y)
    fidelity = (x @ seed)**2 / (x @ x)
    z = project(x)
    alignment = z @ step
    # Sign invariant rank-one reweighting. No extra H application.
    return fidelity, alignment**2, finish(z), finish(step + alignment*z), finish(step - .5*alignment*z)

labels = ['fidelity','alignment2','replace','boost','damp']
if __name__ == '__main__':
    print('spacing',float(d),'control',control,'noiseless rank-20',score(Q))
    with open('steering.csv','w',newline='') as out:
        writer = csv.writer(out)
        writer.writerow(['rep','control']+[s+'_'+k for s in ('measured','random') for k in labels])
        for rep in range(2000,2100):
            y, rng = trial(rep)
            writer.writerow([rep,control,*score(y),*score(y*rng.choice([-1,1],y.shape))])
