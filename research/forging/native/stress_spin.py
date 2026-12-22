"""Task 99. Independent seeds and uniform mixing on the 70-dimensional spin state."""
from sample_spin import filtered, solve, np, csv, d
from sparse_spin import approx

if __name__=='__main__':
    full = solve(lambda C,k:approx(C,'full'),.75)
    with open('stress.csv','w') as f:
        w=csv.writer(f)
        w.writerow(['seed','full075','bounded','random','pop05','pop075','pop1'])
        for seed in range(9000,9100):
            w.writerow([seed,full,filtered('bounded',seed,noise=.02),
                        filtered('bounded_random',seed,noise=.02),
                        *[filtered('allpop',seed,weight=a,noise=.02) for a in [.5,.75,1.]]])
