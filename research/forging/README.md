# Entanglement forging follow-up, Tasks 85–92

**Decision.** Keep the H4 hardware benchmark as the historical reference. Treat the H8 sign measurements as a diagnostic of state reconstruction. At equal numbers of Hamiltonian applications the classical control reached lower energy errors in every geometry trial. These studies do not establish a quantum advantage.

## Reproduce locally

Use Linux, Bash, Python 3.12, NumPy 2.x and SciPy 1.17. The analysis uses the existing files in [vqe](../../vqe). No credentials, provider SDK or network connection are needed. From the repository root run

```bash
cd research/forging
python run.py check
python verify_results.py
```

Run each longer experiment independently. The geometry verification expects the short check above to have run first.

```bash
python run.py h4
python run.py scaling
python run.py interference
python run.py native
python run.py geometry
python verify_results.py --geometry
```

The runner stages files in ignored work directories, regenerates Hamiltonian inputs locally and writes an output.txt log and per-trial CSVs there. Each rerun replaces its own outputs. Use the default Python assertion settings. Floating point libraries and eigenvector choices can affect samples, particularly near degeneracies. The geometry check tests exact historical counts and will flag any differences.

## H4 hardware reanalysis

The [archived hardware counts](../../vqe/task73_hw_counts.json) contain 81 fresh circuits. Three earlier hardware circuits complete the 84-circuit panel. The group-0 analysis uses only the 21 fresh group-0 circuits. The original frame-free error was **3.46 kcal/mol**. Estimates using exact-state information are a separate research track.

* **Task 85.** With a shared frame, the locked estimate gave 0.864 kcal/mol error. Restricting orbital rotations by inversion symmetry, accepting only two occupied bits in group 0 and removing the ratio correction gave 0.553. This is an exploratory comparison of several changes on one dataset. The exact Schmidt weights and signs remain inputs. The Task 80 simulator panels include three hardware circuits. Task 59 panels are simulator-only.
* **Task 86.** A six-dimensional projected eigensolve estimated signed weights from the reconstructed frame. Adding three symmetric cross terms brought the observed error to 0.02665. One classical residual update brought it to 0.00245. The final space covers ten of thirteen symmetry-allowed directions. A ten-vector classical Krylov control starting from Hartree–Fock was more accurate. The original preparation used exact classical information.
* **Task 87.** The [transfer study](results/h4-transfer.txt) uses a geometry-specific four-vector seed and ideal or synthetic uniform-noise samples. No fresh hardware measurements enter the adaptive rows. The fixed-frame comparison reuses the 1 Å fit.
* **Task 92.** The [training-only reanalysis](h4/validate.py) reproduces the locked statistic of 5.9286. The earlier split fitted its shared frame on all slots. After restricting the fit to training slots, selected scales of 1.9 and 1.6 reduced mean squared standardized test residuals from 5.50 to 4.07 and from 7.40 to 4.93. This is within-batch evidence. The predictive score has no degrees-of-freedom subtraction. The optimizer still has an exact-frame prior. Five saturated ratios use archived effective values and 24 excluded ratios are approximated as zero during fitting. See the [sensitivity checks](results/h4-validation.txt).

The accepted mean occupation deficit, averaged equally over slots, was 0.07037 on hardware and 0.00275 in the archived Forte-1 simulator. All 21 hardware slots showed a positive deficit. At scale 1.8 the aggregate score decreased while the single-Z score **increased** from 301.3 to 369.5. A fixed-number constraint bounds the latter score from below by the squared sum of the four Z means divided by their summed marginal variances, summed across slots. The bound was 147.2 at scale 1 and 151.3 at 1.8. This diagonal weighting ignores covariance. These observations cannot identify a device mechanism.

The original paper and Task 83 are preserved. [Proposed manuscript edits](manuscript.patch) and a [training-only Task 83 patch](task83.patch) are review artifacts. The patches were checked for applicability. The REVTeX paper and original SDK pipeline have not been rebuilt here. The standalone reanalysis is the tested implementation. Circuit-level execution timing and the matching Enterprise noise-model comparison remain unresolved.

## Simulations and controls

| Task | Experiment | Evidence |
|---|---|---|
| 88 | Matrix-free sector Hamiltonian, restricted Hartree–Fock with damping, seed-rank and residual sweep | [Scaling](results/scaling.txt) |
| 89 | Computational readout and ideal two-level interference, with independent bit flips | [Readout](results/readout.txt) |
| 90 | Fanout and Hadamard interference, uniform vs adaptive shot allocation, held-out draws | [Interference](results/interference.txt) |
| 91 | Six-qubit parity encoding with explicit state preparation and GPi2 / ZZ decomposition | [Energy](results/native.txt), [overlap](results/signs.txt) |
| 92 | Geometry sweep before and after preconditioning from the first expansion | [Original](results/geometry.txt), [early](results/geometry-early.txt) |

Task 90 uses 1,100 population shots per vector. At an average of 29,901 shots total, adaptive allocation passed 200/200 moderate-noise validation draws compared with 187/200 for uniform allocation. Both had zero passes after six ordinary updates. The reported passes required ten classical updates. This test assumes ideal preparation apart from synthetic input channels.

Tasks 91–92 use 20 preparations of 700 shots and 15,999 interference shots split across 120 pairs. Each preparation uses 250 GPi2 and 62 ZZ gates before measurement rotations. The moderate model uses 0.001 single-qubit and 0.015 two-qubit local depolarization probabilities and 0.02 independent readout flips. Pulse conventions follow [IonQ's gate definitions](https://docs.ionq.com/features/getting-started-with-native-gates). Noise levels are synthetic. The classical seed supplies weights and symmetry labels. State overlap uses the approximate seed as reference.

| Spacing (Å) | Early hybrid median error | Equal-application classical error | Hybrid below 0.25 kcal/mol |
|---|---:|---:|---:|
| 1.2 | 0.00052 | 0.00013 | 100/100 |
| 1.4 | 0.00756 | 0.00373 | 100/100 |
| 1.7 | 0.09996 | 0.05793 | 100/100 |
| 1.8 | 0.18446 | 0.09635 | 100/100 |
| 1.9 | 0.28227 | 0.14419 | 4/100 |

Errors are kcal/mol. Both methods use 11 full-sector Hamiltonian applications. Sampling and circuit costs are additional for the hybrid method. Across 500 trials measured signs beat randomized signs on overlap in 444 and on energy in 251. The hybrid method beat the classical control in **0/500**. Initial tests used 1.2, 1.4 and 1.8 Å. After changing preconditioning we added 1.7 and 1.9 Å. Seeds are shared across geometries. The runs measure synthetic sampling variability only.

## Tasks 93–95. Can entanglement information lower energy error?

**Yes for a classical reduced-density update on this H8 panel. The simulated interference measurements have no demonstrated advantage.** The 0.25 kcal/mol target was met at 5 of 8 additional spacings, compared with 3 for the unchanged solver and 4 for the diagonal filter. The full filter lowered error at all eight relative to both controls. Mean error fell from 0.26086 to 0.23815 kcal/mol. Mean percentage reduction across spacings was 8.55%.

Run from this directory after installing the dependencies above.

```bash
python run.py steer
python run.py density
python verify_density.py
```

### Tasks 93 and 94. Noisy signs

[Paired results](results/steering.txt) compare 100 draws per spacing per experiment at 1.8, 1.9, 2.0 and 2.1 Å under the Task 92 moderate model and shot allocation. Each candidate gets 11 Hamiltonian applications, starting with the same four-vector basis. The energy reference is used for scoring. All intervals are descriptive paired percentile bootstraps of mean gains, with 10,000 resamples within each spacing. Seeds are shared across spacings. There is no adjustment for multiple comparisons.

* Task 93 uses draws 2000–2099. Remove the existing basis from the reconstructed vector and normalize to get z. Instead of replacing the normalized preconditioned residual r, try r + c z(zᵀr) with c = 1 or −0.5 before normalization. At 1.9 Å the measured signs improved squared overlap with the existing seed over randomized signs in 93/100 draws. Yet median squared alignment with r was only 0.00053. The solver already contains the seed. Replacing r cost an expansion, whereas both steering variants passed 100/100 compared with 4/100 for replacement. The unmodified solver already passed here.
* Task 94 uses draws 3000–3099. Form P from normalized measured rows weighted by squared Schmidt coefficients. Apply the two-sided filter below once to the projected step. Compare with random signs on the same amplitudes, the diagonal of P (pop), the known rank-20 seed density (classical) and its diagonal (diag). Neither measured setting improved mean error over the unchanged solver at any of the four spacings. There is no reason in these results to pay for interference shots.

### Task 95. Recompute the spin reduced density throughout the solve

For each normalized Ritz vector reshaped as the real symmetric spin coefficient matrix C, compute P = CCᵀ. Given the diagonally preconditioned residual matrix R, use

```text
R_new = R + α (P R + R P)
```

Project against the existing basis twice, normalize and expand. In the eigenbasis of P this multiplies entry ij by 1 + α(p_i + p_j), emphasizing occupied Schmidt directions. The full density retains off-diagonal coherences in the determinant basis. The diagonal control drops those entries. This comparison does not isolate entanglement as the sole cause of improvement.

[All settings and errors in kcal/mol](results/density.csv) include the four development spacings and eight further test spacings. The suffixes 025, 05, 1 and 2 mean α = 0.25, 0.5, 1 and 2. We fixed α = 0.5 from the development sweep before evaluating the test panel. Other settings are exploratory. At 2.03 Å errors were 0.27106 (baseline), 0.25984 (diagonal) and 0.24427 (full). The full method still missed at 2.05, 2.15 and 2.20 Å.

These are deterministic H8 chain calculations with 11 solver Hamiltonian applications per method, excluding reference and setup work. The density products add classical cost and require the full 70 × 70 coefficient matrix. Equal application counts do not imply equal runtime. The eight spacings are correlated cases on one molecule. This study demonstrates neither a scaling advantage nor a hardware benefit.

## Tasks 96–99. Can partial spin measurements help?

The strongest result is a small average energy gain over equal-shot populations in a simulated measurement model. Full classical density updates still have lower average error. The solver still constructs the full state. These experiments test which entries the filter needs, without demonstrating efficient state preparation, hardware performance or quantum advantage.

Run `python spin_run.py` here to regenerate the panels and check selected seeds. Run `python spin_report.py` to regenerate [the comparison CSV](results/spin.csv) from the work directories. The runner uses the same H8 Hamiltonian, reference and 11 solver applications as Task 95. The preparation and diagnostic calculations outside the solver are excluded from this count. No provider calls are made.

### Compression and measurement

* Task 96 screened fixed anchors, leading population blocks and orbital bit masks on 1.8, 1.9, 2.0 and 2.1 Å. We chose the diagonal and same-parity determinant pairs differing in four bits with weight 0.75. These 684 real off-diagonals are a subset of 2,415 possible pairs (1,199 same-parity pairs). The filter matrix need not be positive semidefinite.
* Task 97 groups these pairs into 38 XOR masks of 18 disjoint pairs. Each pair uses the sum and difference basis. Half the measured probability difference estimates the real coherence. Each update uses 944 population shots and 64 per mask. The initial Hartree–Fock state is known. Nine subsequent updates cost 30,384 shots per solve. The equal-shot control uses 3,376 population shots per update. The smaller pop control uses only 944. Probabilities are computed directly from the simulated state, with no gate compilation.
* Task 98 shrinks a raw estimate by b/(b+v), where b is the product of the two measured populations and v is their sum divided by four times the shots per mask. Zero b gives zero. Clip the result to ±√b. This is a biased heuristic based on the pairwise positivity bound. The avg variants average matrices from update index 3 through the current update, using zero-based indices. Random controls independently flip estimated signs. Different methods evolve their own states.
* Task 99 tests a separate seed range with 2% uniform mixing of the spin density with I/70 at each sampled update. This is a synthetic sensitivity check, with no device calibration. All sampled stress arms use averaging. Population weights are 0.5, 0.75 and 1. The measured weight stays 0.75.

### What held up

The previous panel used seeds 0–99 at eight already studied spacings and informed the shrinkage choice. The fresh panel used 5000–5099 at 1.92, 1.98, 2.01, 2.025, 2.04 and 2.08 Å. Stress repeats those six geometries with seeds 9000–9099. The mean rows average spacings within each seed before resampling 100 seeds 10,000 times. Positive gains favor the named method over its comparator. Intervals describe sampling variability conditional on these geometries, without multiple-comparison adjustments. Deterministic controls are repeated for paired comparisons only.

| Mean error in kcal/mol | Fresh | Stress |
|---|---:|---:|
| Averaged populations, weight 0.75 | 0.232759 | 0.232790 |
| Averaged bounded coherences, weight 0.75 | 0.228090 | 0.228129 |
| Same with randomized signs | 0.238091 | 0.237990 |
| Full classical density, weight 0.5 | 0.221974 | 0.221974 |

In the stress panel the best average population setting (weight 1) gave 0.232542. The paired mean gain was 0.004413 kcal/mol (95% bootstrap interval 0.003554 to 0.005283). The filtered method won on mean error at four of six spacings. It lost by 0.01881 at 1.98 Å and 0.00139 at 2.01 Å. Even the exact selected entries underperformed populations at 1.98 Å in the fresh panel. More shots alone may not resolve this.

At 2.025 Å, 86/100 fresh bounded averages passed versus 26/100 averaged populations at the same weight. Under stress, 77/100 passed versus 67/100 at population weight 1. There were 24 paired gains and 14 losses in pass status. The paired 95% bootstrap interval for the pass-rate difference spans −2 to +22 percentage points. Mean error is the more convincing endpoint here. At 2.08 Å no filtered stress draw passed.

## Task 100. Correct the direction before adding measurements

At 2.08 Å the previous sampled update missed the 0.25 kcal/mol target in all 100 new draws. Including off-diagonal terms from the same-spin matrix F in the classical update brought all 100 sampled draws below target (mean 0.20276). The same change alone reached 0.19081 with zero measurements. A stronger classical variant reached **0.01564 kcal/mol**.

Run `python response_run.py` to regenerate all nine cases. For existing Task 99 inputs the same calculations can reuse the corresponding h8 files. The [results table](results/response.csv) comes from `python response_report.py`. [Additional checks](results/response_check.txt) list spacing, number of retained interaction factors, eight-factor error and 16-application baseline error. The check script verifies the full off-diagonal action against direct subtraction of the diagonal, repeats the eight-factor solve and runs the longer baseline.

For the current energy E, let M be the inverse diagonal of H−E with denominators floored at 0.2 Hartree. Form R = M residual, then R ← R − β M K(R) before orthogonalization. K uses the off-diagonal action of F on both spin sectors. The rank8 variant adds the eight largest retained Coulomb eigenmodes with their diagonal contributions removed. The projected solve always uses the original H. The reference energy enters only the score.

The exploratory screen in native/response.py used 2.08 Å, ranks 0, 1, 2, 4, 6, 8, 12 and five damping values. Larger damping was unstable. We fixed β = 0.5 and compared ranks 0 and 8 at five previously studied spacings and three additional spacings (2.12, 2.18 and 2.25 Å). The rank8 errors on those three were 0.02498, 0.03898 and 0.05007 kcal/mol. All nine beat the 16-application baseline.

With 21 interaction factors, the original implementation uses 44 dense 70 × 70 products per H application. Rank8 adds 18 products per update, so 11 applications plus 10 corrections cost 664 products versus 704 for 16 baseline applications. Other spacings can retain more factors. This count excludes preprocessing, diagnostic runs, vector operations and small projected solves. It is not a timing benchmark.

In the CSV base11/12/15 are ordinary diagonal solvers. Off and rank8 use no density filter. Full and rank8full add the exact classical density filter with weight 0.75. These deterministic rows use binary passes. The other rows count passes out of 100 seeds (10100–10199) under Task 99 sampling and 2% mixing. Previous uses the original bounded update. Bounded, random and population controls all use the F correction alone before filtering. Positive gains favor the row over off. Intervals use 10,000 paired bootstrap resamples of seed indices. The measurements still require full simulated states. The strongest result is classical and does not establish quantum advantage.

## Tasks 101–102. H10 and H12 transfer

Run `python large_run.py` from this folder with NumPy and SciPy. Allow several minutes for the H12 reference alone. The runner writes per-case logs into work/large and prints convergence rows along with progress. Use `python large_report.py > work/large/convergence.csv` to isolate the table. Files in results are snapshots. No credentials are needed.

The larger systems use sparse fixed-spin determinant operators. H8, H10 and H12 have 4,900, 63,504 and 853,776 coefficients respectively in the half-filled sector. The solver still stores complete state vectors. The energy reference uses a separate random-start Lanczos eigensolver on the same STO-3G Hamiltonian, with a residual check below 1e-8 Hartree. This checks numerical convergence within the model, without independent chemical validation. A separate implementation using unfactored integrals checks 32 output entries for each size at 2.08 Å. Its largest absolute discrepancy was 1.08e-13. The H8 reference agreed with the earlier dense implementation to 1e-13 Hartree.

[Convergence data](results/convergence.csv) track every expansion. Base is the unmodified diagonal solver. Off adds only the same-spin term. Fixed carries over eight interaction factors at damping 0.5 from Task 100. Scaled keeps as many factors as atoms at 0.5. Tuned uses the same factor count at 0.45, chosen by the lowest step-11 error in an [H10 damping sweep](results/damping.csv) at 2.08 Å. The H12 fixed and scaled trajectories were already in progress when choosing damping. These are exploratory comparisons. [Additional H10 spacings](results/transfer.csv) use the same settings. A rank of −1 in that table denotes the diagonal baseline.

The added preconditioner requires two sparse matrix products for each retained factor and two for the same-spin term per expansion. The number of full Hamiltonian actions excludes setup, scoring, diagnostics and the partial actions. No runtime or asymptotic advantage is inferred.

### Measurement check

At 2.08 Å on H10, simulated measurements steer the corrected residual with weight 0.75, using the same 2% uniform mixing and 30,384 shots per solve as Task 99. At each sampled update we rank 110 symmetry-compatible masks by summed products of observed populations, keep 38 and use 64 shots per mask. Each mask covers 60 determinant pairs. Bounded and randomized arms use 944 population shots per update. The population control gets all 3,376. Estimates are averaged starting at update index 3. This assumes ideal access to the reduced state before mixing.

Across [24 matched seeds](results/measure.csv), mean errors were 0.11064 for bounded coherences, 0.10668 for populations and 0.10981 for random signs. Bounded won 0/24 against populations and 6/24 against random signs. The classical step alone gave 0.07757. This evidence favors omitting the measurement filter for this case. No H12 measurement runs were made.

### Energy error at 2.08 Å in kcal/mol

| Chain | Base 11 | Fixed 11 | Scaled 11 | Tuned 11 | Base 16 | Tuned 16 |
|---|---:|---:|---:|---:|---:|---:|
| H8 | 0.33906 | 0.01564 | 0.01564 | 0.00863 | 0.06433 | 0.00025 |
| H10 | 1.03632 | 0.26977 | 0.21124 | 0.07757 | 0.18599 | 0.00875 |
| H12 | 1.69378 | 0.52253 | 0.28843 | 0.23318 | 0.37523 | 0.02752 |

The original fixed rule missed the 0.25 threshold on both larger chains at step 11. The revised classical rule passed on both, including H12 at one geometry only. At 11 applications on H10 it also gave 0.04118 and 0.11602 at 1.98 and 2.18 Å.
