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
