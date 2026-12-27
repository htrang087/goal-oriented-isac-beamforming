# Requirement-aware multi-target beamforming for ISAC via min-max CRB optimization

A base station serves several users and, with the same signal, estimates the angles of several targets. The targets have different accuracy requirements, for example 0.5 degrees for a critical target and 1 degree for the others. This project designs the transmit beamformers such that the worst ratio of the Cramer-Rao bound (CRB) to its requirement is as small as possible, under an SINR constraint for every user and equal power on every antenna.

- **Method:** exact semidefinite program, solved with CVX and SDPT3, with a tight relaxation and an optimality certificate.
- **Baseline:** the robust CRB design of Zhao et al., IEEE Wireless Communications Letters, 2024, whose results are reproduced first.
- **Extension:** one requirement per target, with the ratio of the requirements as the only parameter that changes.
- **Main finding:** when the requirements differ by a factor of four, ignoring them costs up to 7.5 dB on average. Adding them as weights to the baseline reduces the loss to at most 0.6 dB.

| Folder | Content |
|---|---|
| `paper/main.pdf` | 12-page paper in IEEE Transactions style; `paper/FORMULA_SOURCES.md` gives the original source of every formula |
| `slides/slides.pdf` | 11 slides and 12 backup slides |
| `code/` | MATLAB only |
| `results/SUMMARY.txt` | every number used in the paper and slides |
| `figures/` | all figures, one vector PDF per panel; `figures/slides/` has the same figures with larger text |

## Requirements
| Software | Version used for the results | Licence |
|---|---|---|
| MATLAB | R2026b Update 3 (26.2.0.3476561), Linux | commercial or academic MATLAB licence |
| Parallel Computing Toolbox | release of the MATLAB version | separate toolbox licence; needed for the long runs only |
| CVX | 2.2 | free; the standard version is enough, no CVX Professional licence |
| SDPT3 | version bundled with CVX 2.2 (4.0) | free (GPL v2); no Gurobi or MOSEK licence |

- CVX is available from <https://cvxr.com/cvx/download/>. Unpack it and run `cvx_setup` once in its folder. If CVX is not on the MATLAB path, call `setup_cvx('/path/to/cvx')` first.
- Older MATLAB: `make_figures`, `test_identities`, `test_final` and `demo_requirement` were also run in R2024a on Windows. Before R2025a, `make_figures` exports with `print`, so fonts and legend spacing can differ slightly.
- Solver status: with `cvx_precision high`, CVX reports `Solved` only below a tolerance of 1.8e-12 and `Inaccurate/Solved` below 1.3e-6. In the main study, 2261 of 3900 runs returned `Solved`, 1639 `Inaccurate/Solved`, and none failed. All designs passed the independent feasibility check in `eval_goal.m`, and `certify.m` bounds the gap of the P-goal designs.
- LaTeX with IEEEtran and beamer, only to rebuild the PDFs: `latexmk -pdf main.tex` in `paper/`, `latexmk -pdf slides.tex` in `slides/`.

If `cvx_global` reports "Dot indexing is not supported", run `cvx_setup` once from the CVX copy you want to keep. It overwrites the saved MATLAB path.

## Quick start (in `code/`)
```matlab
test_identities                    % every formula on random data, no solver
test_final                         % 10 checks of the solver, prices and certificate
demo_requirement                   % live demo, about 12 s: delta_1 from 1 to 0.5 degrees
demo_requirement(1,0.5,false)      % backup: replay the saved solution
summarise; make_figures            % numbers and figures from the saved results, about 1 min
make_figures([],'slides')          % the same figures with larger text
```
The saved results in `results/` are enough for every number and figure, so no long run is needed. To check the main result, look for `LOSS to P-goal` in `results/SUMMARY.txt`:

| Main result (20 channels) | Expected value |
|---|---|
| Loss of P-exact, 7 deg separation, ratio 4 | 7.54 dB |
| Loss of P-eig, 7 deg and 20 deg separation, ratio 4 | 7.08 dB and 7.31 dB |
| Largest mean loss of W. P-eig | 0.59 dB |
| Largest mean loss of W. P-diag, 2.75 deg separation | 7.99 dB |
| Largest certified relative gap of P-goal, 780 designs | 7.4e-10 |

## Experiment settings
Defined in `code/zhao_params.m`; each `run_*.m` changes only what it states.

| Setting | Value |
|---|---|
| Antennas, users, targets | N = 32, K = 6, M = 3 |
| Transmit power, block length | 30 dBm, equal power per antenna; L = 64 |
| Noise powers | 0 dBm for users and radar |
| SINR target | 15 dB for every user |
| Reflection coefficients | (7, 3, 5) * 1e-4 * (1+j) |
| Target angles | (-45, 0, 60) deg, or (-D, 0, D) |
| Requirements | 0.5 deg for the tight target, 0.5 * rho deg for the others |
| Channels | 20 Rayleigh channels, seeds 20261105 to 20261124, the same for every design |
| Solver | SDPT3 through CVX, `cvx_precision high` |

## Reproduce the experiments
`run_all` repeats everything. For long runs use the guarded script, which caps the memory, logs the temperature and stops its own job above 95 C:
```bash
./safe_run.sh 14 "run_main(20)" main 16-31   # 14 workers on the efficiency cores; set MATLAB=/path/to/matlab if needed
```
Interrupted runs continue from the last checkpoint when the same command is repeated.

**Do not start with all cores.** On the i9-13900K used here, 8 workers on the performance cores reached 99 C, and the computer restarted at about the time 24 workers were started. 14 workers on the efficiency cores completed the runs, normally below 90 C.

| Script | Solves | Result |
|---|---|---|
| `run_zhao` | 9 + ablation | Figs. 2 and 8 (settings of Zhao et al., Figs. 2 and 3), check of the residual constraint (Remark 1) |
| `run_sweeps(20)` | 2360 | Figs. 3 and 4 (settings of Zhao et al., Figs. 4 and 5) |
| `run_separation(20)` | 1500 | Fig. 5 loss against the target separation |
| `prepare_loss` | none, reuses `run_main` | Fig. 9 loss table |
| `run_main(20)` | 3900 | Fig. 9 main result, prices, Table III |
| `run_free(20)` | about 1800 | Fig. 6 critical ratio, check of the threshold |
| `check_prices` | none, reuses `run_main` | price rule, 9360 pairs |
| `run_unequal(20)` | 200 | unequal SINR targets |
| `run_convergence` | 1 + 15 | Fig. 7 convergence |
| `run_mismatch(200)` | none, reuses `run_main` | wrong angles (text and backup slide) |
| `run_mle(1000)`, `run_mle_channels(1000)`, also with noise `-5` and `-10` dBm | none, reuses `run_main` | Fig. 10 ML error |
| `run_tradeoff(20)` | 363 | infeasible cases with 16 antennas |
| `run_beampattern` | 83 | beams of the single users (not in the paper) |
| `run_scaling` | 45, one thread | run time against N and K |
| `run_timing` | 75, one thread | Table IV, run time of P-goal and the weighted surrogates |

`make_figures('main')` redraws one figure; names: beampattern, sinr, users, bars, separation, main, free, conv, mle (in the paper), mismatch (backup slides).

Names: `results/SUMMARY.txt` and the solver code keep the earlier labels W.T.M. (T.M.-echo in the paper) and W. T.M. (T.M.-req, method `'wsum'`). The code method `'exact'` is P-goal, or P-exact if all requirements are equal. `'eig'` is the design of Zhao et al.

Core files: `solve_goal.m` (all designs), `certify.m` (optimality certificate), `eval_goal.m` (independent evaluation), `recover_rank1.m` (beamformers). Seeds: channel `r` uses `20261105 + r - 1`.
