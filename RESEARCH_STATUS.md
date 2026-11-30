# Research status — 2026-11-30

Project: Einstein Gravity Lab — Servicess.net Research & Development.
Research led by Alessandro Pepe with AI-assisted programming and analysis.

## Progress
- Tests 1–16: baseline rotation-curve and weak-lensing comparisons, numerical audits, exploratory baryonic and gravitational models, and Lean 4 checks of mathematical limiting cases. The original constant-factor model was contradicted under the stated assumptions; the gradient-based H5 model did not improve held-out predictions.
- Tests 17–23: radial prediction experiments on SPARC and comparison with a simplified NFW halo. The photometric H23 model worsened held-out RMSE (0.192187 vs 0.179337 for calibrated universal RAR).
- Tests 24–29: synthetic-catalog stress tests, correlated uncertainties, and population-level marginal likelihood. Test 27 Monte Carlo tail fraction 0.053; Test 29 tail fraction 0.287. Evidence depends on the assumed uncertainty model.
- Tests 30–32: exploratory held-out SPARC comparisons on 102 galaxies and simulation-based calibration of robust likelihood models. Test 32 observed mean log predictive score difference 0.5457438966288629; Monte Carlo tail fraction 0.002 (zero of 499 null realizations at least as large; finite-simulation correction); estimated power 95.79% for the specified 0.20 dex simulated dispersion. The Student-4 likelihood was selected after exploratory analysis. These results do not establish physical variation of the acceleration scale or rule out dark matter.
- Test 33A/B: external early-type galaxy dataset acquired and file structure inspected. Sixteen normalized galaxy identifiers showed no exact-name overlaps with SPARC. Population parameters frozen before external scoring.
- Test 34: external ATLAS3D/Lelli 2017 evaluation completed. Mean score difference favors the variable-scale population model, but the paired galaxy bootstrap interval includes zero. External confirmation is inconclusive.
- Tests 35–36: shape-only comparison and simulation-based external power analysis completed; neither external comparison conclusively favors dispersion.

## Frozen protocol for Test 34
- Fixed acceleration scale: 1.426202672924422e-10 m/s^2.
- Variable model central scale: 1.2711044702127467e-10 m/s^2.
- Population dispersion: 0.20 dex in log10(a0).
- Student likelihood: nu=4; assumed correlated log-velocity error amplitude 0.10, exponential correlation length 1 in log radius.
- RAR: g_obs = g_bar / (1 - exp(-sqrt(g_bar/a0))).
- ETG stellar mass-to-light baseline: 0.8; shared stellar mass correction marginalized on a truncated +/-0.2 dex grid. Distance and inclination uncertainties propagated approximately. Two kinematic measurements per galaxy.
- Primary comparison: difference in log marginal predictive scores, variable minus fixed, equal weight per galaxy; paired bootstrap (10,000 resamples, seed 42). Positive means favor the variable model.

## Test 34 observed results (reported from ALE terminal)
| Galaxy | Log-score difference (rounded) |
|---|---:|
| NGC2685 | -0.344671 |
| NGC2824 | 0.338075 |
| NGC2859 | -0.089382 |
| NGC2974 | -0.083370 |
| NGC3522 | 0.286223 |
| NGC3626 | 0.526099 |
| NGC3838 | -0.296988 |
| NGC3941 | 0.314294 |
| NGC3945 | 0.139159 |
| NGC3998 | -0.133458 |
| NGC4203 | -0.161960 |
| NGC4262 | -0.218979 |
| NGC4278 | -0.149738 |
| NGC5582 | 0.657934 |
| NGC6798 | 0.103446 |
| UGC6176 | 0.145004 |

- Galaxies: 16; positive differences: 8.
- Mean difference (full precision): 0.064480444891852.
- Bootstrap 95% interval: [-0.07217224, 0.20877365].
- Conclusion: no statistically conclusive external advantage under this protocol. The sample is small, was previously used in RAR research, and differs from SPARC in kinematic methods and stellar population assumptions. Do not equate phenomenological dispersion with a physical variation of gravity.

## Tests 35–36: shape-only comparison and external statistical power

Test 35 compared the log velocity ratio at the two measurements selected by the extrema of baryonic acceleration, with the frozen Student-4 population parameters. The shared additive log-velocity offset cancels in the ratio, but not every distance-dependent modeling error. Both datasets had already been examined, so this is diagnostic, not independent confirmation.

| Sample | Comparison (variable minus fixed) | Mean log-score difference | Positive galaxies | Bootstrap 95% |
|---|---|---:|---:|---|
| SPARC (102) | Separately calibrated fixed scale | 0.007653406277795529 | 54 | [-0.00571095, 0.02362002] |
| SPARC (102) | Same central scale (dispersion only) | 0.00559550660111332 | 55 | [-0.00254389, 0.01532342] |
| ATLAS3D (16) | Separately calibrated fixed scale | 0.03817900574577088 | 7 | [-0.06140888, 0.14803327] |
| ATLAS3D (16) | Same central scale (dispersion only) | -0.006514811254808505 | 8 | [-0.07303887, 0.06363256] |

Test 36 compared the two frozen models at the same central a0, using 999 synthetic null catalogues for threshold calibration, 999 independent null catalogues for false-positive estimation, and 999 alternative catalogues (0.20 dex dispersion) for sensitivity estimation. Seed 2036. Student-4 correlated log-velocity noise and truncated stellar mass prior as previously specified.

| Method | Observed mean log-score difference | Simulated 95% threshold | Monte Carlo tail fraction | False-positive rate | Power |
|---|---:|---:|---:|---:|---:|
| Absolute velocities | 0.05189481780198385 | 0.0688501848788159 | 0.092 | 4.1041% | 25.3253% |
| Shape only | -0.0065148112548083364 | 0.0449139568797123 | 0.447 | 5.0050% | 15.8158% |

Conclusion: neither observed comparison reaches the prespecified 5% threshold. Under the assumed simulation model, an external sample of this size has low power; the non-significant result cannot exclude 0.20 dex dispersion. This does not imply that a physical dispersion exists. Power is conditional on the adopted likelihood, covariance, stellar mass prior and sample design.

## Data provenance
- SPARC and early-type galaxy mass models: https://astroweb.case.edu/SPARC/
- Lelli et al. (2017): https://arxiv.org/abs/1610.08981
- ATLAS3D catalogue: https://astroweb.case.edu/SPARC/ETG_Lelli2017.mrt — SHA256 bf48cf65ffd0b2e9cde960d915798da3cb795527cd10f4e0de71b4ef152c4376
- ATLAS3D rotation models: https://astroweb.case.edu/SPARC/Rotmod_ETG.zip — SHA256 e640cd0f387588b83d8755321a9f385bb674369b6c42f05e89cfafdccad7af34
- KiDS/GAMA weak-lensing RAR: https://kids.strw.leidenuniv.nl/
- KiDS RAR archive: https://kids.strw.leidenuniv.nl/sci_data/brouwer2021_rar.tar — SHA256 73adc2d4e848fa0a6a43187f7b5447e749b92eaec4a795b9902b0beaf8a78733
Hashes are recorded from the terminal, not independently authenticated against publisher-provided checksums.

## Next checkpoint
Freeze and preserve the original scripts and numerical outputs; estimate prospective sample-size requirements under the stated assumptions, audit the measurement covariance, then seek additional independent samples without tuning to their outcomes. Publish null results and all protocol changes. Confirm third-party data redistribution terms before including archives.

## Engineering and publication status
Rust MCP implementation and isolation have not yet been verified on the live server. This report is public with detailed results. The original experiment files on ALE have not yet been transferred to GitHub. No scientific discovery, error in a publication, exclusive rights to a formula, or commercial validation is claimed. A software/data license has not yet been selected.
