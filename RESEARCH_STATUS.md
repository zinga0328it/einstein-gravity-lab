# Research status — 2026-11-30

## Progress
- Tests 1–16: baseline rotation-curve and weak-lensing comparisons, numerical audits, exploratory baryonic and gravitational models, and formal Lean checks of mathematical limiting cases.
- Tests 17–23: radial prediction experiments on SPARC and comparison with a simplified NFW halo; exploratory photometric model did not improve held-out predictions.
- Tests 24–29: synthetic-catalog stress tests, correlated uncertainties, and population-level marginal likelihood. The apparent evidence depends on the assumed uncertainty model.
- Tests 30–32: exploratory held-out SPARC comparisons and simulation-based calibration of robust likelihood models. These do not establish a physical variation of the acceleration scale or rule out dark matter.
- Test 33A/B: external early-type galaxy dataset acquired and file structure inspected. Sixteen galaxy identifiers were checked against SPARC; no exact normalized-name overlaps were reported. Population parameters were frozen before the external scoring step. External evaluation remains pending.

## Next checkpoint
Apply the frozen models to ATLAS3D/Lelli 2017 data, respecting their stellar mass-to-light conventions and distinct inner/outer kinematic measurements. Report paired predictive scores and uncertainties by galaxy, including negative results. Check sensitivity to observational systematics and distinguish exploratory findings from independent confirmation.

## Data sources
- SPARC and early-type galaxy mass models: https://astroweb.case.edu/SPARC/
- KiDS/GAMA weak-lensing RAR: https://kids.strw.leidenuniv.nl/
- Lelli et al. (2017): https://arxiv.org/abs/1610.08981

## Engineering status
The Rust MCP implementation and isolation have not yet been verified on the live server. Research scripts and detailed experimental results remain local; this public file records milestones only. No scientific discovery, error in a publication, or commercial validation is claimed.
