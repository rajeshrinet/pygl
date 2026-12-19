# PyGL changelogs

## 3.0.0 (development)
* `pygl.Grid`: periodic grids in 1, 2 and 3 dimensions with box lengths and real FFTs (multithreaded with scipy).
* `pygl.Model`: equations written as strings, e.g. `dt(phi) = lap(a*phi + b*phi**3 - kappa*lap(phi))`.
  The right-hand side is split automatically into an exact linear part (a matrix for each wavevector when
  fields are coupled) and a pseudo-spectral nonlinear part; second-order exponential time differencing.
  Operators: dx, dy, dz, lap, bilap, grad, div, curl, dot, grad2, adv, vec, stokes. Conserved and
  non-conserved noise with exact increments for linear modes; `dispersion()`, `summary()`, `stabilize()`.
* Fixes:
  * `dms.FD.diffmat` divided by h^m twice: derivatives were wrong by a factor h^-m unless h = 1.
  * `dms.FourierSpectral` had no box length (unit spacing only); `diffmat` for any order; `dealias` for Nx != Ny.
  * `solvers.Stokes` in 3D ignored kz in 1/k^2 and mixed index orders: the flow was not divergence free.
    In 2D the Nyquist modes broke incompressibility at the 1e-2 level. Now vectorised, with optional friction mu.
  * `utils.structureFactor` failed for dim=1; `utils.FiniteDifference.diffx2/diffy2/lap2` read outside the
    array at the boundaries (no periodic wrap, bounds checking off); 3D constructor assigned undefined attributes.
  * `models.FPS_ModelB.getLength` called an undefined function.
  * `import pygl` failed without tqdm (not in requirements); tqdm is now optional.
  * `examples/modelB.ipynb` called `pygl.solvers.ModelB`, which does not exist; rewritten with `pygl.Model`.
  * setup.py described the package as a library for epidemiological models.
* `examples/activeModels.ipynb` replaces `amb+.ipynb` and `amh_b+.ipynb`: active model B+ (reverse Ostwald
  ripening of two bubbles) and active model H (Stokes flow driven by the active stress), with noise given as a
  temperature (before, a fixed amplitude made the noise strength depend on the time step); saving to .mat is optional.
* `pygl.analysis`: `structure_factor` (shell-averaged S(k)), `length_scale` (L = 2 pi <1/k> from the first moment
  of S(k), which is not biased by the Porod tail), `correlation` (C(r) by Wiener-Khinchin) and `first_zero`.
* `examples/modelB_coarsening.ipynb`: Cahn's linear theory, L ~ t^{1/3} from two length definitions, scaling
  collapse, Porod's law, droplet ripening, and the Model A disc test dA/dt = -2 pi kappa. Runs in about 3 minutes,
  so it is not in the notebook tests.
* `solvers.Stokes` is back to typed Cython loops (the numpy version was 50% slower), with the fixes above kept.
* `examples/fourierMethod.ipynb` rewritten: DFT and a ten-line FFT with timings, the wavevectors of `pygl.Grid`,
  spectral versus finite-difference convergence, the Gibbs phenomenon, odd derivatives and the Nyquist mode,
  aliasing of products and the 2/3 rule, and stiffness (explicit Euler against ETD2 in `pygl.Model`). Fixes errors in
  the inverse DFT, the Cooley-Tukey step, the aliasing example and the translation demo.
* Examples numbered 01-10, with `examples/README.md`; `modelB_ST.ipynb` removed. New notebooks: `04_modelA.ipynb` (Allen-Cahn coarsening, t^{1/2},
  disc test) and `07_modelH.ipynb` (Model H with Stokes flow, L ~ t). New: `02_diffusionEquation.ipynb` (rewritten: exact solution,
  error and stability of finite differences, exact spectral step, random walkers, screening length), `09_grayScott.ipynb`
  (rewritten with `pygl.Model`: linear stability map, seeded patterns, a Turing pattern from noise; the old notebook used
  `np.int`, removed from numpy), `modelB_correlations.ipynb` (moved from the package folder, rewritten and merged into `06_modelB_coarsening.ipynb`:
  it called `pygl.solvers.ModelB`, which does not exist).
* `utils.avgStructFunc` put every shell one bin off; `utils.avgCorrFunc` used non-periodic, fftshifted distances. Both fixed,
  for 1, 2 and 3 dimensions.
* Tests: `tests/test_model.py` (pytest) checks the solvers against known results; run in CI.

## 2.0.0
* rename package to pygl 

## 1.0.0 
* first version on PyPI
