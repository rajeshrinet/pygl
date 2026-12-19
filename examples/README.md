# PyGL examples

Notebooks, numbered in the order we suggest reading them. Each runs from top to bottom on a laptop; the
times were measured on a 2-core machine. All notebooks except 06, 07 and 10 are run in the tests
(`cd tests && python testNotebooks.py`, about 5 minutes).

To run them, install pygl 3 from a checkout (`pip install -r requirements.txt`, then `pip install -e .`;
see the [main README](https://github.com/rajeshrinet/pygl/blob/master/README.md)). The PyPI release, pygl 2, does not have `pygl.Model`.

## Numerics

| | notebook | what it shows | time |
|---|---|---|---|
| 01 | [Fourier methods](01_fourierMethod.ipynb) | The DFT and a ten-line FFT; the wavevectors of `pygl.Grid`; spectral against finite-difference derivatives (exponential against power-law convergence); the Gibbs phenomenon; the Nyquist mode in odd derivatives; aliasing in products and the 2/3 rule; stiffness, and why the linear part is integrated exactly. | 2 s |
| 02 | [The diffusion equation](02_diffusionEquation.ipynb) | A first solver by hand, checked against the exact periodic Gaussian: finite differences with Euler (error in $h$ and $\Delta t$, the stability limit $h^2/2D$ and the checkerboard instability), explicit and exact time stepping in Fourier space, the same with `pygl.Model`, random walkers, and a source with decay in 2D (screening length $\sqrt{D\tau}$, $K_0$ profile). | 5 s |
| 03 | [Writing equations](03_equations.ipynb) | `pygl.Model`: equations as strings, `summary()`, `dispersion()`, `stabilize()`, noise. Model B, active model B+, Swift–Hohenberg, Brusselator (Turing), non-reciprocal Cahn–Hilliard, active nematic with Stokes flow. | 1.5 min |

## Phase separation

Models A, B and H are the three classic relaxational dynamics (Hohenberg and Halperin 1977).

| | notebook | what it shows | time |
|---|---|---|---|
| 04 | [Model A](04_modelA.ipynb) | Non-conserved dynamics (Allen–Cahn): $k = 0$ grows fastest; coarsening $L \propto t^{1/2}$ from the interface length and from $S(k)$; a shrinking disc, $dA/dt = -2\pi\kappa$ (and how a large time step spoils it); the mean is not conserved. | 1.5 min |
| 05 | [Model B](05_modelB.ipynb) | Free energy, binodals and spinodals; phase separation from a quench. | 35 s |
| 06 | [Coarsening in Model B](06_modelB_coarsening.ipynb) | Cahn's linear theory against simulation; $S(k)$ and $C(r)$, with checks against a direct average and the sum rule and two common mistakes; $L \propto t^{1/3}$ from both; scaling collapse; Porod's law; droplet ripening. | 3 min |
| 07 | [Model H](07_modelH.ipynb) | Phase separation with a Stokes fluid: the capillary force drives flow, and domains grow as $L \propto t$ (Siggia) instead of $t^{1/3}$; streamlines; why in 2D the linear law holds only while the pattern stays connected. | 2 min |

## Active matter and patterns

| | notebook | what it shows | time |
|---|---|---|---|
| 08 | [Active models](08_activeModels.ipynb) | Active model B+ (reverse Ostwald ripening of two bubbles) and active model H (the active stress drives a Stokes flow). | 40 s |
| 09 | [Gray–Scott](09_grayScott.ipynb) | Reaction–diffusion: uniform states and their linear stability over the $(F, K)$ plane; seeded simulations; self-replicating spots; a true Turing pattern from noise, with the wavelength of linear theory. | 35 s |

## Performance

| | notebook | what it shows | time |
|---|---|---|---|
| 10 | [Benchmark](10_benchmark.ipynb) | `pygl.Model` (ETD2, real FFTs) against `pygl.models.FPS_ModelB` (pygl 2) at equal accuracy. | 3.5 min |

## Conventions

* Fields have shape `(Ny, Nx)` in 2D and `(Nz, Ny, Nx)` in 3D: x is the last axis. Sizes and box lengths
  are given as `(x, y, z)`: `pygl.Grid((Nx, Ny), L=(Lx, Ly))`.
* Box lengths are physical; if `L` is omitted the grid spacing is 1.
* Each notebook ends with exercises; most of them take a few lines of code.
