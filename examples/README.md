# PyGL examples

Notebooks, numbered in the order we suggest reading them. Each runs from top to bottom on a laptop; the
time given is for one CPU core. All notebooks except 05, 07 and 10 are run in the tests
(`cd tests && python testNotebooks.py`).

## Numerics

| | notebook | what it shows | time |
|---|---|---|---|
| 01 | [Fourier methods](01_fourierMethod.ipynb) | The DFT and a ten-line FFT; the wavevectors of `pygl.Grid`; spectral against finite-difference derivatives (exponential against power-law convergence); the Gibbs phenomenon; the Nyquist mode in odd derivatives; aliasing in products and the 2/3 rule; stiffness, and why the linear part is integrated exactly. | 2 s |
| 02 | [The diffusion equation](02_diffusionEquation.ipynb) | A first solver by hand, checked against the exact periodic Gaussian: finite differences with Euler (error in $h$ and $\Delta t$, the stability limit $h^2/2D$ and the checkerboard instability), explicit and exact time stepping in Fourier space, the same with `pygl.Model`, random walkers, and a source with decay in 2D (screening length $\sqrt{D\tau}$, $K_0$ profile). | 7 s |
| 03 | [Writing equations](03_equations.ipynb) | `pygl.Model`: equations as strings, `summary()`, `dispersion()`, `stabilize()`, noise. Model B, active model B+, Swift–Hohenberg, Brusselator (Turing), non-reciprocal Cahn–Hilliard, active nematic with Stokes flow. | 80 s |

## Phase separation

| | notebook | what it shows | time |
|---|---|---|---|
| 04 | [Model B](04_modelB.ipynb) | Free energy, binodals and spinodals; phase separation from a quench. | 40 s |
| 05 | [Coarsening in Model B](05_modelB_coarsening.ipynb) | Cahn's linear theory against simulation; $L \propto t^{1/3}$ from $S(k)$ and from $C(r)$; scaling collapse; Porod's law; droplet ripening; the Model A disc test $dA/dt = -2\pi\kappa$. | 3 min |
| 06 | [Structure factor and correlation function](06_modelB_correlations.ipynb) | Definitions and normalisations; Wiener–Khinchin; checks against brute force and the sum rule; length scales; two common mistakes (an `fftshift` before the inverse FFT, non-periodic distances). | 12 s |
| 07 | [Model B with `FPS_ModelB`](07_modelB_ST.ipynb) | A long run with the pygl 2 solver `pygl.models.FPS_ModelB` and its structure factor. Uses LaTeX for the figure text (`usetex`) and $10^5$ steps on $256^2$. | long |

## Active matter and patterns

| | notebook | what it shows | time |
|---|---|---|---|
| 08 | [Active models](08_activeModels.ipynb) | Active model B+ (reverse Ostwald ripening of two bubbles) and active model H (the active stress drives a Stokes flow). | 30 s |
| 09 | [Gray–Scott](09_grayScott.ipynb) | Reaction–diffusion: uniform states and their linear stability over the $(F, K)$ plane; seeded simulations; self-replicating spots; a true Turing pattern from noise, with the wavelength of linear theory. | 45 s |

## Performance

| | notebook | what it shows | time |
|---|---|---|---|
| 10 | [Benchmark](10_benchmark.ipynb) | `pygl.Model` (ETD2, real FFTs) against `pygl.models.FPS_ModelB` (pygl 2) at equal accuracy. | 3.5 min |

## Conventions

* Fields have shape `(Ny, Nx)` in 2D and `(Nz, Ny, Nx)` in 3D: x is the last axis. Sizes and box lengths
  are given as `(x, y, z)`: `pygl.Grid((Nx, Ny), L=(Lx, Ly))`.
* Box lengths are physical; if `L` is omitted the grid spacing is 1.
* Each notebook ends with exercises; most of them take a few lines of code.
