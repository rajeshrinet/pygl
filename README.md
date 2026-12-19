![Self-propulsion of active droplets](https://raw.githubusercontent.com/rajeshrinet/pygl/master/examples/banner.jpeg)
## PyGL: statistical field theory in Python [![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/rajeshrinet/pygl/master?filepath=examples) ![CI](https://github.com/rajeshrinet/pygl/workflows/CI/badge.svg) ![Notebooks](https://github.com/rajeshrinet/pygl/workflows/Notebooks/badge.svg) [![Documentation Status](https://readthedocs.org/projects/pygl/badge/?version=latest)](https://pygl.readthedocs.io/en/latest/?badge=latest)[![PyPI version](https://badge.fury.io/py/pygl.svg)](https://badge.fury.io/py/pygl) [![Downloads](https://pepy.tech/badge/pygl)](https://pepy.tech/project/pygl)

[About](#about) |  [Documentation](https://pygl.readthedocs.io/en/latest/) | [News](#news) | [Installation](#installation) | [Examples](#examples) | [Publications ](#publications)| [Support](#support) | [License](#license)


## About
[PyGL](https://github.com/rajeshrinet/pygl) is a numerical library for statistical field theory in Python. The name GL corresponds to the [Ginzburg–Landau theory](https://en.wikipedia.org/wiki/Ginzburg%E2%80%93Landau_theory). The library has been specifically designed to study field theories without time-reversal symmetry. The library can be used to study models of statistical physics of various symmetries and conservation laws. In particular, we allow models with mass and momentum conservations. The library constructs differentiation matrices using finite-difference and spectral methods. To study the role of momentum conservation, the library also allows computing fluid flow from the solution of the Stokes equation. 

![Self-propulsion of active droplets](https://raw.githubusercontent.com/rajeshrinet/pystokes-misc/master/gallery/droplets/ssi.gif)

The above simulation is done using PyGL. It shows steady-state microphase separation (phase separation arrested to a length-scale) in an active scalar field theory. A self-shearing instability interrupts the growth of droplets by splitting them. Read more: https://arxiv.org/abs/1907.04819

 

## Write the equations, as on paper

```python
import numpy as np, pygl

g = pygl.Grid(256, L=128)                                   # periodic, 256 x 256 points
m = pygl.Model(g, "phi", dict(a=-.25, b=.25, kappa=1, lam=1.2, zeta=2),
               noise=dict(phi=("conserved", 0.02)))
m.define("mu", "a*phi + b*phi**3 - kappa*lap(phi) + lam*grad2(phi)")
m.equation("dt(phi) = lap(mu) - zeta*div(lap(phi)*grad(phi))")   # active model B+
m.set(phi=0.1*np.random.randn(*g.shape))
m.run(T=1000, dt=0.05, every=100)                          # snapshots in m.snapshots
```

PyGL splits each right-hand side into the part that is **linear in the fields** (in Fourier space a
multiplier, or a matrix for each wavevector when fields are coupled) and the **rest**. The linear part
is integrated exactly; the rest is evaluated pseudo-spectrally with real FFTs, with derivatives taken
from the Fourier coefficients and outer operators such as the `lap` in `lap(phi**3)` applied in Fourier
space. Time stepping is second-order exponential time differencing (ETD2), so stiff terms like $k^4$
put no limit on the time step.

Operators: `dx dy dz lap bilap grad div curl dot grad2 adv vec`, and `stokes(f, eta, mu)` for the
velocity solving $\eta\nabla^2\mathbf u-\mu\mathbf u-\nabla p+\mathbf f=0$, $\nabla\cdot\mathbf u=0$.
Also: `m.summary()` shows the split, `m.dispersion(k, about=...)` gives growth rates about a uniform
state, `m.stabilize("phi", "2*lap(phi)")` moves a linear term into the exact part (larger steps for
Cahn–Hilliard-type equations), and `noise=` adds conserved or non-conserved noise.
See [examples/03_equations.ipynb](examples/03_equations.ipynb): Model B, active model B+, Swift–Hohenberg,
Turing patterns (Brusselator), the non-reciprocal Cahn–Hilliard model, and an active nematic with Stokes flow;
and [examples/08_activeModels.ipynb](examples/08_activeModels.ipynb): active model B+ (reverse Ostwald ripening) and
active model H (with the fluid).

The [examples folder](examples/README.md) has ten numbered notebooks: Fourier methods and a first diffusion
solver; Models A, B and H, whose domains grow as $t^{1/2}$, $t^{1/3}$ and $t$; active models; and Gray–Scott patterns.

**Speed** (Model B, 256², to $t=200$; [examples/10_benchmark.ipynb](examples/10_benchmark.ipynb)):

| | time step | max error | time |
|---|---|---|---|
| `pygl.Model` | 0.5 | 1.9e-4 | 0.6 s |
| `pygl.models.FPS_ModelB` | 0.05 | 1.8e-4 | 8.9 s |
| `pygl.Model` | 0.05 | 1.5e-5 | 6.0 s |
| `pygl.models.FPS_ModelB` | 0.005 | 1.8e-5 | 99 s |


## Installation

### From a checkout of this repository

Install PyGL and required dependencies using

```
>> git clone https://github.com/rajeshrinet/pygl.git
>> cd pygl
>> pip install -r requirements.txt
>> pip install -e .
``` 

`-e` (editable) links the installation to the checkout, so changes to the Python files take effect at once.
After changing a Cython file (`pygl/*.pyx`), run `pip install -e .` again to recompile.
Run the tests with `python -m pytest tests` and the example notebooks with `cd tests && python testNotebooks.py`.

Install PyGL and its dependencies in a `pygl` environment:

```
>> git clone https://github.com/rajeshrinet/pygl.git
>> cd pygl
>> make env
>> conda activate pygl
>> make
```

### Pip
Alternatively, install the latest PyPI version

```
>> pip install pygl 
```

The PyPI release is pygl 2. `pygl.Model`, `pygl.Grid` and `pygl.analysis`, used in the examples, are in
pygl 3, which is not released yet; to install it from GitHub without cloning:

```
>> pip install git+https://github.com/rajeshrinet/pygl.git
```


## Examples

The [examples folder](examples/README.md) has notebooks numbered in the order we suggest reading them:

| | | |
|---|---|---|
| 01 | [Fourier methods](examples/01_fourierMethod.ipynb) | FFT, spectral derivatives, aliasing, stiffness |
| 02 | [The diffusion equation](examples/02_diffusionEquation.ipynb) | a first solver by hand, checked against the exact solution |
| 03 | [Writing equations](examples/03_equations.ipynb) | `pygl.Model` for Model B, active model B+, Swift–Hohenberg, Turing, NRCH, active nematics |
| 04 | [Model A](examples/04_modelA.ipynb) | non-conserved dynamics, $L \propto t^{1/2}$, curvature-driven motion |
| 05 | [Model B](examples/05_modelB.ipynb) | free energy, binodals and spinodals, phase separation |
| 06 | [Coarsening in Model B](examples/06_modelB_coarsening.ipynb) | $S(k)$, $C(r)$, $L \propto t^{1/3}$, scaling, Porod's law |
| 07 | [Model H](examples/07_modelH.ipynb) | phase separation with a Stokes fluid, $L \propto t$ |
| 08 | [Active models](examples/08_activeModels.ipynb) | active model B+ and active model H |
| 09 | [Gray–Scott](examples/09_grayScott.ipynb) | reaction–diffusion patterns and Turing instability |
| 10 | [Benchmark](examples/10_benchmark.ipynb) | speed of `pygl.Model` against pygl 2 |

## Publications
* [Hydrodynamically interrupted droplet growth in scalar active matter](https://doi.org/10.1103/PhysRevLett.123.148005). Rajesh Singh and Michael E. Cates. Phys. Rev. Lett. 123, 148005 (2019).

* [Self-propulsion of active droplets without liquid-crystalline order](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.2.032024). Rajesh Singh, Elsen Tjhung, and Michael E. Cates. Phys. Rev. Research 2, 032024(R) (2020).


## News
* Our paper has been highlighted in the Journal Club for Condensed Matter Physics with a [commentary](https://doi.org/10.36471/JCCM_March_2020_01).


## Support
Please use the [issue tracker](https://github.com/rajeshrinet/pygl/issues) on GitHub.

## License
We believe that openness and sharing improves the practice of science and increases the reach of its benefits. This code is released under the [MIT license](http://opensource.org/licenses/MIT). Our choice is guided by the excellent article on [Licensing for the scientist-programmer](http://www.ploscompbiol.org/article/info%3Adoi%2F10.1371%2Fjournal.pcbi.1002598). 



