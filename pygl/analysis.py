"""
Measurements on fields: structure factor, correlation function, length scales.

Conventions (continuum normalisation, so results do not depend on the grid):

    S(k)   = < |phi_k|^2 > / V,          phi_k = integral of (phi - <phi>) e^{-i k.x} dx
    C(r)   = < dphi(x) dphi(x + r) >,    dphi = phi - <phi>      (C and S are a Fourier pair)

Radial averages are over shells |k| (or |r|) of width one grid spacing in k (or r).
All functions take a real field u on a pygl.Grid (or its shape and spacing via `grid`).
"""
import numpy as np


def _grid(u, grid, h):
    if grid is not None:
        return grid
    from .grid import Grid
    N = u.shape[::-1]
    return Grid(N, L=tuple(n*h for n in N))


def _rfft_weights(grid):
    """Each rfft mode with 0 < kx < Nyquist stands for itself and its mirror -kx."""
    w = np.full(grid.kshape, 2.)
    w[..., 0] = 1.
    if grid.N[0] % 2 == 0:
        w[..., -1] = 1.
    return w


def radial_average(values, radius, dr, weights=None, rmax=None):
    """Average `values` over shells of `radius` of width dr. Returns (shell centres, averages, counts)."""
    w = np.ones_like(radius, dtype=float) if weights is None else weights
    rmax = radius.max() if rmax is None else rmax
    idx = np.floor(radius/dr + .5).astype(int).ravel()            # shell n holds radius in [(n-1/2) dr, (n+1/2) dr)
    keep = radius.ravel() <= rmax
    idx, v, w = idx[keep], values.ravel()[keep], w.ravel()[keep]
    tot = np.bincount(idx, v*w); cnt = np.bincount(idx, w)
    ok = cnt > 0
    centres = np.arange(len(cnt))*dr
    return centres[ok], tot[ok]/cnt[ok], cnt[ok]


def structure_factor(u, grid=None, h=1., radial=True):
    """
    Structure factor of the field u (mean subtracted).
    radial=True: returns (k, S(k)) averaged over shells |k| = 0, dk, 2 dk, ... (k = 0 dropped).
    radial=False: returns S on the rfft grid (layout of grid.kshape).
    """
    g = _grid(u, grid, h)
    U = g.fft(u - u.mean())
    S = np.abs(U)**2*g.dV**2/np.prod(g.L)
    if not radial:
        return S
    dk = 2*np.pi/max(g.L)
    k, s, _ = radial_average(S, g.kmod, dk, _rfft_weights(g), rmax=min(np.pi/h for h in g.h))
    return k[1:], s[1:]


def length_scale(u, grid=None, h=1., method="shell"):
    """
    Domain size from the first moment of the structure factor.

    method="shell" (default): L = 2 pi  int S(k) dk / int k S(k) dk, with S(k) averaged over shells |k|.
        This is the usual definition. Large k (the Porod tail, S ~ k^-(d+1)) contributes little.
    method="modes": L = 2 pi  sum_k S / sum_k |k| S over all Fourier modes. In d dimensions the number of
        modes grows as k^(d-1), so the Porod tail adds a logarithmic contribution from the interface width
        (in 2D) and biases growth exponents low. Kept for comparison.
    """
    g = _grid(u, grid, h)
    if method == "shell":
        k, S = structure_factor(u, g)
        return 2*np.pi*np.trapezoid(S, k)/np.trapezoid(k*S, k)
    S = structure_factor(u, g, radial=False)*_rfft_weights(g)
    S.flat[0] = 0
    return 2*np.pi*S.sum()/(g.kmod*S).sum()


def correlation(u, grid=None, h=1., normalise=True):
    """
    Radially averaged two-point correlation C(r) of the fluctuations of u, using
    C = inverse FFT of |u_k|^2 (Wiener-Khinchin) and periodic distances.
    Returns (r, C(r)); with normalise=True, C(0) = 1.
    """
    g = _grid(u, grid, h)
    U = g.fft(u - u.mean())
    c = g.ifft(np.abs(U)**2)/np.prod(g.shape)                     # <du(x) du(x+r)>
    dist2 = 0
    for i in range(g.dim):
        n, hh = g.N[i], g.h[i]
        x = np.minimum(np.arange(n), n - np.arange(n))*hh         # periodic distance
        s = [1]*g.dim; s[g.dim-1-i] = n
        dist2 = dist2 + (x**2).reshape(s)
    r = np.sqrt(dist2)*np.ones(g.shape)
    rr, C, _ = radial_average(c, r, min(g.h), rmax=min(g.L)/2)
    return (rr, C/C[0]) if normalise else (rr, C)


def first_zero(r, C):
    """First zero crossing of C(r), by linear interpolation: a length scale of the pattern."""
    i = np.nonzero(C <= 0)[0]
    if len(i) == 0:
        return np.nan
    i = i[0]
    return r[i-1] + (r[i] - r[i-1])*C[i-1]/(C[i-1] - C[i])
