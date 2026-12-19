"""
Periodic grids with real Fourier transforms.

Arrays follow the numpy image convention: in 2D a field has shape (Ny, Nx), in
3D (Nz, Ny, Nx); the last axis is x. Sizes and lengths are given in the order
(x, y, z), which is how they are written on paper.
"""
import numpy as np

try:
    import scipy.fft as _fft
    _KW = {"workers": -1}                 # multithreaded FFTs
except ImportError:                        # pragma: no cover
    import numpy.fft as _fft
    _KW = {}


class Grid:
    """
    A periodic grid in 1, 2 or 3 dimensions.

    Parameters
    ----------
    N : int or tuple
        Number of points, (Nx,), (Nx, Ny) or (Nx, Ny, Nz). An int gives a
        square (cube) grid of dimension `dim`.
    L : float or tuple, optional
        Box length(s). If omitted, the grid spacing is 1 (L = N).
    dim : int
        Dimension, used when N is an int. Default 2.

    Example
    -------
    >>> g = Grid(256, L=128)            # 2D, 256 x 256 points, box 128 x 128
    >>> g.x, g.y                         # coordinates, broadcastable
    >>> g.k2                             # |k|^2 on the real-FFT grid
    """

    def __init__(self, N, L=None, dim=2):
        N = (int(N),)*dim if np.isscalar(N) else tuple(int(n) for n in N)
        self.dim = len(N)
        if self.dim not in (1, 2, 3):
            raise ValueError("pygl.Grid supports 1, 2 or 3 dimensions")
        L = tuple(float(n) for n in N) if L is None else ((float(L),)*self.dim if np.isscalar(L) else tuple(map(float, L)))
        self.N, self.L = N, L
        self.h = tuple(l/n for l, n in zip(L, N))
        self.shape = N[::-1]                                   # (Ny, Nx) etc.
        self.axes = tuple(range(-self.dim, 0))
        self.dV = float(np.prod(self.h))

        # wavevectors in the layout of rfftn over all axes: x (last axis) is halved
        ks = []
        for i in range(self.dim):
            n, h = N[i], self.h[i]
            k1 = 2*np.pi*(np.fft.rfftfreq(n, h) if i == 0 else np.fft.fftfreq(n, h))
            s = [1]*self.dim; s[self.dim-1-i] = len(k1)
            ks.append(k1.reshape(s))
        self.k = ks                                            # [kx, ky, kz]
        self.kshape = tuple(np.broadcast_shapes(*[k.shape for k in ks]))
        self.k2 = sum(k*k for k in ks)*np.ones(self.kshape)
        self.kmod = np.sqrt(self.k2)

        # 2/3 rule for dealiasing products
        m = np.ones(self.kshape, dtype=bool)
        for i, k in enumerate(ks):
            m &= np.abs(k) < (2/3)*np.pi/self.h[i]
        self.dealias = m

        # coordinates
        xs = []
        for i in range(self.dim):
            s = [1]*self.dim; s[self.dim-1-i] = N[i]
            xs.append((np.arange(N[i])*self.h[i]).reshape(s))
        self.coords = xs

    # convenient names
    @property
    def x(self): return self.coords[0]
    @property
    def y(self): return self.coords[1]
    @property
    def z(self): return self.coords[2]
    @property
    def kx(self): return self.k[0]
    @property
    def ky(self): return self.k[1]
    @property
    def kz(self): return self.k[2]

    def fft(self, u):
        """Real FFT over the spatial axes (leading axes are batched)."""
        return _fft.rfftn(u, axes=self.axes, **_KW)

    def ifft(self, U):
        """Inverse of fft: back to real space."""
        return _fft.irfftn(U, s=self.shape, axes=self.axes, **_KW)

    def zeros(self):
        return np.zeros(self.shape)

    def noise(self, amplitude=1., rng=None):
        """Uncorrelated Gaussian noise of the given standard deviation on every grid point."""
        rng = np.random.default_rng() if rng is None else rng
        return amplitude*rng.standard_normal(self.shape)

    def __repr__(self):
        return f"Grid(N={self.N}, L={self.L})"
