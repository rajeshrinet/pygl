import  numpy as np
cimport numpy as np
cimport cython
from libc.math cimport sqrt, pow, log, sin, cos, exp
from cython.parallel import prange

cdef double PI = 3.14159265359
fft2  = np.fft.fft2
ifft2 = np.fft.ifft2
randn = np.random.randn

cdef extern from "stdlib.h" nogil:
    double drand48()
    void srand48(long int seedval)

cdef extern from "time.h":
    long int time(int)
srand48(time(0))

cdef double gaussianRn() nogil:
    cdef int iset = 0;
    cdef double fac, rsq, v1, v2;
  
    if (iset == 0): 
        v1 = 2.0*drand48()-1.0;
        v2 = 2.0*drand48()-1.0;
        rsq = v1*v1 + v2*v2;
        while (rsq >= 1.0 or rsq == 0.0):
            v1 = 2.0*drand48()-1.0;
            v2 = 2.0*drand48()-1.0;
            rsq = v1*v1 + v2*v2;
        fac = sqrt(-2.0*log(rsq)/rsq);
        iset = 1
        return v2*fac
    else:
        iset = 0
        return v1*fac


def getRN():
    return (gaussianRn())

DTYPE   = np.float64


cdef class Stokes:
    """
    Numerical solution of the Stokes equation on a periodic 2D or 3D grid,

        eta lap u - mu u - grad p + f = 0,    div u = 0,

    by projection in Fourier space:  u_k = (I - k k / k^2) f_k / (eta k^2 + mu).
    The k = 0 mode and the Nyquist modes are set to zero.

    Parameters
    ----------
    eta: float 
        Viscosity of the fluid
    grid: dict 
        "dim", "Nx", "Ny" (and "Nz"); optional "Lx", "Ly", "Lz" (default: unit spacing)
    mu: float, optional
        Friction with a substrate (default 0)

    Example
    ----------
    >>> import pygl 
    >>> eta    = .1
    >>> grid   = {"dim":2, "Nx":32, "Ny":32}
    >>> stokes = pygl.solvers.Stokes(eta, grid)
    >>> stokes.solve((np.fft.fft2(fx), np.fft.fft2(fy)))     # stokes.vx, stokes.vy
   """
    cdef:
        readonly int Nx, Ny, Nz, dim
        readonly double eta, mu
        readonly object k, G, vx, vy, vz, vkx, vky, vkz

    def __init__(self, eta, grid, mu=0.0):
        self.dim = grid.get('dim'); self.eta = eta; self.mu = mu
        if self.dim not in (2, 3):
            raise Exception('Current support is only for 2D or 3D')
        Ns = [grid.get('Nx'), grid.get('Ny', grid.get('Nx'))] + ([grid.get('Nz', grid.get('Nx'))] if self.dim == 3 else [])
        Ls = [grid.get(k, n) for k, n in zip(('Lx', 'Ly', 'Lz'), Ns)]
        self.Nx, self.Ny = Ns[0], Ns[1]; self.Nz = Ns[2] if self.dim == 3 else 0
        ks = []
        for n, L in zip(Ns, Ls):
            k1 = 2*np.pi*np.fft.fftfreq(n, L/n)
            if n % 2 == 0:
                k1[n//2] = 0                                   # Nyquist mode: no derivative
            ks.append(k1)
        # arrays are indexed (y, x) or (z, y, x)
        grids = np.meshgrid(*ks[::-1], indexing='ij')[::-1]    # kx, ky, (kz)
        self.k = grids
        k2 = grids[0]*grids[0]
        for kk in grids[1:]:
            k2 = k2 + kk*kk
        zero = k2 == 0
        self.G = np.where(zero, 0, 1/np.where(zero, 1, eta*k2 + mu))
        unit = []
        for kk in grids:
            unit.append(np.where(zero, 0, kk/np.sqrt(np.where(zero, 1, k2))))   # unit vectors
        self.k = unit

    cpdef solve(self, fk):
        """
        Compute the flow given the Fourier transform of the force per unit area (or volume),
        fk = (fkx, fky[, fkz]). Results in self.vx, self.vy (, self.vz) and their transforms self.vkx, ...
        """
        cdef int i
        f = [np.asarray(fk[i]) for i in range(self.dim)]
        kf = self.k[0]*f[0]
        for i in range(1, self.dim):
            kf = kf + self.k[i]*f[i]
        vk = []
        for i in range(self.dim):
            vk.append((f[i] - self.k[i]*kf)*self.G)
        self.vkx, self.vky = vk[0], vk[1]
        self.vx = np.real(np.fft.ifftn(vk[0])); self.vy = np.real(np.fft.ifftn(vk[1]))
        if self.dim == 3:
            self.vkz = vk[2]; self.vz = np.real(np.fft.ifftn(vk[2]))
        return
