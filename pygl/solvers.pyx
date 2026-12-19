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
        if self.dim == 2:
            self._solve2d(np.ascontiguousarray(fk[0], dtype=complex), np.ascontiguousarray(fk[1], dtype=complex))
        else:
            self._solve3d(np.ascontiguousarray(fk[0], dtype=complex), np.ascontiguousarray(fk[1], dtype=complex),
                          np.ascontiguousarray(fk[2], dtype=complex))
        return

    @cython.boundscheck(False)
    @cython.wraparound(False)
    @cython.cdivision(True)
    cdef _solve2d(self, double complex [:, :] fx, double complex [:, :] fy):
        cdef int Ny = fx.shape[0], Nx = fx.shape[1], i, j
        cdef double [:, :] kx = self.k[0], ky = self.k[1], G = self.G
        vkx = np.empty((Ny, Nx), dtype=complex); vky = np.empty((Ny, Nx), dtype=complex)
        cdef double complex [:, :] vx = vkx, vy = vky
        cdef double complex kf
        for j in range(Ny):
            for i in range(Nx):
                kf = kx[j, i]*fx[j, i] + ky[j, i]*fy[j, i]          # k is a unit vector, zero at k = 0 and Nyquist
                vx[j, i] = (fx[j, i] - kx[j, i]*kf)*G[j, i]
                vy[j, i] = (fy[j, i] - ky[j, i]*kf)*G[j, i]
        self.vkx, self.vky = vkx, vky
        self.vx = np.real(np.fft.ifft2(vkx)); self.vy = np.real(np.fft.ifft2(vky))

    @cython.boundscheck(False)
    @cython.wraparound(False)
    @cython.cdivision(True)
    cdef _solve3d(self, double complex [:, :, :] fx, double complex [:, :, :] fy, double complex [:, :, :] fz):
        cdef int Nz = fx.shape[0], Ny = fx.shape[1], Nx = fx.shape[2], i, j, l
        cdef double [:, :, :] kx = self.k[0], ky = self.k[1], kz = self.k[2], G = self.G
        vkx = np.empty((Nz, Ny, Nx), dtype=complex); vky = np.empty_like(vkx); vkz = np.empty_like(vkx)
        cdef double complex [:, :, :] vx = vkx, vy = vky, vz = vkz
        cdef double complex kf
        for l in range(Nz):
            for j in range(Ny):
                for i in range(Nx):
                    kf = kx[l, j, i]*fx[l, j, i] + ky[l, j, i]*fy[l, j, i] + kz[l, j, i]*fz[l, j, i]
                    vx[l, j, i] = (fx[l, j, i] - kx[l, j, i]*kf)*G[l, j, i]
                    vy[l, j, i] = (fy[l, j, i] - ky[l, j, i]*kf)*G[l, j, i]
                    vz[l, j, i] = (fz[l, j, i] - kz[l, j, i]*kf)*G[l, j, i]
        self.vkx, self.vky, self.vkz = vkx, vky, vkz
        self.vx = np.real(np.fft.ifftn(vkx)); self.vy = np.real(np.fft.ifftn(vky)); self.vz = np.real(np.fft.ifftn(vkz))
