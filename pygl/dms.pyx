import  numpy as np
cimport numpy as np
cimport cython
from libc.math cimport sqrt, pow
cdef double PI = 3.14159265359
from scipy.sparse import spdiags
DTYPE   = np.float64
ctypedef np.float_t DTYPE_t



@cython.wraparound(False)
@cython.boundscheck(False)
@cython.cdivision(True)
cdef class FD:
    ''' 
    Finite Differenc (central) NxN  differentiation matrix (DM)
    '''
    cdef:
        readonly int N, s, st
        readonly double h, facy, facz  
        readonly np.ndarray data, stp, beta, weights, data0, diagsL, diagsU

    
    def __init__(self, int N, int s, double h):
        '''
        N, s, h = grid, #stencil points (odd), grid spacing
        '''
        self.N  = N
        self.s  = s
        self.h  = h
        self.st = int(s/2.0-1.0/2.0)               

        self.data0   = np.ones((s, N), dtype=DTYPE)        
        self.data    = np.zeros((s, N), dtype=DTYPE)        
        self.stp     = np.arange(-self.st, self.st + 1, dtype=DTYPE)    # stencil points 
        self.beta    = np.ones((self.s), dtype=DTYPE) 
        self.weights = np.zeros((self.s), dtype=DTYPE) 

        self.diagsL  = np.arange(-(N-1), -(N-1)+self.st, 1)       # lower circulant for PBC
        self.diagsU  = np.arange(N-self.st, N, 1)                 # upper circulant


    cpdef diffmat(self, int m):
        '''
        m-th order differentiation matrix using central differences.
        '''
        cdef int N=self.N, s=self.s, st=self.st

        self.diffweight(m)           
        D = spdiags(self.data, self.stp, N, N)
        
        #ensure PBC  
        D += spdiags(self.data[st+1:s,:],self.diagsL,N,N) + spdiags(self.data[0:st,:],self.diagsU,N,N)
        
        # the weights already include 1/h^m (see diffweight); dividing again was a bug
        return D.tocsr()
            
        
    cpdef diffweight(self, int m):        
        '''
        *weights of the m-th order derivative using central Difference 
        *this can be read from the table if the code needs to be made fast
        *first generate the table using the code!
        Read more: Bengt Fornberg SIAM Review, Vol. 40, No. 3 (Sep., 1998)
        Calculation of Weights in Finite Difference Formulas
        '''
        cdef int i, j, k, ii, jj 
        wts=np.zeros((m+1, self.s), dtype=DTYPE)
        cdef double b0=1, bb, ihm=1.0/pow(self.h, m)
        for i in range(1, self.s):
            self.beta[i] = np.prod(self.stp[i]-self.stp[0:i])
        cdef double [:] bt = self.beta  
        cdef double [:,:] ww  = wts
        cdef double [:,:] d0  = self.data0
        cdef double [:,:] d1  = self.data 
        cdef double [:]   stp = self.stp

        ww[0,0] = 1.
        for i in range(1, self.s):
            jj = min(i, m)+1;   bb=b0/bt[i]
            for k in range(jj):
                ww[k, i] = bb*(k*ww[k-1,i-1]-(stp[i-1])*ww[k,i-1])
            b0 = bt[i]

            for j in range(i):
                for k in range(min(i,m),-1,-1):
                    ww[k,j] = ((stp[i])*ww[k,j]-k*ww[k-1,j])/(stp[i]-stp[j])
        
        for i in range(self.s):
            for j in range(self.N):
                d1[i,j] = d0[i,j] * ww[m, i] * ihm
        self.weights = wts[m, :] 
        return




@cython.wraparound(False)
@cython.boundscheck(False)
@cython.cdivision(True)
cdef class FourierSpectral:
    ''' 
    Spectral method using Fourier tranform to compute differentiation matrices (DM)

    grid: dict with "dim" and "Nx" (and "Ny"); optional "Lx", "Ly" (box lengths,
    default: unit grid spacing, L = N).
    '''
    cdef:
        readonly int Nx, Ny, dim
        readonly double h, facy, facz, Lx, Ly
        readonly np.ndarray data, kx, ky, ksq

    
    def __init__(self, grid):
        self.dim = grid.get('dim')
        self.Nx = grid.get('Nx')
        self.Lx = grid.get('Lx', self.Nx)
        kxx = 2*np.pi*np.fft.fftfreq(self.Nx, self.Lx/self.Nx)

        if self.dim == 1: 
            self.kx  = kxx
            self.ksq = self.kx*self.kx

        elif self.dim == 2:
            self.Ny = grid.get('Ny', self.Nx)
            self.Ly = grid.get('Ly', self.Ny)
            kyy = 2*np.pi*np.fft.fftfreq(self.Ny, self.Ly/self.Ny)
            self.kx, self.ky = np.meshgrid(kxx, kyy)
            self.ksq = self.kx*self.kx + self.ky*self.ky
        else:
            raise ValueError('FourierSpectral: dim must be 1 or 2; use pygl.Grid for 3D')


    cpdef diffmat(self, int m):
        '''
        m-th order differentiation operator in Fourier space. For dim=2 and odd m,
        a tuple (d^m/dx^m, d^m/dy^m); for even m, the m/2-th power of the Laplacian.
        '''
        if self.dim==1:
            return (1j*self.kx)**m
        if m % 2 == 1:
            return ((1j*self.kx)**m, (1j*self.ky)**m)
        return (-self.ksq)**(m//2)
            
        
    cpdef dealias(self, double kDA):        
        '''
        dealias operator
        kDA: fraction of the wavevectors which are not set to zero (2/3 for quadratic products)
        '''
        filtr = np.abs(self.kx) <= kDA*np.max(np.abs(self.kx))
        if self.dim == 2:
            filtr = filtr & (np.abs(self.ky) <= kDA*np.max(np.abs(self.ky)))
        return filtr.astype(float)
