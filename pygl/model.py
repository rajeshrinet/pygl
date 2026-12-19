"""
pygl.Model: write field equations as on paper, integrate them fast.

    >>> import numpy as np, pygl
    >>> g = pygl.Grid(256, L=128)
    >>> m = pygl.Model(g, fields="phi", params=dict(a=-.25, b=.25, kappa=1))
    >>> m.equation("dt(phi) = lap(a*phi + b*phi**3 - kappa*lap(phi))")
    >>> m.set(phi=0.1*np.random.randn(*g.shape))
    >>> m.run(T=1000, dt=0.5)
    >>> m["phi"]                          # the field in real space

How it works
------------
1. The right-hand side is split into a part linear in the fields with constant
   coefficients and the rest (see pygl.symbolic). The linear part becomes a
   matrix L(k) for every wavevector: diagonal if the fields are not coupled
   linearly, full otherwise (e.g. reaction-diffusion, non-reciprocal mixtures,
   flow alignment through the Stokes equation).
2. Time stepping is exponential time differencing (ETD2, Cox & Matthews 2002):
       U(t+h) = e^{hL} U + h phi_1(hL) N(t) + h phi_2(hL) [N(t) - N(t-h)]
   The linear part, including stiff terms like k^4, is exact; the time step is
   limited only by the nonlinear terms.
3. Nonlinear terms are evaluated pseudo-spectrally with real FFTs, dealiased by
   the 2/3 rule. Derivatives of the fields are taken directly from their Fourier
   coefficients; operators acting on a nonlinear term from outside are applied in
   Fourier space, so each group of terms costs one FFT. All transforms in a stage
   are batched into one multithreaded call.
"""
import numpy as np
import sympy as sp
import scipy.linalg as sla

from .grid import Grid
from .symbolic import Op, Stokes, Splitter, namespace, parse, variation, drop_constant_derivatives


from sympy.printing.numpy import NumPyPrinter


class _Printer(NumPyPrinter):
    """Prints small integer powers as products: phi*phi*phi is several times faster than phi**3."""
    def _print_Pow(self, e):
        b, p = e.args
        if p.is_Integer and 2 <= int(p) <= 6:
            x = "(%s)" % self._print(b)
            return "(" + "*".join([x]*int(p)) + ")"
        if p.is_Integer and -6 <= int(p) <= -1:
            x = "(%s)" % self._print(b)
            return "(1/(" + "*".join([x]*(-int(p))) + "))"
        return super()._print_Pow(e)


def _phi_scalar(z):
    """e^z, phi1(z) = (e^z-1)/z, phi2(z) = (e^z-1-z)/z^2, accurate for small |z|."""
    z = np.asarray(z)
    small = np.abs(z) < 1e-3
    zs = np.where(small, 1, z)
    em1 = np.expm1(zs)
    p1 = np.where(small, 1 + z/2 + z*z/6 + z**3/24, em1/zs)
    p2 = np.where(small, .5 + z/6 + z*z/24 + z**3/120, (em1 - zs)/(zs*zs))
    return np.exp(z), p1, p2


def _phi_matrix(A, chunk=32768):
    """e^A, phi1(A), phi2(A) for a stack of matrices A[..., n, n], from one exponential of a 3n x 3n block matrix."""
    n = A.shape[-1]; flat = A.reshape(-1, n, n); M = flat.shape[0]
    E, P1, P2 = (np.empty_like(flat, dtype=complex) for _ in range(3))
    I = np.eye(n)
    for s in range(0, M, chunk):
        a = flat[s:s+chunk]; B = np.zeros((len(a), 3*n, 3*n), dtype=complex)
        B[:, :n, :n] = a; B[:, :n, n:2*n] = I; B[:, n:2*n, 2*n:] = I
        X = sla.expm(B)
        E[s:s+chunk], P1[s:s+chunk], P2[s:s+chunk] = X[:, :n, :n], X[:, :n, n:2*n], X[:, :n, 2*n:]
    shp = A.shape
    return E.reshape(shp), P1.reshape(shp), P2.reshape(shp)


class _KGrid:
    """Wavevectors along one direction, for dispersion relations."""
    def __init__(self, k, dim, axis):
        k = np.asarray(k, dtype=float)
        self.k = [k if i == axis else 0*k for i in range(dim)]
        self.k2 = k*k; self.kshape = k.shape


class Model:
    """
    A set of fields obeying first-order-in-time equations on a periodic grid.

    Parameters
    ----------
    grid : pygl.Grid
    fields : str or list of str        e.g. "phi" or "u v" or ["q1", "q2"]
    params : dict                      numerical values of the parameters
    noise : dict, optional             field -> (kind, T) with kind "conserved" or "nonconserved";
                                       adds Gaussian white noise of strength T (Model A/B convention:
                                       <eta eta> = 2T delta for nonconserved, -2T lap delta for conserved)
    seed : int, optional               seed for the noise
    """

    def __init__(self, grid, fields, params=None, noise=None, seed=None):
        if isinstance(grid, (int, tuple)):
            grid = Grid(grid)
        self.grid = g = grid
        names = fields.replace(",", " ").split() if isinstance(fields, str) else list(fields)
        self.names = names
        self.params = dict(params or {})
        self.noise = dict(noise or {})
        self.rng = np.random.default_rng(seed)
        self.sym = {n: sp.Symbol(n, real=True) for n in names}
        self.psym = {p: sp.Symbol(p, real=True) for p in self.params}
        self.csym = {c: sp.Symbol(c, real=True) for c in "xyz"[:g.dim]}
        self.ns = namespace(g.dim)
        self.ns.update(self.sym); self.ns.update(self.psym); self.ns.update(self.csym)
        self.rhs = {}
        self.defs = {}
        self.stab = {}
        self.U = np.zeros((len(names),) + g.kshape, dtype=complex)
        self.t = 0.
        self.snapshots = []
        self._compiled = None
        self._coef_dt = None

    # ------------------------------------------------------------------ input
    def define(self, name, text):
        """Name an expression (scalar or vector) to use in later equations,
        e.g. m.define("mu", "a*phi + b*phi**3 - kappa*lap(phi)")."""
        self.defs[name] = parse(text, self.ns)
        self.ns[name] = self.defs[name]
        self._compiled = None
        return self.defs[name]

    def equation(self, text):
        """Add an equation 'dt(field) = right-hand side'."""
        import re
        lhs, rhs = text.split("=", 1)
        mt = re.fullmatch(r"\s*dt\(\s*(\w+)\s*\)\s*", lhs)
        if mt is None or mt.group(1) not in self.sym:
            raise ValueError("left-hand side must be dt(field) with a declared field: %r" % lhs)
        e = parse(rhs, self.ns)
        if isinstance(e, sp.MatrixBase):
            raise ValueError("right-hand side of %r is a vector" % text)
        self.rhs[self.sym[mt.group(1)]] = e
        self._compiled = None

    def stabilize(self, field, text):
        """
        Move a linear term into the exact part without changing the equation:
        dt(f) = [RHS - S] + S, with S (e.g. "2*lap(phi)") integrated exactly and
        subtracted from the explicit part. For Cahn-Hilliard-like equations,
        S = c*lap(phi) with c close to 3 phi_bulk^2 (the stiffness of the phi^3 term)
        allows much larger time steps.
        """
        if field not in self.sym:
            raise ValueError("unknown field %r" % field)
        self.stab[self.sym[field]] = parse(text, self.ns)
        self._compiled = None

    def set(self, **values):
        """Set fields in real space (arrays or numbers): m.set(phi=..., psi=0)."""
        for n, v in values.items():
            self.U[self.names.index(n)] = self.grid.fft(np.broadcast_to(np.asarray(v, float), self.grid.shape))
        self._old = None

    def update_params(self, **values):
        self.params.update(values); self._compiled = None

    # ----------------------------------------------------------------- output
    def __getitem__(self, name):
        return self.grid.ifft(self.U[self.names.index(name)])

    @property
    def fields(self):
        u = self.grid.ifft(self.U)
        return {n: u[i] for i, n in enumerate(self.names)}

    # ---------------------------------------------------------------- compile
    def _substituted(self, e):
        return e.xreplace({self.psym[p]: sp.Float(v) if not isinstance(v, int) else sp.Integer(v)
                           for p, v in self.params.items()})

    def compile(self):
        g = self.grid; fs = [self.sym[n] for n in self.names]
        missing = [n for n in self.names if self.sym[n] not in self.rhs]
        if missing:
            raise ValueError("no equation for: " + ", ".join(missing))
        S = Splitter(g, fs, self.csym.values())
        nf = len(fs)

        L = np.zeros((nf, nf) + g.kshape, dtype=complex)
        groups = []                              # (equation index, chain, g expression)
        for i, f in enumerate(fs):
            e = sp.expand(self._substituted(self.rhs[f]))
            lin, nl = S.split(e)
            for fj, m in lin.items():
                L[i, fs.index(fj)] += m
            for chain, gexpr in nl.items():
                if gexpr != 0:
                    groups.append((i, chain, gexpr))

        # every operator node that appears inside a nonlinear term
        nodes = set()
        def collect(e):
            for a in sp.preorder_traversal(e):
                if isinstance(a, (Op, Stokes)):
                    nodes.add(a)
        for _, _, gexpr in groups:
            collect(gexpr)
        changed = True
        while changed:                           # nodes inside nonlinear arguments of nodes
            changed = False
            for nd in list(nodes):
                _, nl = S.split(nd)
                for ge in nl.values():
                    before = len(nodes); collect(ge); changed |= len(nodes) > before

        def depth(e):
            inner = [depth(a) for a in e.args]
            return (1 if isinstance(e, (Op, Stokes)) else 0) + (max(inner) if inner else 0)
        nodes = sorted(nodes, key=lambda e: (depth(e), sp.srepr(e)))
        ph = {nd: sp.Symbol("_n%d" % k, real=True) for k, nd in enumerate(nodes)}
        args = fs + list(self.csym.values()) + [ph[nd] for nd in nodes]

        def lamb(e):
            return sp.lambdify(args, e.xreplace(ph), modules="numpy", printer=_Printer({"fully_qualified_modules": False, "inline": True, "allow_unknown_functions": True}))

        lin_nodes, nl_nodes = [], []
        for k, nd in enumerate(nodes):
            lin, nl = S.split(nd)
            mults = [(fs.index(f), m) for f, m in lin.items()]
            if not nl:
                lin_nodes.append((k, mults))
            else:
                nl_nodes.append((k, mults, [(S.chain_multiplier(ch), lamb(ge)) for ch, ge in nl.items()]))

        nl_groups = [(i, S.chain_multiplier(ch)*g.dealias, lamb(ge)) for i, ch, ge in groups]

        Sk = np.zeros_like(L)
        for f, e in self.stab.items():
            lin, nl = S.split(sp.expand(self._substituted(e)))
            if nl:
                raise ValueError("a stabilising term must be linear in the fields: %s" % e)
            i = fs.index(f)
            for fj, m in lin.items():
                Sk[i, fs.index(fj)] += m
        L = L + Sk
        diag = all(np.all(L[i, j] == 0) for i in range(nf) for j in range(nf) if i != j)
        self._compiled = dict(L=L, diag=diag, Sk=Sk if self.stab else None, nf=nf, nodes=nodes, lin_nodes=lin_nodes, nl_nodes=nl_nodes,
                              groups=nl_groups, split=[(i, ch, ge) for i, ch, ge in groups])
        self._coef_dt = None
        self._old = None
        return self

    def _coefficients(self, dt):
        c = self._compiled; L = c["L"]; nf = c["nf"]; c["Q"] = None
        if c["diag"]:
            z = dt*np.array([L[i, i] for i in range(nf)])
            E, P1, P2 = _phi_scalar(z)
            if np.all(np.isreal(z)):
                E, P1, P2 = E.real, P1.real, P2.real
                # exact (Ornstein-Uhlenbeck) noise increment of a linear mode: h sqrt(phi1(2hL))
                c["Q"] = dt*np.sqrt(_phi_scalar(2*z.real)[1])
        else:
            A = np.moveaxis(dt*L, (0, 1), (-2, -1))
            E, P1, P2 = (np.moveaxis(X, (-2, -1), (0, 1)) for X in _phi_matrix(A))
        c.update(E=E, P1=dt*P1, P2=dt*P2, P12=dt*(P1 + P2))
        c.setdefault("Q", None)
        if c["Q"] is None:
            c["Q"] = c["P1"]                       # noise treated as constant over a step
        self._coef_dt = dt

    # ----------------------------------------------------------- right side
    def nonlinear(self, U):
        """Fourier transform of the nonlinear part of the right-hand side, for state U."""
        c = self._compiled; g = self.grid
        u = g.ifft(U)
        vals = [None]*len(c["nodes"])
        if c["lin_nodes"]:
            spec = np.empty((len(c["lin_nodes"]),) + g.kshape, dtype=complex)
            for r, (k, mults) in enumerate(c["lin_nodes"]):
                s = 0
                for j, m in mults:
                    s = s + m*U[j]
                spec[r] = s
            real = g.ifft(spec)
            for r, (k, _) in enumerate(c["lin_nodes"]):
                vals[k] = real[r]
        coords = [np.broadcast_to(x, g.shape) for x in g.coords]
        def evaluate(fun):
            v = fun(*u, *coords, *vals)
            return np.broadcast_to(v, g.shape) if np.ndim(v) < g.dim else v
        for k, mults, parts in c["nl_nodes"]:
            s = 0
            for j, m in mults:
                s = s + m*U[j]
            for m, fun in parts:
                s = s + m*g.fft(evaluate(fun))
            vals[k] = g.ifft(s)
        N = np.zeros_like(U)
        if c["Sk"] is not None:                       # stabilising term, subtracted explicitly
            N -= np.einsum("ij...,j...->i...", c["Sk"], U)
        grp = c["groups"]
        if len(grp) == 1:
            i, m, fun = grp[0]; N[i] += m*g.fft(evaluate(fun))
        elif grp:
            F = g.fft(np.stack([evaluate(fun) for _, _, fun in grp]))
            for r, (i, m, _) in enumerate(grp):
                N[i] += m*F[r]
        return N

    def _noise(self, dt):
        g = self.grid; out = np.zeros_like(self.U)
        for name, (kind, T) in self.noise.items():
            i = self.names.index(name); amp = np.sqrt(2*T/(dt*g.dV))
            if kind == "conserved":
                xi = g.fft(amp*self.rng.standard_normal((g.dim,) + g.shape))
                out[i] = -sum(1j*g.k[d]*xi[d] for d in range(g.dim))
            elif kind == "nonconserved":
                out[i] = g.fft(amp*self.rng.standard_normal(g.shape))
            else:
                raise ValueError("noise kind must be 'conserved' or 'nonconserved'")
        return out

    # ------------------------------------------------------------------- run
    def step(self, dt, n=1):
        """Advance n steps of size dt."""
        if self._compiled is None:
            self.compile()
        if self._coef_dt != dt:
            self._coefficients(dt); self._old = None
        c = self._compiled; E, P1, P2 = c["E"], c["P1"], c["P2"]; g = self.grid
        P12 = c.setdefault("P12", P1 + P2)
        mul = (lambda A, X: A*X) if c["diag"] else (lambda A, X: np.einsum("ij...,j...->i...", A, X))
        U = self.U
        for s in range(n):
            if s % 50 == 0:
                U = g.fft(g.ifft(U))          # keep U the transform of real fields
            N = self.nonlinear(U)
            old = getattr(self, "_old", None)
            # ETD2: e^{hL} U + h phi1 N + h phi2 (N - N_old)  =  E U + (P1+P2) N - P2 N_old
            U = mul(E, U) + (mul(P1, N) if old is None else mul(P12, N) - mul(P2, old))
            if self.noise:
                U = U + mul(c["Q"], self._noise(dt))
            self._old = N
            self.t += dt
        self.U = U
        return self

    def run(self, T, dt, every=None, callback=None, progress=False):
        """
        Integrate for a time T with step dt. If `every` is given, a snapshot of all
        fields is stored in self.snapshots (and callback(self) is called) every
        `every` time units.
        """
        nsteps = int(round(T/dt))
        if every is None:
            self.step(dt, nsteps); return self
        per = max(1, int(round(every/dt)))
        rng = range(0, nsteps, per)
        if progress:
            try:
                from tqdm import tqdm; rng = tqdm(rng)
            except ImportError:
                pass
        for s in rng:
            self.step(dt, min(per, nsteps - s))
            self.snapshots.append((self.t, self.fields))
            if callback is not None:
                callback(self)
        return self

    # --------------------------------------------------------------- analysis
    def dispersion(self, k, about=None, axis=0):
        """
        Growth rates sigma(k) of small perturbations about a uniform state.
        Returns an array (len(k), number of fields) of complex eigenvalues,
        sorted by real part, largest first.

        about : dict of uniform values, e.g. {"u": 4.5, "v": 1.6}; default zero.
        """
        fs = [self.sym[n] for n in self.names]
        about = about or {}
        base = {self.sym[n]: sp.Float(about.get(n, 0)) for n in self.names}
        d = {f: sp.Symbol("d_" + str(f), real=True) for f in fs}
        kg = _KGrid(k, self.grid.dim, axis)
        S = Splitter(kg, list(d.values()), self.csym.values())
        nf = len(fs); J = np.zeros((len(np.atleast_1d(k)), nf, nf), dtype=complex)
        for i, f in enumerate(fs):
            e = variation(self._substituted(self.rhs[f]), fs, d)
            e = drop_constant_derivatives(sp.expand(e.xreplace(base)), list(d.values()))
            lin, nl = S.split(sp.expand(e))
            nl = {ch: ge for ch, ge in nl.items() if ge != 0}
            if nl:
                raise ValueError("about this state, the linearised equation is not uniform: %s" % nl)
            for f2, m in lin.items():
                J[:, i, list(d.values()).index(f2)] += m
        ev = np.linalg.eigvals(J)
        return -np.sort(-ev, axis=-1) if np.isrealobj(ev) else np.take_along_axis(ev, np.argsort(-ev.real, axis=-1), -1)

    def summary(self):
        """Print how each equation was split."""
        if self._compiled is None:
            self.compile()
        c = self._compiled; g = self.grid
        # show defined quantities by name, e.g. u[0] for a Stokes velocity
        rev = {}
        for name, d in self.defs.items():
            comps = list(d) if isinstance(d, sp.MatrixBase) else [d]
            for i, comp in enumerate(comps):
                key = sp.expand(self._substituted(comp))
                if isinstance(key, (Op, Stokes)) or key.is_Function:
                    rev[key] = sp.Symbol(name if len(comps) == 1 else "%s[%d]" % (name, i))
        pretty = lambda e: str(e.xreplace(rev)).replace("Lap(", "lap(").replace("Dx(", "dx(").replace("Dy(", "dy(").replace("Dz(", "dz(")
        for i, n in enumerate(self.names):
            print("dt(%s):" % n)
            for j, m in enumerate(self.names):
                if np.any(c["L"][i, j] != 0):
                    print("   linear (exact):  L(k) acting on %s" % m)
            for (ii, ch, ge) in c["split"]:
                if ii == i:
                    op = " ".join(l[0] for l in ch) or "none"
                    print("   nonlinear:       %s   [outer operator, applied in Fourier space: %s]" % (pretty(ge), op))
        print("linear operator is %s; %d FFT-evaluated operator nodes, %d nonlinear groups"
              % ("diagonal" if c["diag"] else "a matrix for each k", len(c["nodes"]), len(c["groups"])))
