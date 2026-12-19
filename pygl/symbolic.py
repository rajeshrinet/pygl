"""
Equations written as on paper.

An equation such as

    dt(phi) = lap(a*phi + b*phi**3 - kappa*lap(phi))

is parsed with sympy. Spatial operators (dx, dy, dz, lap, and the Stokes
solution operator) are kept unevaluated. The right-hand side is then split into

* a **linear part**: terms linear in the fields with constant coefficients.
  In Fourier space each is a multiplier, e.g. -k^2 (a + kappa k^2). Together they
  form a matrix L(k) acting on the fields, which the integrator treats exactly;
* a **nonlinear part**: everything else, evaluated pseudo-spectrally. Linear
  operators that act on a nonlinear term from outside, like the lap in lap(phi**3),
  are pulled out and applied in Fourier space, so each such group costs one FFT.
"""
import numpy as np
import sympy as sp


# ---------------------------------------------------------------------------
# unevaluated linear operators
# ---------------------------------------------------------------------------
class Op(sp.Function):
    """Base class of linear spatial operators."""
    nargs = 1
    @classmethod
    def eval(cls, arg):
        if arg == 0:
            return sp.S.Zero


class Dx(Op): name = "dx"
class Dy(Op): name = "dy"
class Dz(Op): name = "dz"
class Lap(Op): name = "lap"


class Stokes(sp.Function):
    """Component i of the velocity solving  eta lap u - mu u - grad p + f = 0,  div u = 0.
    Arguments: (i, f_x, f_y[, f_z], eta, mu)."""
    @classmethod
    def eval(cls, *args):
        if all(f == 0 for f in args[1:-2]):
            return sp.S.Zero


DERIVS = (Dx, Dy, Dz)


def namespace(dim):
    """Functions available inside equation strings."""
    D = DERIVS[:dim]

    def _vec(v):
        return list(v) if isinstance(v, (list, tuple, sp.MatrixBase)) else None

    def grad(e):
        return sp.Matrix([d(e) for d in D])

    def div(v):
        v = _vec(v)
        if v is None or len(v) != dim:
            raise ValueError("div() needs a vector with %d components" % dim)
        return sum(d(c) for d, c in zip(D, v))

    def dot(a, b):
        return sum(x*y for x, y in zip(_vec(a), _vec(b)))

    def grad2(e):
        return sum(d(e)**2 for d in D)

    def adv(u, e):
        """u . grad e"""
        return sum(c*d(e) for c, d in zip(_vec(u), D))

    def stokes(f, eta=1, mu=0):
        f = _vec(f)
        if f is None or len(f) != dim:
            raise ValueError("stokes() needs a force vector with %d components" % dim)
        return sp.Matrix([Stokes(i, *f, eta, mu) for i in range(dim)])

    def vec(*c):
        return sp.Matrix(c)

    def curl(v):
        v = _vec(v)
        if dim != 2:
            raise ValueError("curl() of a vector is implemented in 2D (gives the scalar vorticity)")
        return Dx(v[1]) - Dy(v[0])

    ns = dict(lap=Lap, grad=grad, div=div, dot=dot, grad2=grad2, adv=adv, stokes=stokes, vec=vec, curl=curl,
              bilap=lambda e: Lap(Lap(e)),
              sqrt=sp.sqrt, exp=sp.exp, log=sp.log, sin=sp.sin, cos=sp.cos, tan=sp.tan, tanh=sp.tanh,
              Abs=sp.Abs, pi=sp.pi, I=sp.I)
    for d, n in zip(D, ("dx", "dy", "dz")):
        ns[n] = d
    return ns


def parse(text, ns):
    """Parse an expression string with the given namespace; unknown names are an error."""
    from sympy.parsing.sympy_parser import parse_expr, standard_transformations
    expr = parse_expr(text, local_dict=dict(ns), transformations=standard_transformations, evaluate=True)
    known = {v for v in ns.values() if isinstance(v, sp.Symbol)}
    if isinstance(expr, sp.MatrixBase):
        free = set().union(*[e.free_symbols for e in expr])
    else:
        free = expr.free_symbols
    unknown = free - known
    if unknown:
        raise NameError("unknown name(s) in %r: %s" % (text, ", ".join(sorted(map(str, unknown)))))
    return expr


# ---------------------------------------------------------------------------
# splitting into linear and nonlinear parts
# ---------------------------------------------------------------------------
class Splitter:
    """
    Splits an expression into
      lin : {field symbol: Fourier multiplier}             (sum_f M_f(k) U_f(k))
      nl  : {chain: real-space expression}                 (M_chain(k) FFT[g])
    A chain is a tuple of operator labels whose multipliers multiply.
    """

    def __init__(self, grid, fields, coords):
        self.g, self.fields, self.coords = grid, set(fields), set(coords)
        self._mult = {}

    # Fourier multiplier of one operator label
    def multiplier(self, label):
        if label in self._mult:
            return self._mult[label]
        g = self.g
        if label[0] in ("dx", "dy", "dz"):
            m = 1j*g.k["xyz".index(label[0][1])]*np.ones(g.kshape)
        elif label[0] == "lap":
            m = -g.k2
        elif label[0] == "stokes":
            _, i, j, eta, mu = label
            k2 = g.k2; zero = k2 == 0
            proj = (i == j) - np.where(zero, 0, g.k[i]*g.k[j]/np.where(zero, 1, k2))
            m = np.where(zero, 0, proj/np.where(zero, 1, eta*k2 + mu))
        else:
            raise KeyError(label)
        self._mult[label] = m
        return m

    def chain_multiplier(self, chain):
        m = 1.
        for label in chain:
            m = m*self.multiplier(label)
        return m

    def has_field(self, e):
        return bool(e.free_symbols & self.fields)

    def is_constant(self, e):
        return not (e.free_symbols & (self.fields | self.coords)) and not e.has(Op, Stokes)

    def split(self, e):
        lin, nl = {}, {}

        def add_lin(d, c=1):
            for f, m in d.items():
                lin[f] = lin.get(f, 0) + c*m

        def add_nl(d, c=1):
            for ch, gexpr in d.items():
                nl[ch] = nl.get(ch, 0) + c*gexpr

        if e == 0:
            return lin, nl
        if e.is_Add:
            for t in e.args:
                l, n = self.split(t); add_lin(l); add_nl(n)
            return lin, nl
        if e in self.fields:
            return {e: 1}, {}
        if self.is_constant(e):
            return {}, {(): e}
        if e.is_Mul:
            const = [a for a in e.args if self.is_constant(a)]
            rest = [a for a in e.args if not self.is_constant(a)]
            c = sp.Mul(*const)
            if len(rest) == 1:
                l, n = self.split(rest[0])
                cc = complex(c) if c.is_number else None
                if cc is None:
                    return {}, {(): e}
                cc = cc.real if cc.imag == 0 else cc
                add_lin(l, cc); add_nl(n, c)
                return lin, nl
            return {}, {(): e}
        if isinstance(e, Op):
            label = (e.name,)
            l, n = self.split(e.args[0])
            m = self.multiplier(label)
            add_lin({f: m*v for f, v in l.items()})
            add_nl({(label,) + ch: g for ch, g in n.items()})
            return lin, nl
        if isinstance(e, Stokes):
            i, comps, eta, mu = int(e.args[0]), e.args[1:-2], float(e.args[-2]), float(e.args[-1])
            for j, fj in enumerate(comps):
                label = ("stokes", i, j, eta, mu)
                l, n = self.split(fj)
                m = self.multiplier(label)
                add_lin({f: m*v for f, v in l.items()})
                add_nl({(label,) + ch: g for ch, g in n.items()})
            return lin, nl
        return {}, {(): e}


# ---------------------------------------------------------------------------
# first-order variation, for linear stability about a uniform state
# ---------------------------------------------------------------------------
def variation(e, fields, deltas):
    """First-order change of e when each field f -> f + delta_f (symbolic)."""
    if e in fields:
        return deltas[e]
    if not (e.free_symbols & set(fields)):
        return sp.S.Zero
    if e.is_Add:
        return sp.Add(*[variation(a, fields, deltas) for a in e.args])
    if e.is_Mul:
        out = 0
        for i, a in enumerate(e.args):
            out += sp.Mul(*(e.args[:i] + (variation(a, fields, deltas),) + e.args[i+1:]))
        return out
    if e.is_Pow:
        b, p = e.args
        if p.free_symbols & set(fields):
            raise NotImplementedError("field in an exponent")
        return p*b**(p - 1)*variation(b, fields, deltas)
    if isinstance(e, Op):
        return type(e)(variation(e.args[0], fields, deltas))
    if isinstance(e, Stokes):
        a = e.args
        return Stokes(a[0], *[variation(f, fields, deltas) for f in a[1:-2]], a[-2], a[-1])
    if isinstance(e, sp.Function) and len(e.args) == 1:
        x = sp.Dummy()
        return sp.diff(type(e)(x), x).subs(x, e.args[0])*variation(e.args[0], fields, deltas)
    raise NotImplementedError("cannot linearise %s" % e)


def drop_constant_derivatives(e, fields):
    """After substituting a uniform state, derivatives of constants vanish."""
    def rule(x):
        if isinstance(x, Op) and not (x.args[0].free_symbols & set(fields)):
            return sp.S.Zero
        return x
    return e.replace(lambda x: isinstance(x, Op), rule)
