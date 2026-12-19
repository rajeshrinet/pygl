"""
Tests for pygl.Grid and pygl.Model against known results. Run with:  pytest tests
Each test takes a few seconds at most.
"""
import numpy as np
import pytest
import pygl


def modelB(g, **p):
    m = pygl.Model(g, "phi", dict(dict(a=-.25, b=.25, kappa=1.), **p))
    m.equation("dt(phi) = lap(a*phi + b*phi**3 - kappa*lap(phi))")
    return m


def test_split_model_B():
    m = modelB(pygl.Grid(32)).compile()
    c = m._compiled
    assert c["diag"] and len(c["groups"]) == 1 and len(c["nodes"]) == 0
    k2 = m.grid.k2
    assert np.allclose(c["L"][0, 0], -k2*(-.25 + k2))


def test_dispersion_model_B():
    k = np.linspace(0, 1, 11)
    s = modelB(pygl.Grid(32)).dispersion(k, about=dict(phi=.3))[:, 0].real
    assert np.allclose(s, -k*k*(-.25 + 3*.25*.09 + k*k))


def test_mass_conservation_and_convergence():
    g = pygl.Grid(64, L=32); n0 = .1*np.random.default_rng(0).standard_normal(g.shape)
    out = {}
    for dt in (.02, .2):
        m = modelB(g); m.set(phi=n0); m.run(100, dt); out[dt] = m["phi"]
        assert abs(m["phi"].mean() - n0.mean()) < 1e-13
    assert np.abs(out[.2] - out[.02]).max() < 1e-3


def test_swift_hohenberg_amplitude():
    g = pygl.Grid(64, L=8*np.pi, dim=1)
    m = pygl.Model(g, "u", dict(r=.05))
    m.equation("dt(u) = r*u - u - 2*lap(u) - lap(lap(u)) - u**3")
    m.set(u=.05*np.cos(g.x)); m.run(600, .2)
    A = 2*abs(np.fft.rfft(m["u"])[4])/64
    assert abs(A - np.sqrt(4*.05/3)) < 1e-3


def test_coupled_linear_part_brusselator():
    a, Du, Dv = 4.5, 2.8, 22.4; b = 1.1*(1 + a*np.sqrt(Du/Dv))**2; kc = np.sqrt(a/np.sqrt(Du*Dv))
    g = pygl.Grid(64, L=10*2*np.pi/kc, dim=1)
    m = pygl.Model(g, "u v", dict(a=a, b=b, Du=Du, Dv=Dv))
    m.equation("dt(u) = a - (b+1)*u + u**2*v + Du*lap(u)")
    m.equation("dt(v) = b*u - u**2*v + Dv*lap(v)")
    J = np.array([[b - 1 - Du*kc**2, a*a], [-b, -a*a - Dv*kc**2]])
    s = m.dispersion([kc], about=dict(u=a, v=b/a))[0, 0]
    assert abs(s - np.max(np.linalg.eigvals(J).real)) < 1e-10
    assert not m.compile()._compiled["diag"]
    m.set(u=a + 1e-6*np.cos(kc*g.x), v=b/a); A = []
    for i in range(30):
        m.run(1, .02); A.append(np.abs(m["u"] - a).max())
    grow = np.polyfit(np.arange(30)[10:], np.log(A[10:]), 1)[0]
    assert abs(grow - s.real) < 2e-3


def test_exact_linear_step_nonreciprocal():
    g = pygl.Grid(64, L=32, dim=1); k = 2*np.pi*3/32
    m = pygl.Model(g, "phi psi", dict(alpha=.8))
    m.equation("dt(phi) = lap(-phi + alpha*psi - lap(phi))")
    m.equation("dt(psi) = lap(-alpha*phi + 0.1*psi)")
    m.set(phi=1e-9*np.cos(k*g.x), psi=0); m.run(10, .5)
    J = -k*k*np.array([[-1 + k*k, .8], [-.8, .1]])
    from scipy.linalg import expm
    exact = 1e-9*expm(10*J)[0, 0]
    assert abs(2*np.fft.rfft(m["phi"])[3].real/64 - exact) < 1e-6*abs(exact)


def test_stokes_and_nematic_bend_instability():
    g = pygl.Grid(64, L=64)
    m = pygl.Model(g, "q1 q2", dict(K=4., A=1., zeta=.1, eta=1., lam=.5, Gam=1., mu=0.))
    m.define("u", "stokes(vec(-zeta*(dx(q1) + dy(q2)), -zeta*(dx(q2) - dy(q1))), eta, mu)")
    m.define("w", "dx(u[1]) - dy(u[0])")
    m.equation("dt(q1) = -adv(u, q1) - w*q2 + lam*dx(u[0]) + Gam*(K*lap(q1) + A*(1 - 4*(q1**2 + q2**2))*q1)")
    m.equation("dt(q2) = -adv(u, q2) + w*q1 + lam*(dx(u[1]) + dy(u[0]))/2 + Gam*(K*lap(q2) + A*(1 - 4*(q1**2 + q2**2))*q2)")
    k = 2*np.pi/64
    bend = m.dispersion([k], about=dict(q1=.5), axis=0)[0, 0].real
    splay = m.dispersion([k], about=dict(q1=.5), axis=1)[0, 0].real
    assert abs(bend - (.1*1.5/2 - 4*k*k)) < 1e-12
    assert abs(splay - (.1*(.5 - 1)/2 - 4*k*k)) < 1e-12


def test_conserved_noise_structure_factor():
    g = pygl.Grid(32, L=32); T = .1
    m = pygl.Model(g, "phi", dict(a=1., kappa=1.), noise=dict(phi=("conserved", T)), seed=2)
    m.equation("dt(phi) = lap(a*phi - kappa*lap(phi))"); m.set(phi=0); m.run(50, .5)
    S = np.mean([np.abs(m.run(2, .5).U[0])**2 for _ in range(300)], 0)*g.dV/np.prod(g.shape)
    sel = np.abs(g.kmod - 1) < .1
    assert abs(S[sel].mean()/(T/2) - 1) < .1


def test_three_dimensions():
    g = pygl.Grid(16, L=16, dim=3)
    m = modelB(g); m.set(phi=.1*np.random.default_rng(1).standard_normal(g.shape)); m.run(20, .5)
    assert np.isfinite(m["phi"]).all()


def test_unknown_names_are_errors():
    m = pygl.Model(pygl.Grid(16), "phi", dict(a=1.))
    with pytest.raises(NameError):
        m.equation("dt(phi) = lap(a*phi + c*phi**3)")
    with pytest.raises(ValueError):
        m.equation("dt(psi) = lap(phi)")


def test_fixed_cython_modules():
    N, h = 64, 2*np.pi/64; x = np.arange(N)*h
    D = pygl.dms.FD(N, 5, h).diffmat(2)
    assert np.abs(D @ np.sin(x) + np.sin(x)).max() < 1e-5
    for dim in (2, 3):
        n = 16; st = pygl.solvers.Stokes(1., {"dim": dim, "Nx": n, "Ny": n, "Nz": n}, mu=.1)
        f = [np.fft.fftn(a) for a in np.random.default_rng(0).standard_normal((dim,) + (n,)*dim)]
        st.solve(f)
        k = 2*np.pi*np.fft.fftfreq(n); k[n//2] = 0; K = np.meshgrid(*([k]*dim), indexing="ij")[::-1]
        vs = [st.vx, st.vy] + ([st.vz] if dim == 3 else [])
        div = np.fft.ifftn(sum(1j*K[i]*np.fft.fftn(vs[i]) for i in range(dim))).real
        assert np.abs(div).max() < 1e-12
    assert pygl.utils.structureFactor(np.random.rand(16), 1).shape == (16,)


def test_stabilize_changes_scheme_not_equation():
    g = pygl.Grid(64, L=32); n0 = .1*np.random.default_rng(0).standard_normal(g.shape)
    out = []
    for stab in (False, True):
        m = modelB(g)
        if stab:
            m.stabilize("phi", "2*lap(phi)")
        m.set(phi=n0); m.run(100, .02); out.append(m["phi"])
    assert np.abs(out[0] - out[1]).max() < 1e-4


def test_analysis_single_mode():
    from scipy.special import j0
    g = pygl.Grid(128, L=128.); k0 = 2*np.pi*8/128
    u = np.cos(k0*g.x)*np.ones(g.shape)
    k, S = pygl.analysis.structure_factor(u, g)
    assert abs(k[np.argmax(S)] - k0) < 1e-12
    assert abs(pygl.analysis.length_scale(u, g) - 2*np.pi/k0) < 1e-9
    r, C = pygl.analysis.correlation(u, g)
    sel = r < 20                                   # shell average of cos(k0 x) over angles is J0(k0 r)
    assert np.abs(C[sel] - j0(k0*r[sel])).max() < .08     # few lattice points in the smallest shells
    assert abs(pygl.analysis.first_zero(r, C) - 2.405/k0) < .3


def test_structure_factor_sum_rule():
    g = pygl.Grid(64, L=32.); u = np.random.default_rng(0).standard_normal(g.shape)
    S = pygl.analysis.structure_factor(u, g, radial=False)*pygl.analysis._rfft_weights(g)
    # Parseval: (1/V) sum_k S(k) = <du^2> / dV ... in continuum units: sum S / V = variance
    assert abs(S.sum()/np.prod(g.L) - u.var()) < 1e-10


def test_legacy_shell_averages():
    """utils.avgStructFunc / avgCorrFunc agree with a single-mode field."""
    from scipy.special import j0
    N = 128; g = pygl.Grid(N); k0 = 2*np.pi*10/N
    u = np.cos(k0*g.x)*np.ones(g.shape) + np.cos(k0*g.y)
    S = pygl.utils.structureFactor(u, 2)
    s, k = pygl.utils.avgStructFunc(S, 60, 2)
    assert abs(k[np.nanargmax(s)] - k0) < 0.02
    C = np.real(np.fft.ifftn(np.fft.ifftshift(S)))
    c, r = pygl.utils.avgCorrFunc(C, 60, 2)
    assert np.nanmax(np.abs(c[:8]/C.flat[0] - j0(k0*r[:8]))) < 0.08
