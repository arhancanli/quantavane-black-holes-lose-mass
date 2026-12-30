#!/usr/bin/env python3
"""Numerical and symbolic controls for the paper. Units: mass of the hole = 1, kappa = 1/4.
Floating point, no error bounds: these are controls, no step of the proof uses them.
Every test prints a CHECK line. The last line is RESULT ALL CHECKS PASSED, or the program ends with exit code 1."""
import sys, time
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
FAIL = []
def result(name, ok, text):
    print("CHECK %-28s %s  %s" % (name, "passed" if ok else "FAILED", text), flush=True)
    if not ok: FAIL.append(name)
def x_of_r(r): return r + 2*np.log(r/2 - 1)
def y_of_x(x):
    # r = 2 + y, x = 2 + y + 2 ln(y/2)
    return brentq(lambda ly: 2 + np.exp(ly) + 2*(ly - np.log(2)) - x, -400, 12, xtol=1e-14)
def rhs(x, s, a, lam):
    A, B, Z, y = s; r = 2 + y.real; f = y.real/r; q = np.sqrt(lam)*f/(2*r)
    return [1j*a*A + f/r*B - q*Z, -1j*a*B + f/r*A + q*Z, np.sqrt(lam)*(B - A)/r, f + 0j]
def integrate(l, a, xs, A, B, xe, rs):
    lam = l*(l+1); Z = -np.sqrt(lam)*(A + B)/(1j*a*rs)
    s = solve_ivp(rhs, (xs, xe), np.array([A, B, Z, rs - 2 + 0j]), args=(a, lam), method="DOP853", rtol=1e-9, atol=1e-13)
    return s.y[:, -1]
# ---------------------------------------------------------------- 1. scattering between x1 and r = rho
def tsq(l, a, rho, x1=-30.):
    e = integrate(l, a, x_of_r(rho), 1+0j, 0j, x1, rho)
    return 1/abs(e[0])**2, abs(abs(e[0])**2 - abs(e[1])**2 - 1)/abs(e[0])**2
grid = np.concatenate([np.linspace(0.01, 0.98, 50)])
w = np.full(len(grid), grid[1]-grid[0]); w[0] *= .5; w[-1] *= .5
def lum(rho):
    tot, per, err = 0., [], 0.
    for l in range(4):
        v = []
        for a in grid:
            t, e = tsq(l, a, rho); err = max(err, e); v.append(a*t/np.expm1(8*np.pi*a))
        per.append((2*l+1)*np.dot(w, v)/(2*np.pi))
    return sum(per), per, err
t0 = time.time()
for rho, tol in ((60., 2e-2), (200., 5e-3)):
    L, per, err = lum(rho)
    result("luminosity rho=%g" % rho, abs(L/7.44e-5 - 1) < tol and err < 1e-6,
           "sum l<=3 of (2l+1)/(2 pi) int a |t|^2/(e^(8 pi a)-1) da = %.4e (7.44e-5 expected), by l %s, flux identity error %.1e" % (L, ["%.2e" % p for p in per], err))
# ---------------------------------------------------------------- 2. what falls in through r = rho in Unruh's state (thermal part)
def jost(l, a, r):
    # outgoing solution psi = e^{iax} sum c_n r^-n ; psi'' + (a^2 - f(lam/r^2 + 2/r^3)) psi = 0
    lam = l*(l+1); c = [1.+0j, 1j*lam/(2*a)]
    for n in range(2, 14):
        # powers of 1/r in (f S')' + 2 i a S' - (lam/r^2 + 2/r^3) S = 0: 2 i a n c_n = (n(n-1) - lam) c_{n-1} - 2 (n-1)^2 c_{n-2}
        c.append(((n*(n-1) - lam)*c[n-1] - 2*(n-1)**2*c[n-2])/(2j*a*n))
    return c
def alpha_beta(c, a, r):
    x = x_of_r(r); f = 1 - 2/r
    S = sum(cn*r**-n for n, cn in enumerate(c)); dS = sum(-n*cn*r**(-n-1) for n, cn in enumerate(c))
    psi = np.exp(1j*a*x)*S; dpsi = np.exp(1j*a*x)*(1j*a*S + f*dS)
    # time dependence e^{-iat}: d_u = (d_t - d_x)/2, d_v = (d_t + d_x)/2, phi = psi/r
    dphi = dpsi/r - f*psi/r**2
    return r*(-1j*a*psi/r - dphi)/2, r*(-1j*a*psi/r + dphi)/2
def infall(rho):
    # Gauss points: logarithmic in a below 0.03, where a finite part of F_in lies, linear above
    tot_in = tot_out = 0.; q, wq = np.polynomial.legendre.leggauss(12)
    for l in range(3):
        k0 = np.log(300.)/2; low = 1e-4*np.exp(k0*(q+1)); h = 0.37 + 0.07*l; high = 0.03 + h*(q+1)
        for a, wa in list(zip(low, wq*k0*low)) + list(zip(high, wq*h)):
            rfar = max(1200., 200/a)
            A, B = alpha_beta(jost(l, a, rfar), a, rfar)
            s = integrate(l, a, x_of_r(rfar), A, B, x_of_r(rho), rfar)
            e = integrate(l, a, x_of_r(rho), s[0], s[1], -30., rho)
            k = (2*l+1)*wa/(2*np.pi)*a/np.expm1(8*np.pi*a)/abs(e[0])**2
            tot_in += k*abs(s[1])**2; tot_out += k*abs(s[0])**2
    return tot_in, tot_out
r1 = infall(25.); r2 = infall(100.)
result("infall in Unruh's state", r2[0] < r1[0] and 8 < r1[0]/r2[0] < 24 and abs((r2[1]-r2[0])/7.44e-5 - 1) < 0.05,
       "thermal part F_in/F_out: %.2e at rho=25, %.2e at rho=100 (ratio %.1f, 16 for a law rho^-2); F_out-F_in = %.3e" % (r1[0]/r1[1], r2[0]/r2[1], r1[0]/r2[0], r2[1]-r2[0]))
print("time %.0f s" % (time.time()-t0))
# ---------------------------------------------------------------- 3. thermal kernel used at the horizon
p = lambda q: q/(4*np.pi)/(-np.expm1(-8*np.pi*q)) if abs(q) > 1e-9 else 1/(32*np.pi**2)
g = lambda s, T: np.exp(-s*s/(2*T*T))
def smeared(a, T, eps=0.6):
    # int int g g' e^{-ia(s)} K(s - i0), K = -(1/4 pi)(1/64)/sinh^2(s/8), contour moved to Im s = -eps ; int g(u)g(u-s) du = T sqrt(pi) e^{-s^2/4T^2}
    F = lambda s: (T*np.sqrt(np.pi)*np.exp(-s*s/(4*T*T))*np.exp(-1j*a*s)*(-1/(4*np.pi))/64/np.sinh(s/8)**2)
    return quad(lambda q: F(q-1j*eps).real, -12*T, 12*T, limit=800)[0]
worst = max(abs(smeared(a, 60.)/(2*np.pi*p(-a)*60*np.sqrt(np.pi)) - 1) for a in (0.02, 0.05, 0.1, 0.2))
bad = abs(smeared(0.1, 60.)/(60*np.sqrt(np.pi)*0.5*0.1/np.expm1(4*np.pi*0.1)) - 1)
result("thermal kernel", worst < 3e-2 and bad > 0.3, "relative error %.1e for beta = 8 pi; control with beta = 4 pi: error %.2f (must be large)" % (worst, bad))
# ---------------------------------------------------------------- 4. two-dimensional model: exact flux, delay (1/2 kappa) ln E = 2 ln E
step = lambda q: 0. if q <= 0 else 1. if q >= 1 else q**4*(35 - 84*q + 70*q*q - 20*q**3)
dstep = lambda q: 140*q**3*(1-q)**3 if 0 < q < 1 else 0.
def tu(u, ub): b = step(u-ub)/8; return (b*b + dstep(u-ub)/8)/(12*np.pi)
def Tcal(u, v, ub):
    y = np.exp(y_of_x((v-u)/2)); r = 2+y; f = y/r
    S = ((2/r**2)**2/16 + f*(4/r**3)/8)/(12*np.pi)
    return (tu(u, ub) - S)/(f/2)**2
result("static value", abs(1/(12*np.pi*64) - 4.1447e-4) < 1e-7, "kappa^2/(48 pi) = %.4e" % (1/(768*np.pi)))
def energy(ub, v0=0.):   # largest |T(d_r,d_r)| on v = v0 (later v: smaller, because y grows), rays u >= v0 - 10
    return max(abs(Tcal(u, v0, ub)) for u in np.concatenate([np.linspace(-10, ub+1.2, 400), np.linspace(ub, ub+1, 101)]))
rows = []
for E in (1e4, 1e8, 1e12, 1e16):
    ub = brentq(lambda q: np.log(energy(q)/E), 0., 200., xtol=1e-6); rows.append(ub)
sl = [(rows[i+1]-rows[i])/np.log(1e4) for i in range(3)]
result("delay in two dimensions", max(abs(s-2) for s in sl) < 2e-2,
       "no radiation at all until u_b = %s for E = 1e4, 1e8, 1e12, 1e16; slope d u_b/d ln E = %s (2 expected)" % (["%.2f" % q for q in rows], ["%.4f" % s for s in sl]))
tau = 0.01; b = lambda q: 1.5/tau*(1-q/tau)
sharp = quad(lambda q: (b(q)**2 - 1.5/tau**2)/(12*np.pi), 0, tau)[0]
result("sharp windows are false", abs(sharp*16*np.pi*tau + 1) < 1e-9, "energy sent out in a first moment tau = 0.01: %.4f = -1/(16 pi tau)" % sharp)
# ---------------------------------------------------------------- 5. exact mass identity and the linear part of the R^2 tensor
import sympy as sp
v, r, th, ph, e = sp.symbols("v r theta phi e", positive=True)
X = [v, r, th, ph]
def geometry(A, B):
    G = sp.Matrix([[-A, B, 0, 0], [B, 0, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2*sp.sin(th)**2]]); Gi = G.inv().applyfunc(sp.simplify)
    Gam = [[[sum(Gi[i, m]*(sp.diff(G[m, j], X[k]) + sp.diff(G[m, k], X[j]) - sp.diff(G[j, k], X[m])) for m in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]
    Ric = sp.zeros(4)
    for j in range(4):
        for k in range(j, 4):
            Ric[j, k] = Ric[k, j] = sum(sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k]) + sum(Gam[i][i][m]*Gam[m][j][k] - Gam[i][k][m]*Gam[m][j][i] for m in range(4)) for i in range(4))
    R = sum(Gi[i, j]*Ric[i, j] for i in range(4) for j in range(4))
    return G, Gi, Gam, Ric, R
A = sp.Function("A")(v, r); B = sp.Function("B")(v, r)
G, Gi, Gam, Ric, R = geometry(A, B)
S = (Ric - G*R/2)/(8*sp.pi)
m = r/2*(1 - A/B**2)
Srr = S[1, 1]; Snn = S[0, 0] + A/B*S[0, 1] + (A/(2*B))**2*S[1, 1]
idn = sp.simplify(sp.expand(sp.diff(m, v) - 4*sp.pi*r**2/B*(Snn - (A/(2*B))**2*Srr)))
wrong = sp.simplify(sp.expand(sp.diff(m, v) - 4*sp.pi*r**2/B*(Snn + (A/(2*B))**2*Srr)))
result("mass identity", idn == 0 and wrong != 0, "d_v m = (4 pi r^2/B)[S(n,n) - S(k,k)], exact; control with the wrong sign: not zero")
a1 = sp.Function("a1")(v, r); b1 = sp.Function("b1")(v, r)
A0 = 1 - 2/r; G, Gi, Gam, Ric, R = geometry(A0 + e*a1, 1 + e*b1)
R1 = sp.simplify(sp.diff(R, e).subs(e, 0).doit())
G0, Gi0, Gam0, _, _ = geometry(A0, sp.Integer(1))
# linear part of the tensor of int R^2: 2 nabla_a nabla_b R1 - 2 g_ab box R1 (Ricci flat background); component H_v^r = 2 nabla_v nabla^r R1
low = [sp.diff(R1, X[0], X[k]) - sum(Gam0[i][0][k]*sp.diff(R1, X[i]) for i in range(4)) for k in range(4)]
Hvr = sp.expand(2*sum(Gi0[1, k]*low[k] for k in range(4)))
static = sp.simplify(Hvr.subs({a1: sp.Function("a")(r), b1: sp.Function("b")(r)}).doit())
result("R^2 tensor, linear part", static == 0 and sp.simplify(Hvr) != 0, "H_v^r vanishes for perturbations that do not depend on v, so it is a v-derivative")
print("RESULT ALL CHECKS PASSED" if not FAIL else "FAILED: " + ", ".join(FAIL)); sys.exit(1 if FAIL else 0)
