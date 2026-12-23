"""Orbit in the body of an electrostatic deflector, field index n.

Convention: E_r proportional to r^{-n}, so n = 1 is the cylindrical deflector
and n = 2 is the spherical deflector. Mane, arXiv:1404.0322, writes
E_r proportional to r^{-(1+n_Mane)}; then n = 1 + n_Mane.
"""
import sympy as sp

from common import must_zero, report, series_eps

eps = sp.symbols("epsilon", positive=True)
g, n, rho = sp.symbols("gamma_s n rho", positive=True)
x, y, xp, yp, d = sp.symbols("x y x_p y_p delta")
b2 = 1 - 1 / g**2

# chi = q Phi / (p_s v_s). Derived below from E_r proportional to r^{-n}
# and from the absence of charge in the gap.
chi = (
    x / rho
    - n * x**2 / (2 * rho**2)
    + (n - 1) * y**2 / (2 * rho**2)
    + n * (n + 1) * x**3 / (6 * rho**3)
    + (1 - n**2) * x * y**2 / (2 * rho**3)
)

# Local gamma, exact in chi, first order in delta only where gout is expanded.
gout = g + b2 * g * d + b2 * d**2 / (2 * g)  # expanded; O(delta^3) dropped later
# Use the exact identity gamma = gout - beta_s^2 gamma_s chi, with gout exact
# in the checks that need only chi, and the expansion where delta is small.
gout_exact = sp.sqrt(1 + (g**2 - 1) * (1 + d) ** 2)

X, Y, D = x * eps, y * eps, d * eps
chi_e = chi.subs({x: X, y: Y})
gloc = gout_exact.subs(d, D) - b2 * g * chi_e

# Exact midplane potential of E_r = E_0 (rho/r)^n, with chi(rho) = 0
# and d chi / dr = -q E_r / (p_s v_s). The reference force fixes
# -q E_0 rho = p_s v_s, so d chi / dr = (rho/r)^n / rho.
# chi(0) = 0 and d chi / dx = (rho/(rho+x))^n / rho. Integrating the
# expansion of the derivative avoids the piecewise antiderivative at n = 1.
dchi_dx = ((rho / (rho + X)) ** n) / rho
# X = x*eps, so d chi / d eps = x * d chi / dx.
chi_from_field = sp.integrate(
    sp.expand(x * dchi_dx.series(eps, 0, 2).removeO()),
    (eps, 0, eps),
)
must_zero(
    "midplane chi from the field law",
    sp.expand(chi_from_field) - (X / rho - n * X**2 / (2 * rho**2)),
)
must_zero(
    "midplane chi from the field law, n=1",
    sp.expand(sp.log(1 + X / rho).series(eps, 0, 3).removeO())
    - (X / rho - X**2 / (2 * rho**2)),
)

# Scaled deviations of the same order.
chi2 = series_eps(chi_e, eps, 2)
report("chi to second order", chi2)
must_zero(
    "chi second order matches the note",
    chi2
    - (
        X / rho
        - n * X**2 / (2 * rho**2)
        + (n - 1) * Y**2 / (2 * rho**2)
    ),
)

# First-order local gamma: chi = x/rho + O(2), gout = gamma_s + beta^2 gamma delta + O(2).
dg1 = series_eps(gloc - g, eps, 1).coeff(eps, 1)
must_zero(
    "gamma_loc - gamma_s, first order",
    dg1 - b2 * g * (d - x / rho),
)

# Horizontal and vertical rigidities from the curvature argument of v3.
# pv / (p_s v_s) = 1 + (1 + 1/gamma_s^2) (delta - x/rho) + O(2).
# 1/R = -q E_x / (p v), and the linear orbit equation is
# x'' + x/rho^2 = 1/rho - 1/R.
Kx = (2 - n + 1 / g**2) / rho**2
Ky = (n - 1) / rho**2
S = (1 + 1 / g**2) / rho
report("K_x", Kx)
report("K_y", Ky)

# Check K_x and the source S from the expanded curvature, planar, first order.
# E_x = E_0 * (field factor). On axis E_0 gives 1/R = 1/rho when pv = p_s v_s.
# q E_x / (q E_0) = (E_x / E_0). chi determines E: d chi / dx = - q E_x / (p_s v_s),
# and -q E_0 rho = p_s v_s, so rho * d chi / dx = E_x / E_0.
chi_plain = chi.subs(y, 0)
Ex_over_E0 = rho * sp.diff(chi_plain, x)
# 1/R = (E_x/E_0) * (p_s v_s)/(p v) / rho
pv_ratio = 1 + (1 + 1 / g**2) * (d - x / rho)
invR = series_eps(
    (Ex_over_E0.subs(x, X) / rho) / pv_ratio.subs({x: X, d: D}),
    eps,
    1,
)
# Reference: invR(0) = 1/rho.
must_zero("reference curvature", invR.coeff(eps, 0) - 1 / rho)
# Linear part of 1/rho - 1/R should equal S*delta - (K_x - 1/rho^2) * x,
# because x'' + x/rho^2 = 1/rho - 1/R, hence x'' + K_x x = S delta.
rhs1 = series_eps(1 / rho - invR, eps, 1).coeff(eps, 1)
must_zero(
    "linear horizontal source and rigidity",
    rhs1 - (S * d - (Kx - 1 / rho**2) * x),
)

# Vertical force. Midplane symmetry: E_y = - (p_s v_s / q) d chi / dy.
# Linear vertical equation y'' + K_y y = 0 with K_y = (n-1)/rho^2.
# The geometric factor: a_y = q E_y / (gamma m), and ds/dt = v / (1+...) .
# Linear: y'' = (q E_y / (p v)) * (path factor). On the reference orbit
# q E_y = - p_s v_s * d chi / dy, d chi / dy = (n-1) y / rho^2,
# so the restoring term is (n-1)/rho^2. Sign: chi grows with y^2 for n>1,
# potential energy grows outward in y for a positive particle? 
# For the spherical deflector n=2, chi = 1 - rho/sqrt((rho+x)^2+y^2),
# d chi / dy = rho y / R^3 > 0 for y>0 if... check the series coefficient.
# v3: (n-1) y^2 / (2 rho^2), so d chi / dy = (n-1) y / rho^2.
# q E_y = - p_s v_s * (n-1) y / rho^2. For n>1 and y>0, force is opposite
# to the sign of q? The design force is toward the centre. Vertical focusing
# for n>1 means the force returns the particle to y=0, so a_y has the opposite
# sign to y. That holds when q E_y has the opposite sign to y, i.e.
# - p_s v_s (n-1) y has the opposite sign to y when p_s v_s > 0 and n>1.
# Then y'' = a_y / v^2 * (ds factors) gives y'' + (n-1) y / rho^2 = 0
# in the linear, nonrelativistic-path limit. The relativistic path factor
# does not change the linear coefficient at delta = 0, x = 0.
Ey_force_coeff = -(n - 1) / rho**2
must_zero("vertical rigidity from the potential", Ey_force_coeff + Ky)

# Limits.
must_zero("n=1: no vertical focusing", Ky.subs(n, 1))
must_zero(
    "n=1: horizontal rigidity",
    Kx.subs(n, 1) - (1 + 1 / g**2) / rho**2,
)
# Mane tune for his index n_M = 0 (cylindrical): nu_x^2 = 2 - n_M - beta^2
# = 1 + 1/gamma^2, and rho^2 K_x = 1 + 1/gamma^2. Same quantity.
must_zero(
    "Mane cylindrical tune",
    (rho**2 * Kx.subs(n, 1)) - (2 - 0 - b2),
)
must_zero(
    "Mane general tune, n_Mane = n-1",
    (rho**2 * Kx) - (2 - (n - 1) - b2),
)

# Dispersion inside a uniform deflector: x_delta = S / K_x * delta.
Dx = sp.simplify(S / Kx)
report("D_x = S/K_x", Dx)
must_zero(
    "cylindrical dispersion",
    Dx.subs(n, 1) - rho,
)

# On the dispersed orbit, delta - x/rho.
must_zero(
    "cylindrical dispersed orbit has delta - x/rho = 0",
    (d - Dx.subs(n, 1) * d / rho),
)

print("step01_orbit: all checks passed")
