"""Vertical motion, apparent S_y, and the second-order MDM rotation about e_x."""
import sympy as sp

from common import G, edm_omega, must_zero, report, series_eps, tbmt_mdm

g, n, rho = sp.symbols("gamma_s n rho", positive=True)
eta = sp.symbols("eta", real=True)
b2 = 1 - 1 / g**2
bs = sp.sqrt(b2)
magic_G = 1 / (g**2 - 1)

# Reference EDM generator. E_x = - beta_s^2 gamma_s / rho, beta = beta_s e_s.
# EDM: Omega_e = -(eta/2) E_star / gamma, and on the reference
# E_star/gamma is radial. The sign below is fixed by the check.
Ex0 = -(b2 * g) / rho
Om_e = edm_omega(Ex0, 0, 0, 0, 0, bs, g, eta)
report("reference EDM Omega", Om_e)
# Per unit s, dt/ds = 1/beta_s.
wx_e = sp.simplify(Om_e[0] / bs)
report("reference EDM omega_x", wx_e)
must_zero("reference EDM omega_s", Om_e[1])
must_zero("reference EDM omega_y", Om_e[2])
must_zero(
    "reference EDM omega_x = eta beta_s gamma_s / (2 rho)",
    wx_e - eta * bs * g / (2 * rho),
)
# dS/ds = omega cross S. With S along e_s, a positive radial generator
# gives a positive vertical component: e_x cross e_s = e_y.
must_zero(
    "positive eta gives a positive radial generator",
    sp.simplify(wx_e.subs(eta, 1)) - sp.sqrt(g**2 - 1) / (2 * rho),
)

# MDM reference radial generator is zero: already checked in step02.
# EDM signature: a radial generator on the reference orbit.

# --- co-moving spin equations, first order, magic energy ---
# omega_x = -(n-1) y / rho^2
# omega_s = - y' / rho
# omega_y = ((gamma-1)/gamma)^2 (1/rho) (x/rho - delta)     for n = 1
# For general n at magic energy the planar relative rate is
# (2/(gamma rho)) (delta - x/rho), but the co-moving omega_y is a different
# quantity. The vertical angle relative to the velocity is computed below
# from the relative generators, not from omega_y alone.

# Apparent vertical component. Spin parallel to the velocity:
# S_y = n_y, and n_y = y' + O(2). A polarimeter that reads S_y in the
# co-moving frame sees y' even when the spin has not left the velocity.
yp = sp.symbols("y_p")

# Relative vertical angle.
# Work in the frame that follows the velocity. To first order the velocity
# direction in the co-moving frame is (x', 1, y'). A spin that stays along
# the velocity has co-moving components (x', 1, y') after normalisation.
# The EDM-like angle is the component of S perpendicular to the velocity,
# along the direction e_y - y' e_s, i.e. S_y - y' S_s.

# Linearised MDM equations at magic energy, n = 1, S initially along e_s.
# omega_x = 0, omega_s = -y'/rho, omega_y = c_w (x/rho - delta),
# c_w = ((gamma-1)/gamma)^2 / rho.
# dS_x/ds = omega_s S_y - omega_y S_s
# dS_s/ds = omega_y S_x - omega_x S_y
# dS_y/ds = omega_x S_s - omega_s S_x
#
# Start with S = (0, 1, 0). Then to first order
# S_x' = - omega_y, so S_x is first order if omega_y is first order.
# S_y' = - omega_s S_x, which is second order.
# The apparent piece y' is absent because the initial spin is along e_s,
# not along the velocity. If the orbit has y' != 0, the velocity is not
# along e_s, and S_y - y' S_s starts at -y'.

s = sp.symbols("s", real=True)
kx, ky = sp.symbols("k_x k_y", positive=True)
# Model orbit, magic energy, n left symbolic until the n=1 substitution.
# Use the cylindrical case first, where omega_x = 0.
delta, x0, xp0, y0, yp0 = sp.symbols("delta x_0 x_p0 y_0 y_p0")
# Cylindrical: D_x = rho, k_x^2 = (1 + 1/gamma^2)/rho^2.
kx_c = sp.sqrt(1 + 1 / g**2) / rho
xd = rho * delta
x = xd + (x0 - xd) * sp.cos(kx_c * s) + (xp0 / kx_c) * sp.sin(kx_c * s)
xp = sp.diff(x, s)
# n = 1: y'' = 0
y = y0 + yp0 * s
yp_c = yp0

cw = ((g - 1) / g) ** 2 / rho
# At magic energy, omega_y for n=1:
wy = cw * (x / rho - delta)
ws = -yp_c / rho
wx = 0

# First-order spin, initial spin along the velocity:
# n_v(0) = (xp(0), 1, yp(0)) + O(2), xp(0) = xp0, yp(0) = yp0.
# Integrate to first order, then the second-order vertical residual.
# S_s = 1 + O(2).
Sx1 = xp0 - sp.integrate(wy, (s, 0, s))
# At s=0, Sx should equal xp0 so that the spin starts along the velocity
# in the horizontal plane. wy integrated gives the first-order S_x.
# Check Sx1(0) = xp0.
must_zero("initial S_x along the velocity", Sx1.subs(s, 0) - xp0)

# dS_y/ds = - omega_s S_x - d(y')/ds * (following) ...
# Co-moving: dS_y/ds = - omega_s S_x, since omega_x = 0 and S_s = 1.
# omega_s = -y'/rho, so -omega_s S_x = (y'/rho) S_x.
Sy_comoving = yp0 + sp.integrate((yp_c / rho) * Sx1, (s, 0, s))
# Vertical angle relative to the velocity:
# alpha_v = S_y - y'(s) S_s, S_s = 1 to this order.
# y'(s) = yp0 for n=1.
alpha_v = sp.simplify(Sy_comoving - yp_c)
report("n=1 helix-like drift, y' constant: alpha_v", alpha_v)

# If y' is constant, S_x evolves and alpha_v can grow.
# Evaluate the secular part: terms linear in s.
alpha_series = sp.expand(alpha_v)
sec = alpha_series.coeff(s, 1)
report("coefficient of s in alpha_v, n=1, y' constant", sp.simplify(sec))
must_zero(
    "n=1 mean growth rate",
    sp.simplify(sec - 2 * g * xp0 * yp0 / (rho * (g**2 + 1))),
)

# Horizontal angle relative to the velocity, first order:
# alpha_h = S_x - x'(s).
alpha_h = sp.simplify(Sx1 - xp)
report("n=1 alpha_h", alpha_h)
alpha_h_note = (
    2
    / (g**2 + 1)
    * (
        (x0 / rho - delta) * sp.sqrt(g**2 + 1) * sp.sin(kx_c * s)
        + g * xp0 * (1 - sp.cos(kx_c * s))
    )
)
must_zero("n=1 alpha_h matches the note", sp.simplify(alpha_h - alpha_h_note))

print("step03_vertical: checks in this file passed")
