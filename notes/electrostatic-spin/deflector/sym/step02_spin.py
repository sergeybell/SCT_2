"""Spin generators in the body of an electrostatic deflector.

The co-moving frame (e_x, e_s, e_y) rotates at 1/rho per unit s.
Generators omega are defined by dS/ds = omega x S.
"""
import sympy as sp

from common import G, edm_omega, must_zero, report, series_eps, tbmt_mdm

eps = sp.symbols("epsilon", positive=True)
g, n, rho = sp.symbols("gamma_s n rho", positive=True)
x, y, xp, yp, d = sp.symbols("x y x_p y_p delta")
b2 = 1 - 1 / g**2
bs = sp.sqrt(b2)

chi = (
    x / rho
    - n * x**2 / (2 * rho**2)
    + (n - 1) * y**2 / (2 * rho**2)
    + n * (n + 1) * x**3 / (6 * rho**3)
    + (1 - n**2) * x * y**2 / (2 * rho**3)
)

# q E_i = - p_s v_s * d chi / d x_i, and p_s v_s = beta_s^2 gamma_s (m = 1, c = 1).
# T-BMT needs (q/m) E. With m = 1 this is q E.
pref = b2 * g  # p_s v_s


def fields(xx, yy):
    Ex = -pref * sp.diff(chi, x).subs({x: xx, y: yy})
    Ey = -pref * sp.diff(chi, y).subs({x: xx, y: yy})
    return Ex, Ey


def kinematics(xx, yy, xpv, ypv, dd):
    gout = sp.sqrt(1 + (g**2 - 1) * (1 + dd) ** 2)
    chi_loc = chi.subs({x: xx, y: yy})
    gam = gout - b2 * g * chi_loc
    v = sp.sqrt(1 - 1 / gam**2)
    hs = 1 + xx / rho
    norm = sp.sqrt(hs**2 + xpv**2 + ypv**2)
    bx = v * xpv / norm
    bss = v * hs / norm
    by = v * ypv / norm
    dtds = norm / v
    return gam, bx, by, bss, dtds, norm


def generators(xx, yy, xpv, ypv, dd, eta=0):
    gam, bx, by, bss, dtds, norm = kinematics(xx, yy, xpv, ypv, dd)
    Ex, Ey = fields(xx, yy)
    Om = tbmt_mdm(Ex, Ey, 0, bx, by, bss, gam)
    if eta != 0:
        Om = Om + edm_omega(Ex, Ey, 0, bx, by, bss, gam, eta)
    # Om = (Omega_x, Omega_s, Omega_y).
    # (Omega_y - frame) * dt/ds = Omega_y * dt/ds - 1/rho.
    wx = Om[0] * dtds
    ws = Om[1] * dtds
    wy = Om[2] * dtds - 1 / rho
    return wx, ws, wy, gam, bx, by, bss, norm


# --- reference particle ---
wx0, ws0, wy0, gam0, *_ = generators(0, 0, 0, 0, 0)
must_zero("reference omega_x", sp.simplify(wx0))
must_zero("reference omega_s", sp.simplify(ws0))
nuE = G * g - (G + 1) / g
must_zero("reference omega_y = nu_E / rho", sp.simplify(wy0) - nuE / rho)

# Magic energy: nu_E = 0.
magic = sp.sqrt(1 + 1 / G)
must_zero("nu_E at magic gamma", nuE.subs(g, magic))
must_zero(
    "magic gamma identity G = 1/(gamma^2-1)",
    (G - 1 / (magic**2 - 1)),
)

# --- first order, general n ---
X, Y, XP, YP, D = x * eps, y * eps, xp * eps, yp * eps, d * eps
wx, ws, wy, gam, bx, by, bss, norm = generators(X, Y, XP, YP, D)

wx1 = series_eps(wx, eps, 1)
ws1 = series_eps(ws, eps, 1)
wy1 = series_eps(wy, eps, 1)
report("omega_x order 0", sp.simplify(wx1.coeff(eps, 0)))
report("omega_x order 1", sp.simplify(wx1.coeff(eps, 1)))
report("omega_s order 1", sp.simplify(ws1.coeff(eps, 1)))
report("omega_y order 1", sp.simplify(wy1.coeff(eps, 1)))

# n = 1: E_y = 0, so beta x E has no radial component, omega_x = 0 exactly.
wx_cyl = generators(X, Y, XP, YP, D)[0].subs(n, 1)
must_zero("n=1: omega_x vanishes identically (sampled expansion)", series_eps(wx_cyl, eps, 3))

# For general n the first-order radial generator comes from E_y.
# E_y = -pref * (n-1) y / rho^2 + O(2).
# beta ~ (0, 0, beta_s) at this order, (beta x E)_x = beta_y E_s - beta_s E_y = - beta_s E_y.
# Omega_x = (q/m) kappa (beta x E)_x, kappa = G + 1/(gamma+1).
kap = G + 1 / (g + 1)
Ey1 = -pref * (n - 1) * Y / rho**2
# dt/ds = 1/v_s + O(1) = 1/beta_s at reference (c=1).
# (beta x E)_x = beta_s E_y, E_y = -pref (n-1) y / rho^2, dt/ds = 1/beta_s.
must_zero(
    "omega_x order 1 coefficient",
    sp.simplify(wx1.coeff(eps, 1) + kap * pref * (n - 1) * y / rho**2),
)
must_zero(
    "magic: omega_x = -(n-1) y / rho^2",
    sp.simplify(
        wx1.coeff(eps, 1).subs(g, magic) + (n - 1) * y / rho**2
    ),
)

# omega_s order 1: only the vertical slope, independent of n at this order?
# On the reference, E is radial, (beta x E)_s = beta_x E_y - beta_y E_x.
# beta_y ~ beta_s y', E_x ~ E_0, E_y is first order in y not y'.
# So omega_s order 1 depends on y' and E_x(reference), not on n.
ws_ref_coeff = sp.simplify(ws1.coeff(eps, 1).coeff(yp))
report("d omega_s / d y' at first order", ws_ref_coeff)
must_zero(
    "omega_s first order independent of n",
    sp.diff(ws1.coeff(eps, 1), n),
)
must_zero(
    "omega_s first order is proportional to y'",
    ws1.coeff(eps, 1) - ws_ref_coeff * yp,
)

# Magic energy: kappa * beta_s^2 * gamma_s = 1, and omega_s = -y'/rho + O(2).
must_zero(
    "n arbitrary, magic: omega_s = -y'/rho",
    sp.simplify(ws1.coeff(eps, 1).subs(g, magic) + yp / rho),
)

# omega_y first order: planar result should survive, y and y' should drop out
# at first order because E_y and beta_y are odd in the vertical variables
# and the reference has y = y' = 0. First order in y, y' would be odd.
must_zero("omega_y first order has no y", sp.diff(sp.expand(wy1.coeff(eps, 1)), y))
must_zero("omega_y first order has no y'", sp.diff(sp.expand(wy1.coeff(eps, 1)), yp))

# Planar first-order omega_y, compared with the cylindrical formula of the long note.
wy_planar_1 = sp.simplify(wy1.coeff(eps, 1).subs({y: 0, yp: 0}))
report("planar omega_y order 1", wy_planar_1)
# Expected from the long note, derived there for n=1:
# omega_y = nu_E/rho + ((gamma-1)/gamma)^2 * (1/rho) * (x/rho - delta) + O(2)
# Check whether the same holds for general n. n enters gamma only at second order,
# so the first-order planar generator should not depend on n.
# The co-moving generator depends on the local field, hence on n.
# The cylindrical formula of the long note is the n = 1 case.
wy_pred_cyl = ((g - 1) / g) ** 2 * (1 / rho) * (x / rho - d)
must_zero(
    "n=1 planar omega_y order 1 matches the cylindrical formula",
    sp.simplify(wy_planar_1.subs(n, 1) - wy_pred_cyl),
)
report("planar omega_y order 1, general n", wy_planar_1)

# Planar identity. In the midplane E_y = E_s = 0 for every n, so beta x E
# is vertical. Then Omega_m,y / Omega_v,y = kappa(gamma) * gamma * beta^2,
# and the angle psi of the spin relative to the velocity obeys
# d psi = nu_E(gamma) d Theta_v, exactly.
gam_s, Er, bth, br = sp.symbols("gamma E_r beta_theta beta_r", real=True)
beta2 = br**2 + bth**2
# Use beta^2 = 1 - 1/gamma^2 and a radial field. The ratio does not depend
# on the slope: both rates are proportional to (beta x E)_y.
kap_g = G + 1 / (gam_s + 1)
# (beta x E)_y = - beta_theta E_r   in the frame (e_x, e_s, e_y), for beta_r free
# the vertical part of beta x E is beta_r*0 - beta_theta*E_r? 
# (beta x E)_y = beta_x E_s - beta_s E_x. With E_s = 0, E_x = E_r:
# (beta x E)_y = - beta_s E_r.
bxE_y = -bth * Er
Om_y = kap_g * bxE_y
# Omega_v,y = (beta x E)_y / (gamma beta^2), from v x a = (q/(gamma m)) v x E
# and |v| = beta (c = 1), q/m = 1.
Ov_y = bxE_y / (gam_s * beta2)
ratio = sp.simplify(Om_y / Ov_y)
must_zero(
    "planar rate ratio",
    ratio - kap_g * gam_s * beta2,
)
# beta^2 = 1 - 1/gamma^2 on shell.
ratio_shell = sp.simplify(ratio.subs(beta2, 1 - 1 / gam_s**2))
nu_g = G * gam_s - (G + 1) / gam_s
must_zero("planar identity: ratio - 1 = nu_E", ratio_shell - 1 - nu_g)

# First-order expansion of the relative rate, using the identity.
# gamma_loc - gamma_s = beta_s^2 gamma_s (delta - x/rho) + O(2), independent of n.
# d Theta_v / ds = (p_s v_s) / (p v * rho) * (local geometric factor).
# At first order the geometric factor and the slope cancel in the product
# only after the orbit is not needed: expand nu_E(gamma) * (d Theta_v/ds).
# d Theta_v / ds at first order follows from curvature.
# 1/R = -q E_perp / (p v). For a small slope the turn rate per unit s is
# (1/rho) * (p_s v_s)/(p v) * (E_x/E_0) / h_s?  Check the reference value first.
# Use the already verified curvature: on the midplane
# rho/R = (E_x/E_0) * (p_s v_s)/(p v).
# d Theta_v / d ell = 1/R, d ell / ds = norm, so d Theta_v / ds = norm / R.
# The sign: the reference turn is +1/rho in the sense of increasing Theta_v
# opposite to the co-moving s? The relative rate on the reference is +nu_E/rho,
# so d Theta_v / ds = +1/rho on the reference in the convention of psi.
dg = b2 * g * (D - X / rho)  # first order
gam1 = g + dg
nu1 = nuE + (G + (G + 1) / g**2) * dg
# E_x / E_0 = rho * d chi / dx. chi = x/rho - n x^2/(2 rho^2) + ..., y = 0.
Ex_ratio = 1 - n * X / rho
pv_ratio = 1 + (1 + 1 / g**2) * (D - X / rho)
# Reference: d Theta / ds = 1/rho. Linear: 
# norm = 1 + X/rho + O(2) when slopes are first order? norm = sqrt(h^2 + x'^2) ,
# h = 1 + x/rho, so norm = 1 + x/rho + O(2).
norm1 = 1 + X / rho
dTh = series_eps(norm1 * Ex_ratio / (rho * pv_ratio), eps, 1)
must_zero("reference d Theta_v / ds", dTh.coeff(eps, 0) - 1 / rho)
rel_id = series_eps(nu1 * dTh, eps, 1)
report("relative rate from the identity, order 1", sp.simplify(rel_id.coeff(eps, 1)))
# The cylindrical formula is the n = 1 case. For general n the local field
# gradient changes the turn rate, and the first-order slip depends on n.
must_zero(
    "n=1: planar d psi/ds order 1",
    sp.simplify(
        sp.expand(
            rel_id.coeff(eps, 1).subs(n, 1) - (2 / (g * rho)) * (d - x / rho)
        )
    ),
)
# At the magic energy the reference slip vanishes. The remaining first-order
# term is proportional to gamma_loc - gamma_s, which does not depend on n.
rel_magic = sp.simplify(rel_id.coeff(eps, 1).subs(G, 1 / (g**2 - 1)))
report("magic energy, relative rate order 1", rel_magic)
must_zero(
    "magic: relative rate order 1 independent of n",
    sp.diff(rel_magic, n),
)
must_zero(
    "magic: d psi/ds = (2/(gamma rho)) (delta - x/rho)",
    sp.simplify(rel_magic - (2 / (g * rho)) * (d - x / rho)),
)
# Closed orbit x = D_x delta. The mean slip on that orbit.
Dx = rho * (g**2 + 1) / (g**2 * (2 - n) + 1)
mean_slip = sp.simplify(rel_id.coeff(eps, 1).subs(x, Dx * d))
report("mean first-order slip on the dispersed orbit", mean_slip)
must_zero("n=1: mean slip on the dispersed orbit vanishes", mean_slip.subs(n, 1))
mean_slip_magic = sp.simplify(mean_slip.subs(G, 1 / (g**2 - 1)))
must_zero(
    "magic dispersed-orbit slip",
    sp.simplify(
        mean_slip_magic
        - 2 * d * g * (n - 1) / (rho * (g**2 * n - 2 * g**2 - 1))
    ),
)
must_zero(
    "n=2: magic dispersed-orbit slip",
    sp.simplify(mean_slip_magic.subs(n, 2) + 2 * d * g / rho),
)

# Apparent vertical spin: if S is parallel to the velocity, S_y = n_y |S|.
# n_y = y' / sqrt(h_s^2 + x'^2 + y'^2) = y' + O(2).
ny = YP / sp.sqrt((1 + X / rho) ** 2 + XP**2 + YP**2)
must_zero("n_y = y' at first order", series_eps(ny, eps, 1).coeff(eps, 1) - yp)

print("step02_spin: all checks passed")
