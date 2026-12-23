"""Spin relative to the velocity: first order in y, y' and second order for n = 1."""
import sympy as sp

from common import G, must_zero, report, series_eps

eps = sp.symbols("epsilon", positive=True)
g, n, rho = sp.symbols("gamma_s n rho", positive=True)
x, y, xp, yp, d = sp.symbols("x y x_p y_p delta")
b2 = 1 - 1 / g**2
pref = b2 * g
magic = {G: 1 / (g**2 - 1)}

chi = (
    x / rho
    - n * x**2 / (2 * rho**2)
    + (n - 1) * y**2 / (2 * rho**2)
)


def state(xx, yy, xpv, ypv, dd):
    gout = sp.sqrt(1 + (g**2 - 1) * (1 + dd) ** 2)
    gam = gout - b2 * g * chi.subs({x: xx, y: yy})
    v = sp.sqrt(1 - 1 / gam**2)
    hs = 1 + xx / rho
    norm = sp.sqrt(hs**2 + xpv**2 + ypv**2)
    bx, bs_, by = v * xpv / norm, v * hs / norm, v * ypv / norm
    Ex = -pref * sp.diff(chi, x).subs({x: xx, y: yy})
    Ey = -pref * sp.diff(chi, y).subs({x: xx, y: yy})
    return gam, v, bx, bs_, by, Ex, Ey, norm


def omega_m(bx, bs_, by, Ex, Ey, gam):
    kap = G + 1 / (gam + 1)
    # (beta x E) in (e_x, e_s, e_y), E_s = 0
    cx = bs_ * Ey
    cs = by * Ex - bx * Ey
    cy = -bs_ * Ex
    return kap * cx, kap * cs, kap * cy


def omega_v(bx, bs_, by, Ex, Ey, gam, v):
    # a = (q/(gamma m)) (E - beta (beta·E)), q/m = 1, c = 1
    bdot = bx * Ex + by * Ey
    ax = (Ex - bx * bdot) / gam
    ass = (0 - bs_ * bdot) / gam
    ay = (Ey - by * bdot) / gam
    # (v x a) / v^2, v = beta since c = 1. Components (x, s, y).
    cx = bs_ * ay - by * ass
    cs = by * ax - bx * ay
    cy = bx * ass - bs_ * ax
    v2 = v**2
    return cx / v2, cs / v2, cy / v2


X, Y, XP, YP, D = [eps * z for z in (x, y, xp, yp, d)]
gam, v, bx, bs_, by, Ex, Ey, norm = state(X, Y, XP, YP, D)
mx, ms, my = omega_m(bx, bs_, by, Ex, Ey, gam)
vx, vs, vy = omega_v(bx, bs_, by, Ex, Ey, gam, v)
dtds = norm / v
# Relative laboratory rates, then per unit s. Frame rotation cancels.
rx = series_eps((mx - vx) * dtds, eps, 1)
rs = series_eps((ms - vs) * dtds, eps, 1)
ry = series_eps((my - vy) * dtds, eps, 1)
report("relative omega_x, order 1", sp.simplify(rx.coeff(eps, 1)))
report("relative omega_s, order 1", sp.simplify(rs.coeff(eps, 1)))
report("relative omega_y, order 1", sp.simplify(ry.coeff(eps, 1)))

# At magic energy, first-order relative generators.
rx_m = sp.simplify(rx.coeff(eps, 1).subs(magic))
rs_m = sp.simplify(rs.coeff(eps, 1).subs(magic))
ry_m = sp.simplify(ry.coeff(eps, 1).subs(magic))
report("magic relative omega_x", rx_m)
report("magic relative omega_s", rs_m)
report("magic relative omega_y", ry_m)
must_zero("magic relative omega_x vanishes for every n", rx_m)
must_zero("magic relative omega_s vanishes for every n", rs_m)
must_zero(
    "magic relative omega_y",
    ry_m - (2 / (g * rho)) * (d - x / rho),
)

print("step04 first-order relative generators done")

# Period average for n = 1, magic energy, constant y'.
# d alpha_v / ds = (y'/rho) S_x to second order, S_x = alpha_h + x'.
# Over one radial period the average of x' vanishes. The average of alpha_h
# is computed from the explicit solution in step03.
s = sp.symbols("s", real=True)
delta, x0, xp0, yp0 = sp.symbols("delta x_0 x_p0 y_p0")
kx = sp.sqrt(1 + 1 / g**2) / rho
period = 2 * sp.pi / kx
cw = ((g - 1) / g) ** 2 / rho
xd = rho * delta
xx = xd + (x0 - xd) * sp.cos(kx * s) + (xp0 / kx) * sp.sin(kx * s)
wy = cw * (xx / rho - delta)
Sx = xp0 - sp.integrate(wy, (s, 0, s))
# alpha_v' = (yp0 / rho) * S_x
growth = sp.simplify(sp.integrate((yp0 / rho) * Sx, (s, 0, period)))
report("n=1, alpha_v after one radial period", growth)
must_zero(
    "n=1: one radial period, alpha_v growth proportional to x_p0 y_p0",
    sp.simplify(growth.subs(xp0, 0)),
)
compact = 4 * sp.pi * g**2 * xp0 * yp0 / (g**2 + 1) ** sp.Rational(3, 2)
must_zero("n=1 period growth, compact form", sp.simplify(growth - compact))
two = sp.simplify(sp.integrate((yp0 / rho) * Sx, (s, 0, 2 * period)))
must_zero("n=1: two radial periods double the angle", sp.simplify(two - 2 * growth))

# Away from the magic energy the first-order relative generators need not vanish.
# One sample point is enough to show that the cancellation is special to magic energy.
sample = {g: 2, n: 2, rho: 1, y: 1, yp: 1, G: sp.Rational(1, 2)}
must_zero(
    "magic sample: relative omega_x",
    rx_m.subs({g: 2, n: 2, rho: 1, y: 1}),
)
off = sp.simplify(rx.coeff(eps, 1).subs(sample))
report("off-magic sample relative omega_x", off)
if off == 0:
    raise SystemExit("FAILED: off-magic relative omega_x vanished")

print("step04_relative: checks passed")
