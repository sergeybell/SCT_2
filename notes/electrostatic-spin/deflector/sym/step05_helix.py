"""Helix in a cylindrical deflector: invariant axis and relative generators.

Mane, arXiv:1404.0322, Appendix B, uses a logarithmic potential, which is
n = 1 in the convention of this note. Equations (B42) and (B43) give the
tilt of the spin axis relative to the horizontal and relative to the
velocity. The relative generators of step04 are a different quantity:
they are the rate at which a spin leaves the velocity.
"""
import sympy as sp

from common import G, must_zero, report, tbmt_mdm

g, rho, th = sp.symbols("gamma_s rho theta", positive=True)
b0sq = 1 - 1 / g**2

# Small-pitch helix. gamma beta_theta^2 = gamma_s beta_s^2 fixes gamma.
# The leading shift is Mane (B9): (gamma-gamma_s)/gamma_s = theta^2 (gamma_s^2-1)/(gamma_s^2+1).
gam = g + g * (g**2 - 1) / (g**2 + 1) * th**2
beta = sp.sqrt(1 - 1 / gam**2)
bth = beta * (1 - th**2 / 2)
bz = beta * th
eE = gam * bth**2 / rho
Om = tbmt_mdm(-eE, 0, 0, 0, bz, bth, gam).subs(G, 1 / (g**2 - 1))
dth_dt = bth / rho
ws = sp.series(Om[1] / dth_dt, th, 0, 3).removeO()
wy = sp.series(Om[2] / dth_dt - 1, th, 0, 3).removeO()
report("magic helix omega_s", ws)
report("magic helix omega_y", wy)

# Both components are odd/even as required: omega_s starts at first order,
# omega_y at second. The axis tilt is wy/ws.
tilt = sp.series(wy / ws, th, 0, 2).removeO()
ratio = sp.simplify(tilt / th)
report("helix axis tilt / pitch", ratio)
must_zero(
    "magic helix: axis tilt / pitch = (gamma-1)^2 / (gamma^2+1)",
    ratio - (g - 1) ** 2 / (g**2 + 1),
)
must_zero(
    "magic helix: (axis tilt - pitch) / pitch = -2 gamma / (gamma^2+1)",
    sp.simplify((tilt - th) / th) + 2 * g / (g**2 + 1),
)
must_zero(
    "magic helix: co-moving omega_s = -pitch + O(pitch^3)",
    sp.expand(ws + th),
)

# The leading gamma shift itself must match the helix equilibrium.
# gamma beta_theta^2 - gamma_s beta_s^2 starts at theta^4 if the theta^2 term is right.
balance = sp.series(gam * bth**2 - g * b0sq, th, 0, 4).removeO()
must_zero("helix equilibrium through theta^3", balance)

print("step05_helix: checks passed")
