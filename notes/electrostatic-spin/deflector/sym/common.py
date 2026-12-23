"""Shared helpers for the deflector spin note. Units: c = 1."""
from __future__ import annotations

import sympy as sp

G = sp.symbols("G", positive=True)


def _cross_xsy(ax, ass, ay, bx, bs, by):
    """Cross product in the right-handed frame (e_x, e_s, e_y).

    e_x cross e_s = e_y. A particle with beta along +e_s and E along -e_x
    then has (beta x E) along +e_y.
    """
    return sp.Matrix(
        [
            ass * by - ay * bs,
            ay * bx - ax * by,
            ax * bs - ass * bx,
        ]
    )


def tbmt_mdm(Ex, Ey, Es, bx, by, bs, gam, charge=1, mass=1):
    """Laboratory MDM angular velocity for B = 0, c = 1.

    Omega = (q/m) (G + 1/(gamma+1)) (beta x E).
    Returned components are (Omega_x, Omega_s, Omega_y).
    """
    return (charge / mass) * (G + 1 / (gam + 1)) * _cross_xsy(
        bx, bs, by, Ex, Es, Ey
    )


def edm_omega(Ex, Ey, Es, bx, by, bs, gam, eta, charge=1, mass=1):
    """Laboratory EDM angular velocity for B = 0, c = 1.

    Returned components are (Omega_x, Omega_s, Omega_y).
    """
    b2 = bx**2 + by**2 + bs**2
    # E* / gamma = E - gamma/(gamma+1) beta (beta·E)
    bdotE = bx * Ex + bs * Es + by * Ey
    fx = Ex - gam / (gam + 1) * bx * bdotE
    fs = Es - gam / (gam + 1) * bs * bdotE
    fy = Ey - gam / (gam + 1) * by * bdotE
    return -(eta * charge / (2 * mass)) * sp.Matrix([fx, fs, fy])


def series_eps(expr, eps, order):
    return sp.expand(expr.series(eps, 0, order + 1).removeO())


def report(title, value):
    print(f"--- {title}")
    print(value)
    print()


def must_zero(title, expr):
    simp = sp.simplify(sp.expand(expr))
    print(f"--- {title}: {simp}")
    if simp != 0:
        raise SystemExit(f"FAILED: {title} -> {simp}")
    return simp
