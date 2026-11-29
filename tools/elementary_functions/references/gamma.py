"""Valeurs de référence de lgamma, tgamma (famille gamma, voir common.py)."""

import math
from mpmath import mp, mpf
from references.parameters import LGAMMA_FIRST, LGAMMA_LAST
from references.common import round_double, to_f32, round_float, ulp_double, ulp_float, hexd, hexf, rng
from references.exact import log_abs_gamma


def lgamma_positive_points_double():
    xs = [2.0 ** rng.uniform(-60, 1000) for _ in range(1000)]
    xs += [rng.uniform(0, 12) for _ in range(1200)]
    for base in (1.0, 2.0):
        xs += [base + math.copysign(2.0 ** -rng.uniform(1, 52), rng.choice((-1, 1))) for _ in range(150)]
    for k in range(LGAMMA_FIRST, LGAMMA_LAST + 1, 3):       # bords de morceaux
        b = (k + 0.5) / 8
        xs += [b, math.nextafter(b, 0), math.nextafter(b, 100)]
    xs += [2.0 ** -1074, 1e-300, 0.5, 1.5, 2.5, 10.0625, 1e300, 2.5599833278516383e305]
    return [x for x in xs if x not in (1.0, 2.0)]


def lgamma_negative_points_double():
    xs = []
    while len(xs) < 1000:
        x = rng.uniform(-30, 0)
        if x != round(x):
            xs.append(x)
    xs += [-(2.0 ** rng.uniform(-60, 50)) for _ in range(300)]
    # Au plus près des zéros de lgamma sur les négatifs : la réflexion y retranche
    # deux termes presque égaux (zone mesurée exprès, voir design/special.md).
    for start in (-2.457, -2.747, -3.143, -3.955, -4.039, -4.999, -5.0001, -6.0001, -9.0001):
        zero = mp.findroot(lambda t: mp.re(mp.loggamma(t)), mpf(start))
        base = round_double(zero)
        xs += [base, math.nextafter(base, 0), math.nextafter(base, -100)]
        xs += [base + 2.0 ** -e for e in (20, 30, 40, 45)] + [base - 2.0 ** -e for e in (20, 30, 40, 45)]
    return [x for x in xs if x != round(x)]


def tgamma_points_double():
    xs = [rng.uniform(0, 171.62) for _ in range(1200)]
    xs += [2.0 ** rng.uniform(-60, 0) for _ in range(300)]
    xs += [float(n) for n in range(1, 171)] + [n + 0.5 for n in range(0, 170, 3)]
    neg = []
    while len(neg) < 800:
        x = rng.uniform(-184, 0)
        if x != round(x):
            neg.append(x)
    xs += neg
    for n in range(1, 180, 7):                               # près des pôles
        xs += [-n + 2.0 ** -rng.uniform(1, 40), -n - 2.0 ** -rng.uniform(1, 40)]
    xs += [float.fromhex("0x1.5d38bf87a0771p-3")]                    # ticket #31 : 0,53 ulp avant correction
    return xs


def lgamma_points_float():
    xs = [to_f32(2.0 ** rng.uniform(-30, 120)) for _ in range(600)]
    xs += [to_f32(rng.uniform(0, 12)) for _ in range(400)]
    return [x for x in xs if x not in (1.0, 2.0)]


def tgamma_points_float():
    xs = [to_f32(rng.uniform(0, 35.04)) for _ in range(800)]
    neg = []
    while len(neg) < 300:
        x = to_f32(rng.uniform(-40, 0))
        if x != round(x):
            neg.append(x)
    return xs + neg



def arrays():
    return [
        ("lgamma_positive_double", lgamma_positive_points_double(), log_abs_gamma, round_double, ulp_double, hexd, "double"),
        ("lgamma_negative_double", lgamma_negative_points_double(), log_abs_gamma, round_double, ulp_double, hexd, "double"),
        ("tgamma_double", tgamma_points_double(), mp.gamma, round_double, ulp_double, hexd, "double"),
        ("lgamma_float", lgamma_points_float(), log_abs_gamma, round_float, ulp_float, hexf, "float"),
        ("tgamma_float", tgamma_points_float(), mp.gamma, round_float, ulp_float, hexf, "float"),
    ]
