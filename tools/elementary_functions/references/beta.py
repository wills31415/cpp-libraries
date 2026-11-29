"""Valeurs de référence de lbeta, beta, ibeta, ibetac et leurs inverses (famille beta, voir common.py)."""

import math
import random
from mpmath import mp, mpf
from references.common import round_double, to_f32_safe, round_float, ulp_double, ulp_float, hexd, hexf
from references.exact import ibeta_reference, ibeta_inverse_exact


ibeta_rng = random.Random(20261120)


def ibeta_points(count, to_type=lambda v: v):
    r = ibeta_rng
    pts = []
    for i in range(count):
        kind = i % 4
        if kind == 0:
            a, b = 2.0 ** r.uniform(-20, 20), 2.0 ** r.uniform(-20, 20)
        elif kind == 1:
            a, b = r.uniform(0.1, 60), r.uniform(0.1, 60)
        elif kind == 2:
            a, b = 2.0 ** r.uniform(-30, 0), 2.0 ** r.uniform(-5, 15)
        else:
            a = 2.0 ** r.uniform(3, 20)
            b = a * 2.0 ** r.uniform(-3, 3)
        if r.random() < 0.5:
            a, b = b, a
        u = r.random()
        mean = a / (a + b)
        if u < 0.3:
            x = r.random()
        elif u < 0.5:
            x = 2.0 ** -r.uniform(1, 60)
        elif u < 0.7:
            x = 1 - 2.0 ** -r.uniform(1, 53)
        else:
            sd = math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1)))
            x = mean + r.uniform(-6, 6) * sd
        a, b, x = to_type(a), to_type(b), to_type(x)
        if a > 0 and b > 0 and 0 < x < 1:
            pts.append((a, b, x))
    return pts


def ibeta_inverse_points(count, to_type=lambda v: v):
    r = ibeta_rng
    pts = []
    for a, b, _ in ibeta_points(count, to_type):
        if max(a, b) > 2.0 ** 12:                              # coût des références (fraction à 400 bits)
            continue
        u = r.random()
        t = r.random() if u < 0.4 else 2.0 ** -r.uniform(1, 600) if u < 0.8 else 0.5 + r.choice([-1, 1]) * 2.0 ** -r.uniform(2, 40)
        t = to_type(t)
        if 0 < t < 1:
            pts.append((a, b, t))
    return pts



def arrays():
    beta_points = [(2.0 ** ibeta_rng.uniform(-40, 40), 2.0 ** ibeta_rng.uniform(-40, 40)) for _ in range(1500)]
    beta_points += [(ibeta_rng.uniform(0.01, 30), ibeta_rng.uniform(0.01, 30)) for _ in range(500)]
    ibeta_double = ibeta_points(2400)
    ibeta_float = [(a, b, x) for a, b, x in ibeta_points(600, to_f32_safe) if max(a, b) < 3e38]
    ibeta_inverse_double = ibeta_inverse_points(400)
    ibeta_inverse_float = [(a, b, t) for a, b, t in ibeta_inverse_points(160, to_f32_safe) if max(a, b) < 3e38]
    return [
        ("lbeta_double", beta_points, lambda a, b: mp.loggamma(mpf(a)) + mp.loggamma(mpf(b)) - mp.loggamma(mpf(a) + mpf(b)), round_double, ulp_double, hexd, "double"),
        ("beta_double", beta_points, lambda a, b: mp.exp(mp.loggamma(mpf(a)) + mp.loggamma(mpf(b)) - mp.loggamma(mpf(a) + mpf(b))), round_double, ulp_double, hexd, "double"),
        ("ibeta_double", ibeta_double, lambda a, b, x: ibeta_reference(a, b, x)[0], round_double, ulp_double, hexd, "double"),
        ("ibetac_double", ibeta_double, lambda a, b, x: ibeta_reference(a, b, x)[1], round_double, ulp_double, hexd, "double"),
        ("ibeta_float", ibeta_float, lambda a, b, x: ibeta_reference(a, b, x)[0], round_float, ulp_float, hexf, "float"),
        ("ibetac_float", ibeta_float, lambda a, b, x: ibeta_reference(a, b, x)[1], round_float, ulp_float, hexf, "float"),
        ("ibeta_inv_double", ibeta_inverse_double, lambda a, b, t: ibeta_inverse_exact(a, b, t, False), round_double, ulp_double, hexd, "double"),
        ("ibetac_inv_double", ibeta_inverse_double, lambda a, b, t: ibeta_inverse_exact(a, b, t, True), round_double, ulp_double, hexd, "double"),
        ("ibeta_inv_float", ibeta_inverse_float, lambda a, b, t: ibeta_inverse_exact(a, b, t, False), round_float, ulp_float, hexf, "float"),
    ]
