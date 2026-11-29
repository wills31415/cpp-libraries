"""Valeurs de référence de digamma (famille digamma, voir common.py)."""

import math
import random
from mpmath import mp, mpf
from references.common import round_double, to_f32, round_float, ulp_double, ulp_float, hexd, hexf


digamma_rng = random.Random(20261118)                       # à part : ne décale pas les autres points


def digamma_points_double():
    r = digamma_rng
    root = float(mp.findroot(mp.digamma, mpf("1.4616321449683623")))
    xs = [r.uniform(0, 30) for _ in range(800)] + [2.0 ** r.uniform(-1000, 1000) for _ in range(400)]
    xs += [root + r.uniform(-0.2, 0.2) for _ in range(200)] + [root * (1 + r.choice([-1, 1]) * 2.0 ** -r.uniform(10, 53)) for _ in range(100)]
    xs += [10.0, math.nextafter(10.0, 0), 1.0, 2.0, 0.5, root, math.nextafter(root, 0), math.nextafter(root, 2)]
    return [x for x in xs if x > 0]


def digamma_negative_points_double():
    r = digamma_rng
    xs = []
    while len(xs) < 1000:
        x = r.uniform(-30, 0)
        if x != round(x):
            xs.append(x)
    xs += [-(2.0 ** r.uniform(-60, 50)) for _ in range(300)]
    for start in (-0.5, -1.6, -2.6, -3.6, -9.7):                      # près des zéros de ψ
        zero = mp.findroot(mp.digamma, mpf(start))
        base = round_double(zero)
        xs += [base, math.nextafter(base, 0), math.nextafter(base, -100)]
        xs += [base + 2.0 ** -e for e in (20, 30, 40, 45)] + [base - 2.0 ** -e for e in (20, 30, 40, 45)]
    return [x for x in xs if x != round(x) and x > -2.0 ** 52]


def digamma_points_float():
    r = digamma_rng
    xs = [to_f32(r.uniform(0, 30)) for _ in range(500)] + [to_f32(2.0 ** r.uniform(-120, 120)) for _ in range(300)]
    return [x for x in xs if x > 0]



def arrays():
    return [
        ("digamma_double", digamma_points_double(), mp.digamma, round_double, ulp_double, hexd, "double"),
        ("digamma_negative_double", digamma_negative_points_double(), mp.digamma, round_double, ulp_double, hexd, "double"),
        ("digamma_float", digamma_points_float(), mp.digamma, round_float, ulp_float, hexf, "float"),
    ]
