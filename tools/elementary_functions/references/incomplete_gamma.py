"""Valeurs de référence de gamma_p, gamma_q et leurs inverses (famille incomplete_gamma, voir common.py)."""

import math
import random
from references.common import round_double, to_f32_safe, round_float, ulp_double, ulp_float, hexd, hexf
from references.exact import igamma_exact, igamma_inverse_exact


igamma_rng = random.Random(20261119)


def igamma_points(count, to_type=lambda v: v):
    r = igamma_rng
    pts = []
    for i in range(count):
        kind = i % 6
        if kind == 0:                                                   # a quelconque, x autour de a
            a = 2.0 ** r.uniform(-30, 20)
            x = a * 2.0 ** r.uniform(-4, 4)
        elif kind == 1:                                                 # près de x = a (Temme, transition)
            a = 2.0 ** r.uniform(0, 20)
            x = a + r.uniform(-6, 6) * math.sqrt(a)
        elif kind == 2:                                                 # petits a
            a = 2.0 ** r.uniform(-60, -2)
            x = 2.0 ** r.uniform(-20, 3)
        elif kind == 3:                                                 # bord de Temme (a ≈ 50, |η| ≈ 1)
            a = r.uniform(40, 70)
            x = a * r.choice([r.uniform(0.25, 0.35), r.uniform(2.2, 2.5), r.uniform(0.9, 1.1)])
        elif kind == 4:                                                 # queues lointaines
            a = 2.0 ** r.uniform(-5, 10)
            x = a * 2.0 ** r.choice([r.uniform(-60, -5), r.uniform(3, 7)])
        else:                                                           # a modéré, x quelconque
            a = r.uniform(0.25, 60)
            x = r.uniform(0, 3 * a + 10)
        a, x = to_type(a), to_type(x)
        if a > 0 and x > 0:
            pts.append((a, x))
    return pts


def igamma_inverse_points(count, to_type=lambda v: v):
    r = igamma_rng
    pts = []
    for i in range(count):
        a = to_type(2.0 ** r.uniform(-30, 20) if i % 3 else r.uniform(0.2, 80))
        u = r.random()
        t = r.random() if u < 0.4 else 2.0 ** -r.uniform(1, 1000) if u < 0.8 else 0.5 - 2.0 ** -r.uniform(2, 50)
        t = to_type(t)
        if a > 0 and 0 < t < 1:
            pts.append((a, t))
    return pts



def arrays():
    igamma_double = igamma_points(3000)
    igamma_float = [(a, x) for a, x in igamma_points(800, to_f32_safe) if a < 3e38 and x < 3e38]
    igamma_inverse_double = igamma_inverse_points(500)
    igamma_inverse_float = igamma_inverse_points(200, to_f32_safe)
    return [
        ("gamma_p_double", igamma_double, lambda a, x: igamma_exact(a, x, False), round_double, ulp_double, hexd, "double"),
        ("gamma_q_double", igamma_double, lambda a, x: igamma_exact(a, x, True), round_double, ulp_double, hexd, "double"),
        ("gamma_p_float", igamma_float, lambda a, x: igamma_exact(a, x, False), round_float, ulp_float, hexf, "float"),
        ("gamma_q_float", igamma_float, lambda a, x: igamma_exact(a, x, True), round_float, ulp_float, hexf, "float"),
        ("gamma_p_inv_double", igamma_inverse_double, lambda a, t: igamma_inverse_exact(a, t, False), round_double, ulp_double, hexd, "double"),
        ("gamma_q_inv_double", igamma_inverse_double, lambda a, t: igamma_inverse_exact(a, t, True), round_double, ulp_double, hexd, "double"),
        ("gamma_p_inv_float", igamma_inverse_float, lambda a, t: igamma_inverse_exact(a, t, False), round_float, ulp_float, hexf, "float"),
    ]
