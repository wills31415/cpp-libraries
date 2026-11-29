"""Valeurs de référence de cyl_bessel_i (famille bessel, voir common.py)."""

import math
import random
from references.common import round_double, to_f32_safe, round_float, ulp_double, ulp_float, hexd, hexf
from references.exact import bessel_exact


bessel_rng = random.Random(20261118)


def bessel_points(count, convert=float, low=-700.0, high=700.0):
    """(ν, x) : ν entiers, quelconques sous 50, autour de 50 (bascule vers Debye), grands ;
    x log-uniforme ou autour de ν ; résultat dans l'intervalle [e^low, e^high] (estimé)."""
    pts = []
    while len(pts) < count:
        u = bessel_rng.random()
        nu = (float(bessel_rng.randrange(0, 61)) if u < 0.3 else 2.0 ** bessel_rng.uniform(-20, math.log2(50)) if u < 0.6
              else bessel_rng.uniform(45, 55) if u < 0.75 else 2.0 ** bessel_rng.uniform(math.log2(50), math.log2(2e5)))
        x = 2.0 ** bessel_rng.uniform(-30, 11) if bessel_rng.random() < 0.6 or nu < 1 else nu * 2.0 ** bessel_rng.uniform(-3, 2)
        nu, x = convert(nu), convert(x)
        if not (x > 0 and nu >= 0) or math.isinf(x) or math.isinf(nu):
            continue
        if nu >= 1:
            z = x / nu
            q = math.sqrt(1 + z * z)
            estimate = nu * (q + math.log(z / (1 + q))) - 0.5 * math.log(2 * math.pi * nu) - 0.5 * math.log(q)
        else:
            estimate = max(x - 0.5 * math.log(2 * math.pi * x), nu * math.log(x / 2) - math.lgamma(nu + 1))
        if low < estimate < high:
            pts.append((nu, x))
    return pts



def arrays():
    return [
        ("cyl_bessel_i_double", bessel_points(1500), bessel_exact, round_double, ulp_double, hexd, "double"),
        ("cyl_bessel_i_float", bessel_points(400, to_f32_safe, -100.0, 88.0), bessel_exact, round_float, ulp_float, hexf, "float"),
    ]
