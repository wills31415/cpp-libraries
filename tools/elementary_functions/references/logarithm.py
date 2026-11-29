"""Valeurs de référence de log, log2, log10, log1p (famille logarithm, voir common.py)."""

import math
from mpmath import mp
from references.common import round_double, to_f32, f32_from_bits, FLT_MAX, round_float, ulp_double, ulp_float, hexd, hexf, rng, random_positive_double, random_positive_float, near_midpoints
from references.parameters import LOG_BITS, LOG_FIRST, LOG_LAST


def log_points_double():
    xs = [random_positive_double() for _ in range(3000)]
    xs += [1 + math.copysign(2.0 ** rng.uniform(-60, -1), rng.choice((-1, 1))) for _ in range(1500)]
    xs += [rng.uniform(0.5, 2.0) for _ in range(1000)]
    for j in range(LOG_FIRST, LOG_LAST + 1, 3):                        # bords de sous-intervalles
        base = (j + 0.5) / 2 ** LOG_BITS
        xs += [base, math.nextafter(base, 0), math.nextafter(base, 2)]
    sqrt2 = math.sqrt(2)
    xs += [sqrt2, math.nextafter(sqrt2, 0), math.nextafter(sqrt2, 2), sqrt2 / 2,
           math.nextafter(1.0, 2), math.nextafter(1.0, 0), 2.0, 0.5, math.e, 10.0,
           2.0 ** -1074, 2.0 ** -1060, 2.0 ** -1022, math.nextafter(2.0 ** -1022, 0),
           1.7976931348623157e308, 1e-300, 1e300]
    return [x for x in xs if x != 1.0]


def log_points_float():
    xs = [random_positive_float() for _ in range(2000)]
    xs += [to_f32(1 + math.copysign(2.0 ** rng.uniform(-24, -1), rng.choice((-1, 1)))) for _ in range(800)]
    xs += [to_f32(rng.uniform(0.5, 2.0)) for _ in range(500)]
    xs += [f32_from_bits(1), f32_from_bits(0x00800000), FLT_MAX, to_f32(math.sqrt(2)), to_f32(math.e)]
    return [x for x in xs if x != 1.0]


def log1p_points_double():
    xs = [math.copysign(2.0 ** rng.uniform(-60, -1), rng.choice((-1, 1))) for _ in range(1200)]
    xs += [rng.uniform(-1, 10) for _ in range(600)]
    xs += [-1 + 2.0 ** -rng.uniform(1, 53) for _ in range(300)]                      # près de −1
    xs += [random_positive_double() for _ in range(500)]
    xs += [2.0 ** -1074, -(2.0 ** -1074), 1e-300, -0.5, 1.0, 1e300, 1.7976931348623157e308]
    return [x for x in xs if x > -1]


def log1p_points_float():
    xs = [to_f32(math.copysign(2.0 ** rng.uniform(-30, -1), rng.choice((-1, 1)))) for _ in range(800)]
    xs += [to_f32(rng.uniform(-1, 10)) for _ in range(300)]
    xs += [random_positive_float() for _ in range(300)]
    return [x for x in xs if x > -1]



def arrays():
    return [
        ("log_double", log_points_double() + near_midpoints(mp.log, lambda g: g.uniform(0.1, 10.0) * 2.0 ** g.randint(-1000, 1000), 60003, 150), mp.log, round_double, ulp_double, hexd, "double"),
        ("log_float", log_points_float(), mp.log, round_float, ulp_float, hexf, "float"),
        ("log2_double", log_points_double() + near_midpoints(lambda x: mp.log(x, 2), lambda g: g.uniform(0.1, 10.0) * 2.0 ** g.randint(-1000, 1000), 60004, 150), lambda x: mp.log(x, 2), round_double, ulp_double, hexd, "double"),
        ("log10_double", log_points_double() + near_midpoints(mp.log10, lambda g: g.uniform(0.1, 10.0) * 2.0 ** g.randint(-1000, 1000), 60005, 150), mp.log10, round_double, ulp_double, hexd, "double"),
        ("log1p_double", log1p_points_double() + near_midpoints(mp.log1p, lambda g: 2.0 ** g.uniform(-54, 9.4) if g.random() < 0.5 else -(2.0 ** g.uniform(-54, -0.02)), 60006, 150), mp.log1p, round_double, ulp_double, hexd, "double"),
        ("log2_float", log_points_float(), lambda x: mp.log(x, 2), round_float, ulp_float, hexf, "float"),
        ("log10_float", log_points_float(), mp.log10, round_float, ulp_float, hexf, "float"),
        ("log1p_float", log1p_points_float(), mp.log1p, round_float, ulp_float, hexf, "float"),
    ]
