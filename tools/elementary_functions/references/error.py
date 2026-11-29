"""Valeurs de référence de erf, erfc, erf_inv, erfc_inv (famille error, voir common.py)."""

import math
from mpmath import mp
from references.common import round_double, to_f32, round_float, ulp_double, ulp_float, hexd, hexf, rng
from references.parameters import erfc_pieces
from references.exact import erfcinv_exact


def erf_points_double():
    xs = [math.copysign(2.0 ** rng.uniform(-40, -1), rng.choice((-1, 1))) for _ in range(600)]
    xs += [rng.uniform(-6, 6) for _ in range(1500)]
    for c, half in erfc_pieces()[:46]:                      # bords de morceaux
        for b in (c - half, c + half):
            xs += [b, math.nextafter(b, 0), math.nextafter(b, 10), -b]
    xs += [2.0 ** -1074, -(2.0 ** -1074), 2.0 ** -1022, 1e-300, 0.25, math.nextafter(0.25, 0), 5.9, 6.0]
    return xs


def erfc_points_double():
    xs = [rng.uniform(-6, 28) for _ in range(1500)]
    xs += [rng.uniform(26, 27.3) for _ in range(300)]       # résultats sous-normaux
    xs += [rng.uniform(-0.5, 0.5) for _ in range(300)]
    xs += [math.copysign(2.0 ** rng.uniform(-40, -1), rng.choice((-1, 1))) for _ in range(300)]
    for c, half in erfc_pieces():
        for b in (c - half, c + half):
            xs += [b, math.nextafter(b, 0), math.nextafter(b, 100)]
    xs += [2.0 ** -1074, -6.0, -5.9, 0.25, -0.25, 27.0, 27.2]
    return xs


def erf_points_float():
    xs = [to_f32(math.copysign(2.0 ** rng.uniform(-20, -1), rng.choice((-1, 1)))) for _ in range(300)]
    xs += [to_f32(rng.uniform(-4.5, 4.5)) for _ in range(800)]
    return xs


def erfc_points_float():
    xs = [to_f32(rng.uniform(-4.5, 10.05)) for _ in range(1000)]
    xs += [to_f32(math.copysign(2.0 ** rng.uniform(-20, -1), rng.choice((-1, 1)))) for _ in range(200)]
    return xs


def erfinv_points_double():
    ys = [rng.uniform(-1, 1) for _ in range(1500)]
    ys += [math.copysign(1 - 2.0 ** -k, rng.choice((-1, 1))) for k in range(1, 54)]
    ys += [math.copysign(2.0 ** rng.uniform(-60, -1), rng.choice((-1, 1))) for _ in range(300)]
    ys += [0.5, -0.5, math.nextafter(0.5, 1), math.nextafter(1.0, 0), 2.0 ** -1074, 1e-300]
    return [y for y in ys if abs(y) < 1 and y != 0]


def erfcinv_points_double():
    zs = [rng.uniform(0, 2) for _ in range(800)]
    zs += [2.0 ** -rng.uniform(1, 1074) for _ in range(800)]
    zs += [2 - 2.0 ** -k for k in range(1, 53)] + [2.0 ** -1074, 2.0 ** -1022, 0.5, 1.5, math.nextafter(2.0, 0)]
    return [z for z in zs if 0 < z < 2 and z != 1]


def erfinv_points_float():
    ys = [to_f32(rng.uniform(-1, 1)) for _ in range(800)]
    ys += [to_f32(math.copysign(1 - 2.0 ** -k, rng.choice((-1, 1)))) for k in range(1, 24)]
    return [y for y in ys if abs(y) < 1 and y != 0]


def erfcinv_points_float():
    zs = [to_f32(2.0 ** -rng.uniform(1, 149)) for _ in range(500)]
    zs += [to_f32(rng.uniform(0, 2)) for _ in range(500)]
    return [z for z in zs if 0 < z < 2 and z != 1]



def arrays():
    return [
        ("erf_double", erf_points_double(), mp.erf, round_double, ulp_double, hexd, "double"),
        ("erfc_double", erfc_points_double(), mp.erfc, round_double, ulp_double, hexd, "double"),
        ("erf_float", erf_points_float(), mp.erf, round_float, ulp_float, hexf, "float"),
        ("erfc_float", erfc_points_float(), mp.erfc, round_float, ulp_float, hexf, "float"),
        ("erf_inv_double", erfinv_points_double(), mp.erfinv, round_double, ulp_double, hexd, "double"),
        ("erfc_inv_double", erfcinv_points_double(), erfcinv_exact, round_double, ulp_double, hexd, "double"),
        ("erf_inv_float", erfinv_points_float(), mp.erfinv, round_float, ulp_float, hexf, "float"),
        ("erfc_inv_float", erfcinv_points_float(), erfcinv_exact, round_float, ulp_float, hexf, "float"),
    ]
