"""Valeurs de référence de exp, exp2, expm1 (famille exponential, voir common.py)."""

import math
from mpmath import mp
from references.common import round_double, to_f32, round_float, ulp_double, ulp_float, hexd, hexf, rng, near_midpoints
from references.parameters import EXP_N


def exp_points_double():
    xs = [rng.uniform(-745.13, 709.78) for _ in range(3000)]
    xs += [math.copysign(2.0 ** rng.uniform(-60, 9.4), rng.choice((-1, 1))) for _ in range(1500)]
    xs += [rng.uniform(-745.13, -708.4) for _ in range(500)]          # résultats sous-normaux
    xs += [rng.uniform(-1, 1) * 2 ** -10 for _ in range(500)]
    ln2 = math.log(2)
    for k in range(-20, 21):                                            # bords de sous-intervalles
        base = k * ln2 / EXP_N + ln2 / (2 * EXP_N)
        xs += [base, math.nextafter(base, math.inf), math.nextafter(base, -math.inf)]
    xs += [1.0, -1.0, 0.5, 2.0, 10.0, -10.0, 100.0, -100.0, 700.0, -700.0,
           float.fromhex("0x1.62e42fefa39efp+9"), float.fromhex("-0x1.6232bdd7abcd2p+9"),
           2.0 ** -1074, -(2.0 ** -1074), 2.0 ** -1022, 1e-300, -1e-300]
    return xs


def exp_points_float():
    xs = [to_f32(rng.uniform(-103.27, 88.72)) for _ in range(2000)]
    xs += [to_f32(math.copysign(2.0 ** rng.uniform(-30, 6.4), rng.choice((-1, 1)))) for _ in range(800)]
    xs += [to_f32(rng.uniform(-103.27, -87.33)) for _ in range(300)]
    xs += [to_f32(v) for v in (1.0, -1.0, 0.5, 10.0, -10.0, 88.72, -87.0)]
    return xs


def exp2_points_double():
    xs = [rng.uniform(-1080, 1024) for _ in range(1500)]
    xs += [math.copysign(2.0 ** rng.uniform(-60, 3), rng.choice((-1, 1))) for _ in range(600)]
    xs += [rng.uniform(-1075, -1022) for _ in range(300)]
    xs += [float(n) for n in range(-1074, 1024, 37)] + [n + 0.5 for n in range(-50, 50, 7)]
    return xs


def expm1_points_double():
    xs = [rng.uniform(-38, 709.78) for _ in range(800)]
    xs += [math.copysign(2.0 ** rng.uniform(-60, 0), rng.choice((-1, 1))) for _ in range(1200)]
    xs += [rng.uniform(-1, 1) for _ in range(600)]
    ln2 = math.log(2)
    for k in range(-6, 7):                                              # bords de sous-intervalles
        base = k * ln2 / EXP_N + ln2 / (2 * EXP_N)
        xs += [base, math.nextafter(base, math.inf), math.nextafter(base, -math.inf)]
    xs += [2.0 ** -1074, -(2.0 ** -1074), 1e-300, -1e-300, -37.9, 709.0, 1.0, -1.0]
    return xs


def exp2_points_float():
    xs = [to_f32(rng.uniform(-150, 128)) for _ in range(800)]
    xs += [to_f32(math.copysign(2.0 ** rng.uniform(-30, 3), rng.choice((-1, 1)))) for _ in range(400)]
    xs += [float(n) for n in range(-149, 128, 11)]
    return xs


def expm1_points_float():
    xs = [to_f32(rng.uniform(-18, 88.72)) for _ in range(500)]
    xs += [to_f32(math.copysign(2.0 ** rng.uniform(-30, 0), rng.choice((-1, 1)))) for _ in range(800)]
    return xs



def arrays():
    return [
        ("exp_double", exp_points_double() + near_midpoints(mp.exp, lambda g: g.uniform(-745.13, 709.78), 60000, 150),
             mp.exp, round_double, ulp_double, hexd, "double"),
        ("exp_float", exp_points_float(), mp.exp, round_float, ulp_float, hexf, "float"),
        ("exp2_double", exp2_points_double() + near_midpoints(lambda x: mp.power(2, x), lambda g: g.uniform(-1074.0, 1023.9), 60001, 150),
             lambda x: mp.power(2, x), round_double, ulp_double, hexd, "double"),
        ("expm1_double", expm1_points_double() + near_midpoints(mp.expm1, lambda g: math.copysign(2.0 ** g.uniform(-54, 9.4), g.choice((-1, 1))), 60002, 150),
             mp.expm1, round_double, ulp_double, hexd, "double"),
        ("exp2_float", exp2_points_float(), lambda x: mp.power(2, x), round_float, ulp_float, hexf, "float"),
        ("expm1_float", expm1_points_float(), mp.expm1, round_float, ulp_float, hexf, "float"),
    ]
