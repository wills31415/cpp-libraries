"""Valeurs de référence de sin, cos, tan, atan, atan2 (famille trigonometric, voir common.py)."""

import math
from mpmath import mp, mpf
from references.common import round_double, to_f32, round_float, ulp_double, ulp_float, hexd, hexf, rng, random_positive_double, random_positive_float, near_midpoints


def near_multiples_of_half_pi(count, k_max):
    xs = []
    for _ in range(count):
        k = rng.randint(1, k_max)
        base = round_double(k * mp.pi / 2)
        xs += [base, math.nextafter(base, math.inf), math.nextafter(base, 0)]
    return xs


def trig_points_double():
    xs = [rng.uniform(-10, 10) for _ in range(1200)]
    xs += [math.copysign(2.0 ** rng.uniform(-40, 0), rng.choice((-1, 1))) for _ in range(400)]
    xs += [rng.uniform(-2.0 ** 20, 2.0 ** 20) for _ in range(400)]
    large = []
    while len(large) < 600:
        x = random_positive_double()
        if x >= 2.0 ** 20:
            large.append(math.copysign(x, rng.choice((-1, 1))))
    xs += large
    xs += near_multiples_of_half_pi(150, 2 ** 20)
    xs += near_multiples_of_half_pi(50, 2 ** 60)
    xs += [6381956970095103 * 2.0 ** 797, 1e22, 1e300, 1.7976931348623157e308, math.pi / 4,
           math.nextafter(math.pi / 4, 1), 2.0 ** 20, math.nextafter(2.0 ** 20, 0), 0.5, 1.0, 3.0]
    return xs


def trig_points_float():
    xs = [to_f32(rng.uniform(-10, 10)) for _ in range(600)]
    xs += [to_f32(math.copysign(2.0 ** rng.uniform(-20, 0), rng.choice((-1, 1)))) for _ in range(200)]
    xs += [math.copysign(random_positive_float(), rng.choice((-1, 1))) for _ in range(400)]
    return xs


def atan_points_double():
    xs = [math.copysign(2.0 ** rng.uniform(-60, 60), rng.choice((-1, 1))) for _ in range(1500)]
    xs += [rng.uniform(-2, 2) for _ in range(500)]
    xs += [2.0 ** -1074, 1e-300, 1.0, -1.0, 1e300, 1.7976931348623157e308, 2.0 ** 60, 2.0 ** 61]
    return xs


def atan_points_float():
    xs = [to_f32(math.copysign(2.0 ** rng.uniform(-30, 30), rng.choice((-1, 1)))) for _ in range(800)]
    xs += [to_f32(rng.uniform(-2, 2)) for _ in range(300)]
    return xs


def atan2_points_double():
    pts = []
    for _ in range(1500):
        y = math.copysign(2.0 ** rng.uniform(-60, 60) * rng.uniform(1, 2), rng.choice((-1, 1)))
        x = math.copysign(2.0 ** rng.uniform(-60, 60) * rng.uniform(1, 2), rng.choice((-1, 1)))
        pts.append((y, x))
    for _ in range(300):                                    # rapports extrêmes
        pts.append((math.copysign(random_positive_double(), rng.choice((-1, 1))),
                    math.copysign(random_positive_double(), rng.choice((-1, 1)))))
    for _ in range(200):                                    # |y| ≈ |x|
        x = math.copysign(rng.uniform(0.1, 10), rng.choice((-1, 1)))
        pts.append((math.copysign(abs(x) * (1 + rng.uniform(-1e-6, 1e-6)), rng.choice((-1, 1))), x))
    return pts


def atan2_points_float():
    pts = []
    for _ in range(800):
        y = math.copysign(to_f32(2.0 ** rng.uniform(-30, 30)), rng.choice((-1, 1)))
        x = math.copysign(to_f32(2.0 ** rng.uniform(-30, 30)), rng.choice((-1, 1)))
        pts.append((y, x))
    return pts



def arrays():
    atan2_exact = lambda y, x: mp.atan2(mpf(y), mpf(x))
    return [
        ("sin_double", trig_points_double() + near_midpoints(mp.sin, lambda g: g.uniform(-2.0 ** 20, 2.0 ** 20) if g.random() < 0.7 else g.uniform(1, 2) * 2.0 ** g.randint(-20, 1000), 60007, 150), mp.sin, round_double, ulp_double, hexd, "double"),
        ("cos_double", trig_points_double() + near_midpoints(mp.cos, lambda g: g.uniform(-2.0 ** 20, 2.0 ** 20) if g.random() < 0.7 else g.uniform(1, 2) * 2.0 ** g.randint(-20, 1000), 60008, 150), mp.cos, round_double, ulp_double, hexd, "double"),
        ("tan_double", trig_points_double() + near_midpoints(mp.tan, lambda g: g.uniform(-2.0 ** 20, 2.0 ** 20) if g.random() < 0.7 else g.uniform(1, 2) * 2.0 ** g.randint(-20, 1000), 60009, 150), mp.tan, round_double, ulp_double, hexd, "double"),
        ("atan_double", atan_points_double() + near_midpoints(mp.atan, lambda g: math.copysign(2.0 ** g.uniform(-27, 60), g.choice((-1, 1))), 60010, 150), mp.atan, round_double, ulp_double, hexd, "double"),
        ("sin_float", trig_points_float(), mp.sin, round_float, ulp_float, hexf, "float"),
        ("cos_float", trig_points_float(), mp.cos, round_float, ulp_float, hexf, "float"),
        ("tan_float", trig_points_float(), mp.tan, round_float, ulp_float, hexf, "float"),
        ("atan_float", atan_points_float(), mp.atan, round_float, ulp_float, hexf, "float"),
        ("atan2_double", atan2_points_double(), atan2_exact, round_double, ulp_double, hexd, "double"),
        ("atan2_float", atan2_points_float(), atan2_exact, round_float, ulp_float, hexf, "float"),
    ]
