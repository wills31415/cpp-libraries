"""Valeurs de référence de pow (famille power, voir common.py)."""

import math
import random

from mpmath import mp, mpf

from references.common import round_double, to_f32, round_float, ulp_double, ulp_float, hexd, hexf, rng, random_positive_double, random_positive_float, parallel_map


def pow_reference(x, y):
    """x^y à 256 bits, exact quand y = n/2^k (k <= 5) : racines carrées (exactes sur les carrés
    parfaits) puis puissance entière (exacte tant que le résultat tient sur 256 bits). mp.power
    passe sinon par exp et log, et un milieu exact (x^y = milieu de deux flottants) ne serait
    pas reconnu comme tel."""
    mx, my = mpf(x), mpf(y)
    negative = mx < 0                                       # y entier (garanti par les points)
    v = -mx if negative else mx
    k = next((k for k in range(6) if (y * 2 ** k).is_integer()), None)
    if k is not None and abs(y) <= 64:
        for _ in range(k):
            v = mp.sqrt(v)
        n = int(y * 2 ** k)
        r = v ** n if n >= 0 else 1 / v ** (-n)
    else:
        r = mp.power(v, my)
    return -r if negative and int(y) % 2 else r


def odd_power_midpoints(precision, count, seed):
    """(x, y), x^y exactement au milieu de deux flottants à precision bits : y = n/2^k, x = m^(2^k)
    2^(j 2^k), m impair, m^n impair sur precision + 1 bits."""
    g = random.Random(seed)
    pts = []
    while len(pts) < count:
        k = g.choice((0, 0, 0, 1, 1, 2, 3))
        n = g.randint(2, 35 * 2 ** k)
        if k > 0 and n % 2 == 0:
            continue
        low, high = 2 ** (precision / n), 2 ** ((precision + 1) / n)
        if 2 ** k * math.log2(high) >= precision:           # m^(2^k) doit tenir dans un flottant
            continue
        candidates = [m for m in range(max(3, int(low)), int(high) + 2) if m % 2 and low <= m < high] if high - low < 64 else []
        m = g.choice(candidates) if candidates else (g.randrange(int(low) | 1, int(high), 2) if high - low >= 64 else None)
        if m is None or not (2 ** precision <= m ** n < 2 ** (precision + 1)):
            continue
        j = g.randint(-8, 8)
        x = float(m ** (2 ** k)) * 2.0 ** (j * 2 ** k)
        pts.append((x, n / 2 ** k))
    return pts


def near_midpoint_pairs(count, keep, seed):
    """Les (x, y) dont x^y est le plus proche d'un milieu de deux doubles, parmi count tirages."""
    g = random.Random(seed)
    pts = []
    while len(pts) < count:
        x = math.exp(g.uniform(-40, 40))
        pts.append((x, g.uniform(-700, 700) / abs(math.log(x)) if abs(math.log(x)) > 1e-3 else g.uniform(-50, 50)))
    def distance(x, y):
        with mp.workprec(200):
            v = mp.power(mpf(x), mpf(y))
            e = int(mp.floor(mp.log(v, 2)))
            unit = mpf(2) ** max(e - 52, -1074)
            fraction = v / unit - mp.floor(v / unit)
            return abs(fraction - mpf(0.5))
    scored = sorted(zip(parallel_map(distance, pts), pts))
    return [p for _, p in scored[:keep]]


def pow_points_double():
    pts = []
    for _ in range(1500):                                   # x quelconque, |y log x| < 700
        x = random_positive_double()
        lx = abs(math.log(x))
        if lx > 0:
            pts.append((x, rng.uniform(-1, 1) * 700 / lx))
    for _ in range(800):                                    # x près de 1, y grand
        x = 1 + math.copysign(2.0 ** -rng.uniform(1, 52), rng.choice((-1, 1)))
        pts.append((x, rng.uniform(-1, 1) * 700 / abs(math.log(x))))
    for _ in range(600):                                    # y entier, x quelconque de signe quelconque
        x = math.copysign(math.exp(rng.uniform(-5, 5)), rng.choice((-1, 1)))
        n = rng.randint(-int(700 / abs(math.log(abs(x)) or 1)) - 1, int(700 / abs(math.log(abs(x)) or 1)) + 1)
        n = max(-1000, min(1000, n))
        if n != 0 and abs(n * math.log(abs(x))) < 700:
            pts.append((x, float(n)))
    for y in (0.5, -0.5, 1 / 3, 2.0, 3.0, -1.0, -2.0, 1.5, 0.1):
        for _ in range(60):
            pts.append((math.exp(rng.uniform(-200, 200)), y))
    for _ in range(300):                                    # résultats sous-normaux
        x = math.exp(rng.uniform(-50, 50))
        if abs(math.log(x)) > 1e-3:
            pts.append((x, rng.uniform(-745, -708.5) / math.log(x)))
    pts += [(2.0, float(n)) for n in range(-1074, 1024, 41)]
    pts += [(10.0, float(n)) for n in range(-20, 23)] + [(4.0, 0.5), (8.0, 1 / 3), (0.25, -0.5)]
    pts += odd_power_midpoints(53, 200, 80000)                      # milieux exacts
    pts += [(3 * 2.0 ** -215, 5.0), (5 * 2.0 ** -215, 5.0), (3 * 2.0 ** -43, 25.0), (1023 * 2.0 ** -215, 5.0)]   # sous-normaux
    pts += [(4.0, 1.5), (9.0, 2.5), (2.0 ** 52 + 1, 1.0), (134217727.0, 2.0), (-134217727.0, 3.0)]
    pts += near_midpoint_pairs(40000, 150, 80001)
    return pts


def pow_points_float():
    pts = []
    for _ in range(800):
        x = random_positive_float()
        lx = abs(math.log(x))
        if lx > 0:
            pts.append((x, to_f32(rng.uniform(-1, 1) * 85 / lx)))
    for _ in range(300):
        x = math.copysign(to_f32(math.exp(rng.uniform(-3, 3))), rng.choice((-1, 1)))
        pts.append((x, float(rng.randint(-20, 20) or 1)))
    for _ in range(300):
        x = to_f32(1 + math.copysign(2.0 ** -rng.uniform(1, 23), rng.choice((-1, 1))))
        if x != 1:
            pts.append((x, to_f32(rng.uniform(-1, 1) * 85 / abs(math.log(x)))))
    pts += [(to_f32(x), y) for x, y in odd_power_midpoints(24, 100, 80002) if to_f32(x) == x and abs(x) < 3e38]
    return pts



def arrays():
    return [
        ("pow_double", pow_points_double(), pow_reference, round_double, ulp_double, hexd, "double"),
        ("pow_float", pow_points_float(), pow_reference, round_float, ulp_float, hexf, "float"),
    ]
