"""Outils communs des valeurs de référence des fonctions (une famille par module de ce dossier).

    uv run --no-project --with mpmath --with gmpy2 python \
        tools/elementary_functions/function_references.py FAMILLE FICHIER

Tout est calculé avec mpmath à 256 bits (ou plus, localement), puis arrondi au plus proche
(pair) en double ou en float ; chaque référence porte, en plus de l'arrondi correct, la position
exacte de la valeur entre deux flottants (en ulp), pour mesurer l'erreur de nos fonctions au
millième d'ulp près. Déterministe : chaque famille a sa graine (run()), ses points ne dépendent
que de son module. Non versionnées : CMake engendre chaque famille dans le dossier de build et
ne recalcule que celles dont le module (ou un module partagé) change.
"""

import math
import multiprocessing
import random
import struct
from pathlib import Path

from mpmath import mp, mpf

mp.prec = 256
ROOT = Path(__file__).resolve().parents[3]
HEADER = "// ENGENDRÉ par tools/elementary_functions/references/{}.py — ne pas modifier à la main.\n"


def round_double(v):
    """Arrondi au plus proche (pair) de v en double ; ±inf au-delà."""
    if v == 0:
        return 0.0
    limit = mpf(2) ** 1024 * (1 - mpf(2) ** -54)          # DBL_MAX + ulp/2
    if abs(v) >= limit:
        return math.copysign(math.inf, float(v))
    guess = float(v)
    best = None
    for c in (math.nextafter(guess, -math.inf), guess, math.nextafter(guess, math.inf)):
        if math.isinf(c):
            continue
        d = abs(mpf(c) - v)
        if best is None or d < best[0] or (d == best[0] and _even_double(c)):
            best = (d, c)
    return best[1]


def _even_double(c):
    return struct.unpack("<Q", struct.pack("<d", c))[0] % 2 == 0


def to_f32_safe(x):
    return to_f32(x) if abs(x) < 3e38 else math.inf


def to_f32(x):
    return struct.unpack("<f", struct.pack("<f", x))[0]


def f32_bits(f):
    return struct.unpack("<I", struct.pack("<f", f))[0]


def f32_from_bits(b):
    return struct.unpack("<f", struct.pack("<I", b))[0]


def next_f32(f, up):
    """Float voisin de f (f fini), vers le haut ou vers le bas."""
    if f == 0:
        return f32_from_bits(1) if up else -f32_from_bits(1)
    b = f32_bits(f)
    if (f > 0) == up:
        b += 1
    else:
        b -= 1
    return f32_from_bits(b)


FLT_MAX = f32_from_bits(0x7F7FFFFF)


def round_float(v):
    """Arrondi au plus proche (pair) de v en float ; ±inf au-delà."""
    if v == 0:
        return 0.0
    limit = mpf(2) ** 128 * (1 - mpf(2) ** -25)           # FLT_MAX + ulp/2
    if abs(v) >= limit:
        return math.copysign(math.inf, float(v))
    guess = to_f32(float(v)) if abs(float(v)) <= FLT_MAX else math.copysign(FLT_MAX, float(v))
    best = None
    for c in (next_f32(guess, False), guess, next_f32(guess, True)):
        if math.isinf(c):
            continue
        d = abs(mpf(c) - v)
        if best is None or d < best[0] or (d == best[0] and f32_bits(c) % 2 == 0):
            best = (d, c)
    return best[1]


def ulp_double(c):
    return math.ulp(c)


def ulp_float(c):
    a = abs(c)
    return next_f32(a, True) - a


def hexd(x):
    if x == 0:
        return "-0.0" if math.copysign(1, x) < 0 else "0.0"
    return float.hex(x)


def hexf(x):
    return hexd(x) + "f" if x != 0 else ("-0.0f" if math.copysign(1, x) < 0 else "0.0f")


rng = random.Random(20261116)                                # réensemencé par famille dans run()


def random_positive_double():
    while True:
        b = rng.getrandbits(63)
        if 0 < b < 0x7FF0000000000000:
            return struct.unpack("<d", struct.pack("<Q", b))[0]


def random_positive_float():
    while True:
        b = rng.getrandbits(31)
        if 0 < b < 0x7F800000:
            return f32_from_bits(b)


_parallel_f = None


def _parallel_call(args):
    # Tuple brut : dépicler un mpf l'arrondirait à la précision courante (256 bits), or les
    # références à 320 ou 400 bits en ont besoin de tous.
    return _parallel_f(*args)._mpf_


def parallel_map(f, argsets):
    """[f(*a) for a in argsets], sur tous les cœurs (fork : f peut être une fonction locale).
    Résultats identiques au calcul séquentiel, dans le même ordre."""
    global _parallel_f
    argsets = list(argsets)
    if len(argsets) < 64:
        return [mpf(f(*a)) for a in argsets]
    _parallel_f = f
    with multiprocessing.get_context("fork").Pool() as pool:
        raw = pool.map(_parallel_call, argsets, chunksize=1)               # points triés : coûts groupés
    return [mp.make_mpf(v) for v in raw]


def near_midpoints(f, sample, count, keep):
    """Les points x dont f(x) est le plus proche d'un milieu de deux doubles, parmi count tirages
    sample(g) : ils exercent la voie précise de l'arrondi correct (méthode de Ziv). Générateur
    à part, d'après count et keep : les points des autres fonctions ne bougent pas."""
    g = random.Random(count * 1000 + keep)
    xs = [sample(g) for _ in range(count)]
    def distance(x):
        with mp.workprec(160):
            v = f(mpf(x))
            if v == 0 or not mp.isfinite(v):
                return mpf(1)
            e = int(mp.floor(mp.log(abs(v), 2)))
            unit = mpf(2) ** max(e - 52, -1074)
            fraction = abs(v) / unit - mp.floor(abs(v) / unit)
            return abs(fraction - mpf(0.5))
    scored = sorted(zip(parallel_map(distance, [(x,) for x in xs]), xs))
    return [x for _, x in scored[:keep]]


def write_references(name, xs, f, rounder, ulp, fmt, ctype):
    lines = [f"    // {name} : x, arrondi correct de f(x), position exacte de f(x) en ulp\n",
             f"    inline constexpr reference<{ctype}> {name}[] = {{\n"]
    kept = 0
    xs = sorted(set(xs))
    for x, exact in zip(xs, parallel_map(lambda v: f(mpf(v)), [(x,) for x in xs])):
        cr = rounder(exact)
        if math.isinf(cr) or cr == 0:
            continue
        offset = float((exact - mpf(cr)) / mpf(ulp(cr)))
        lines.append(f"        {{{fmt(x)}, {fmt(cr)}, {offset!r}}},\n")
        kept += 1
    lines.append("    };\n\n")
    return "".join(lines), kept


def write_references2(name, pts, f, rounder, ulp, fmt, ctype):
    lines = [f"    // {name} : x, y, arrondi correct de f(x, y), position exacte en ulp\n",
             f"    inline constexpr reference2<{ctype}> {name}[] = {{\n"]
    kept = 0
    pts = sorted(set(pts))
    for (x, y), exact in zip(pts, parallel_map(f, pts)):
        cr = rounder(exact)
        if math.isinf(cr) or cr == 0:
            continue
        offset = float((exact - mpf(cr)) / mpf(ulp(cr)))
        lines.append(f"        {{{fmt(x)}, {fmt(y)}, {fmt(cr)}, {offset!r}}},\n")
        kept += 1
    lines.append("    };\n\n")
    return "".join(lines), kept


def write_references3(name, pts, f, rounder, ulp, fmt, ctype):
    lines = [f"    // {name} : a, b, x, arrondi correct de f(a, b, x), position exacte en ulp\n",
             f"    inline constexpr reference3<{ctype}> {name}[] = {{\n"]
    kept = 0
    pts = sorted(set(pts))
    for (a, b, x), exact in zip(pts, parallel_map(f, pts)):
        cr = rounder(exact)
        if math.isinf(cr) or cr == 0:
            continue
        offset = float((exact - mpf(cr)) / mpf(ulp(cr)))
        lines.append(f"        {{{fmt(a)}, {fmt(b)}, {fmt(x)}, {fmt(cr)}, {offset!r}}},\n")
        kept += 1
    lines.append("    };\n\n")
    return "".join(lines), kept



def run(family, arrays, output):
    """Écrit l'en-tête de la famille : les tableaux de arrays() (nom, points, f, arrondi, ulp,
    format, type) ; points simples, ou couples, ou triplets. Les structures reference,
    reference2 et reference3 sont définies par l'en-tête commun (CMakeLists.txt)."""
    rng.seed(f"wsl::functions/{family}")
    out = [HEADER.format(family), "#pragma once\n\n", "namespace reference_data\n{\n"]
    count = 0
    for name, pts, f, rounder, ulp, fmt, ctype in arrays():
        pts = list(pts)
        arity = len(pts[0]) if isinstance(pts[0], tuple) else 1
        writer = {1: write_references, 2: write_references2, 3: write_references3}[arity]
        text, kept = writer(name, pts, f, rounder, ulp, fmt, ctype)
        out.append(text)
        count += kept
    out.append("}\n")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(out))
    print(f"{count} points de référence, famille {family} : {output}")
