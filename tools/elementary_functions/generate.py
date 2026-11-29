#!/usr/bin/env python3
"""Engendre les tables des en-têtes de elementary_functions et special_functions.

    uv run --no-project --with mpmath --with gmpy2 python tools/elementary_functions/generate.py --tables

Tables versionnées : la bibliothèque en a besoin. Tout est calculé avec mpmath à 256 bits (ou
plus, localement), puis arrondi au plus proche (pair) en double : les constantes des en-têtes
sont les arrondis corrects des valeurs exactes. Les valeurs de référence des tests sont à part
(function_references.py, une famille par module de references/).

Fichiers engendrés (à ne pas modifier à la main) :
    include/wsl/elementary_functions/detail/exponential_tables.hpp
    include/wsl/elementary_functions/detail/trigonometric_tables.hpp
    include/wsl/special_functions/detail/erf_tables.hpp
    include/wsl/special_functions/detail/gamma_tables.hpp
    include/wsl/special_functions/detail/digamma_tables.hpp
    include/wsl/special_functions/detail/incomplete_gamma_tables.hpp
    include/wsl/special_functions/detail/bessel_tables.hpp
"""

from fractions import Fraction

from mpmath import mp, mpf

from references.common import ROOT, hexd, round_double
from references.exact import erfc_inverse_exact
from references.parameters import (ERF_SMALL, ERFC_SPLIT, EXP_BITS, EXP_N, LGAMMA_FIRST, LGAMMA_LAST, LOG_BITS,
                                   LOG_FIRST, LOG_LAST, erfc_pieces)

HEADER = "// ENGENDRÉ par tools/elementary_functions/generate.py — ne pas modifier à la main.\n"


# ---------------------------------------------------------------------------
# Arrondis
# ---------------------------------------------------------------------------

def double_double(v):
    hi = round_double(v)
    return hi, round_double(v - mpf(hi))


def truncated(v, bits_kept):
    """v arrondi à `bits_kept` bits significatifs (valeur exacte, en mpf)."""
    e = int(mp.floor(mp.log(abs(v), 2)))
    scale = mpf(2) ** (bits_kept - 1 - e)
    return mp.nint(v * scale) / scale


# ---------------------------------------------------------------------------
# Tables des en-têtes
# ---------------------------------------------------------------------------

LOG_QUANTUM = 42                  # log(c)_hi multiple de 2^-42, comme e·ln2_hi


def tables():
    ln2 = mp.log(2)
    out = [HEADER, "#pragma once\n\n#include <wsl/modes.hpp>\n\n",
           "// Constantes et tables de exp et log (voir elementary.hpp pour leur usage).\n",
           "// Chaque valeur est l'arrondi correct de la valeur exacte ; les paires\n",
           "// (hi, lo) sont des double-double : hi + lo vaut la valeur à 2^-106 près.\n\n",
           "namespace wsl::inline WSL_DEFAULTS::elementary_functions::detail\n{\n"]

    # exp : x = k ln2/N + r. k ln2/N doit être exact pour |k| < 2^18 : hi sur 35 bits.
    ln2_n_hi = truncated(ln2 / EXP_N, 35)
    out += [f"    inline constexpr int exp_table_bits = {EXP_BITS};\n",
            f"    inline constexpr double exp_inv_ln2_n = {hexd(round_double(EXP_N / ln2))};   // N / ln 2\n",
            f"    inline constexpr double exp_ln2_n_hi = {hexd(float(ln2_n_hi))};     // ln 2 / N, 35 bits\n",
            f"    inline constexpr double exp_ln2_n_lo = {hexd(round_double(ln2 / EXP_N - ln2_n_hi))};\n\n",
            "    // 2^(j/N) pour j = 0 … N-1.\n",
            "    inline constexpr double exp_table[][2] = {\n"]
    for j in range(EXP_N):
        hi, lo = double_double(mpf(2) ** (mpf(j) / EXP_N))
        out.append(f"        {{{hexd(hi)}, {hexd(lo)}}},\n")
    out.append("    };\n\n")

    # log : x = 2^e z, z = c (1 + r), c = j / 512. e ln2_hi doit être exact pour |e| < 2^11,
    # et e ln2_hi + log(c)_hi aussi : les deux sont des multiples de 2^-42 (ln2_hi a 42
    # bits significatifs, d'exposant -1), et leur somme reste sous 2^10.
    ln2_hi = truncated(ln2, 42)
    assert ln2_hi * 2 ** LOG_QUANTUM == mp.nint(ln2_hi * 2 ** LOG_QUANTUM)
    out += [f"    inline constexpr int log_table_bits = {LOG_BITS};\n",
            f"    inline constexpr int log_table_first = {LOG_FIRST};\n",
            f"    inline constexpr double log_ln2_hi = {hexd(float(ln2_hi))};     // ln 2, 42 bits\n",
            f"    inline constexpr double log_ln2_lo = {hexd(round_double(ln2 - ln2_hi))};\n\n",
            f"    // Pour c = j / {2 ** LOG_BITS}, j = {LOG_FIRST} … {LOG_LAST} : ln(c) = hi + lo, hi multiple de\n",
            f"    // 2^-{LOG_QUANTUM} (d'où e ln2_hi + hi exact), lo l'arrondi du reste ; puis 1/c arrondi.\n",
            "    inline constexpr double log_table[][3] = {\n"]
    for j in range(LOG_FIRST, LOG_LAST + 1):
        c = mpf(j) / 2 ** LOG_BITS
        exact = mp.log(c)
        hi = float(mp.nint(exact * 2 ** LOG_QUANTUM) / 2 ** LOG_QUANTUM)
        lo = round_double(exact - mpf(hi))
        out.append(f"        {{{hexd(hi)}, {hexd(lo)}, {hexd(round_double(1 / c))}}},   // j = {j}\n")
    out.append("    };\n\n")

    # Constantes en double-double : ln 2 (exp2), 1/ln 2 (log2), 1/ln 10 (log10).
    out.append("    // Constantes en double-double (hi + lo).\n")
    for name, value in (("ln2", ln2), ("inv_ln2", 1 / ln2), ("inv_ln10", 1 / mp.log(10))):
        hi, lo = double_double(value)
        out.append(f"    inline constexpr double {name}_hi = {hexd(hi)};\n")
        out.append(f"    inline constexpr double {name}_lo = {hexd(lo)};\n")

    # ln 2 en virgule fixe pour la voie précise de l'arrondi correct (Ziv) : floor(ln2 · 2^1024),
    # en 16 mots de 64 bits, du plus fort au plus faible (ln 2 = Σ w_i 2^(-64(i+1)), tronqué).
    # ln 10 = 2 + Σ w_i 2^(-64(i+1)) de même (partie entière à part).
    for name, value, integer in (("ln2", lambda: mp.log(2), 0), ("ln10", lambda: mp.log(10), 2)):
        with mp.workprec(1200):
            bits = int(mp.floor((value() - integer) * mpf(2) ** 1024))
        words = [(bits >> (64 * (15 - i))) & (2 ** 64 - 1) for i in range(16)]
        out.append(f"\n    // {name} − {integer} tronqué à 2^-1024, en mots de 64 bits du plus fort au plus faible.\n")
        out.append(f"    inline constexpr unsigned long long {name}_words[16] = {{\n")
        for i in range(0, 16, 4):
            out.append("        " + " ".join(f"0x{w:016x}ull," for w in words[i:i + 4]) + "\n")
        out.append("    };\n")
    out.append("}\n")
    return "".join(out)


TRIG_BITS = 6                     # tables aux points c = i / 64
SINCOS_LAST = 52                  # |r| <= π/4 + ε  ⇒  i = round(64 |r|) <= 51
ATAN_LAST = 64                    # v dans [0, 1]
TWO_OVER_PI_WORDS = 21            # bits de 2/π nécessaires jusqu'aux plus grands doubles


def trig_tables():
    out = [HEADER, "#pragma once\n\n#include <wsl/modes.hpp>\n\n#include <cstdint>\n\n",
           "// Constantes et tables de sin, cos, tan, atan, atan2 (voir trigonometric.hpp).\n\n",
           "namespace wsl::inline WSL_DEFAULTS::elementary_functions::detail\n{\n"]
    half_pi = mp.pi / 2
    # π/2 en cinq morceaux de 33 bits : k · morceau est exact pour |k| < 2^20.
    parts, rest = [], half_pi
    for _ in range(5):
        part = truncated(rest, 33)
        parts.append(part)
        rest -= part
    out.append("    // π/2 = pio2_1 + … + pio2_5 à 2^-165 près, chaque morceau sur 33 bits.\n")
    for n, v in enumerate(parts, start=1):
        out.append(f"    inline constexpr double pio2_{n} = {hexd(float(v))};\n")
    out.append(f"    inline constexpr double inv_pio2 = {hexd(round_double(2 / mp.pi))};   // 2/π\n\n")
    out.append("    // Constantes en double-double, et arrondis de π/4 et 3π/4.\n")
    for name, v in (("pi", mp.pi), ("pio2", half_pi)):
        hi, lo = double_double(v)
        out.append(f"    inline constexpr double {name}_hi = {hexd(hi)};\n    inline constexpr double {name}_lo = {hexd(lo)};\n")
    out.append(f"    inline constexpr double pio4 = {hexd(round_double(mp.pi / 4))};\n")
    out.append(f"    inline constexpr double three_pio4 = {hexd(round_double(3 * mp.pi / 4))};\n\n")

    # 2/π en mots de 64 bits, précédés d'un mot nul : le bit i (i >= 1) de 2/π est le
    # bit (i − 1 + 64) de la suite, compté depuis le poids fort du premier mot.
    # À calculer bien au-delà des 256 bits de travail : la table en compte 1344.
    with mp.workprec(64 * TWO_OVER_PI_WORDS + 256):
        scaled = int(mp.floor((2 / mp.pi) * mpf(2) ** (64 * TWO_OVER_PI_WORDS)))
    words = [0] + [(scaled >> (64 * (TWO_OVER_PI_WORDS - 1 - w))) & (2 ** 64 - 1) for w in range(TWO_OVER_PI_WORDS)]
    out.append(f"    // Bits de 2/π, {64 * TWO_OVER_PI_WORDS} après la virgule, précédés d'un mot nul (Payne–Hanek).\n")
    out.append("    inline constexpr std::uint64_t two_over_pi_bits[] = {\n")
    for w in words:
        out.append(f"        0x{w:016x},\n")
    out.append("    };\n\n")
    # Voie précise de l'arrondi correct (Ziv) : 2/π sur 40 mots (2560 bits, réduction des plus
    # grands doubles à 1008 bits de fraction près) et π/2 − 1 sur 16 mots, du plus fort au plus
    # faible, tronqués.
    with mp.workprec(64 * 40 + 256):
        long_bits = int(mp.floor((2 / mp.pi) * mpf(2) ** (64 * 40)))
        half_pi_bits = int(mp.floor((mp.pi / 2 - 1) * mpf(2) ** 1024))
    out.append("    // 2/π tronqué à 2^-2560, en mots de 64 bits du plus fort au plus faible.\n")
    out.append("    inline constexpr std::uint64_t two_over_pi_words[40] = {\n")
    for i in range(0, 40, 4):
        out.append("        " + " ".join(f"0x{(long_bits >> (64 * (39 - j))) & (2 ** 64 - 1):016x}," for j in range(i, i + 4)) + "\n")
    out.append("    };\n")
    out.append("    // π/2 − 1 tronqué à 2^-1024, de même.\n")
    out.append("    inline constexpr std::uint64_t half_pi_words[16] = {\n")
    for i in range(0, 16, 4):
        out.append("        " + " ".join(f"0x{(half_pi_bits >> (64 * (15 - j))) & (2 ** 64 - 1):016x}," for j in range(i, i + 4)) + "\n")
    out.append("    };\n\n")

    out.append(f"    // Pour c = i / {2 ** TRIG_BITS}, i = 0 … {SINCOS_LAST} : sin(c) = hi + lo, cos(c) = hi + lo.\n")
    out.append("    inline constexpr double sincos_table[][4] = {\n")
    for i in range(SINCOS_LAST + 1):
        c = mpf(i) / 2 ** TRIG_BITS
        sh, sl = double_double(mp.sin(c))
        ch, cl = double_double(mp.cos(c))
        out.append(f"        {{{hexd(sh)}, {hexd(sl)}, {hexd(ch)}, {hexd(cl)}}},   // i = {i}\n")
    out.append("    };\n\n")
    out.append(f"    // Pour c = i / {2 ** TRIG_BITS}, i = 0 … {ATAN_LAST} : atan(c) = hi + lo.\n")
    out.append("    inline constexpr double atan_table[][2] = {\n")
    for i in range(ATAN_LAST + 1):
        hi, lo = double_double(mp.atan(mpf(i) / 2 ** TRIG_BITS))
        out.append(f"        {{{hexd(hi)}, {hexd(lo)}}},   // i = {i}\n")
    out.append("    };\n}\n")
    return "".join(out)


ERF_SMALL_TERMS = 10              # termes de la série (reste < 2^-66)
ERFC_DEGREE = 15                  # degré de Taylor de F par morceau


def erfc_factor(x):
    """F(x) = e^{x²} erfc(x), lisse et lentement variable."""
    return mp.exp(x * x) * mp.erfc(x)


def erfc_factor_taylor(c, degree):
    """Coefficients de Taylor de F en c, par F' = 2xF − 2/√π : (k+1) f_{k+1} = 2c f_k + 2 f_{k−1}.
    La récurrence amplifie l'erreur de f_0 d'un facteur e^{c²} (jusqu'à 2^1131) : on
    la conduit à 1 700 bits."""
    with mp.workprec(1700):
        c = mpf(c)
        f = [erfc_factor(c)]
        f.append(2 * c * f[0] - 2 / mp.sqrt(mp.pi))
        for k in range(1, degree):
            f.append((2 * c * f[k] + 2 * f[k - 1]) / (k + 1))
        return [+v for v in f]


def erf_tables():
    out = [HEADER, "#pragma once\n\n#include <wsl/modes.hpp>\n\n",
           "// Constantes et tables de erf et erfc (voir error_function.hpp).\n\n",
           "namespace wsl::inline WSL_DEFAULTS::special_functions::detail\n{\n"]
    hi, lo = double_double(2 / mp.sqrt(mp.pi))
    out.append(f"    inline constexpr double two_over_sqrt_pi_hi = {hexd(hi)};\n")
    out.append(f"    inline constexpr double two_over_sqrt_pi_lo = {hexd(lo)};\n\n")
    out.append(f"    // erf(x) = (2/√π) x (1 + x² Q(x²)) pour |x| < {ERF_SMALL} : Q(u) = Σ q_n u^(n−1),\n")
    out.append("    // q_n = (−1)^n / (n! (2n + 1)).\n")
    out.append("    inline constexpr double erf_small_q[] = {\n")
    for n in range(1, ERF_SMALL_TERMS + 1):
        q = mpf((-1) ** n) / (mp.factorial(n) * (2 * n + 1))
        out.append(f"        {hexd(round_double(q))},\n")
    out.append("    };\n")
    q1_hi, q1_lo = double_double(mpf(-1) / 3)
    out.append(f"    inline constexpr double erf_small_q1_lo = {hexd(q1_lo)};      // −1/3 − q_1\n\n")
    pieces = erfc_pieces()
    out.append(f"    inline constexpr int erfc_degree = {ERFC_DEGREE};\n")
    out.append(f"    inline constexpr int erfc_fine_pieces = {sum(1 for c, h in pieces if c < ERFC_SPLIT)};\n\n")
    out.append("    // F(x) = e^{x²} erfc(x) par morceaux : F(c + t) = Σ a_k t^k. Par ligne :\n")
    out.append("    // a_0 (hi, lo), a_1 (hi, lo), a_2 … a_15. Morceaux de largeur 1/8 de 1/4 à 4,\n")
    out.append("    // puis de largeur 1/2 jusqu'à 28 ; c au milieu.\n")
    out.append("    inline constexpr double erfc_table[][4 + erfc_degree - 1] = {\n")
    for c, half in pieces:
        a = erfc_factor_taylor(c, ERFC_DEGREE)
        # Reste de Taylor vérifié sur l'intervalle.
        worst = 0
        for step in range(-16, 17):
            t = mpf(half) * step / 16
            approx = sum(a[k] * t ** k for k in range(ERFC_DEGREE + 1))
            worst = max(worst, abs(approx / erfc_factor(mpf(c) + t) - 1))
        assert worst < mpf(2) ** -66, (c, worst)
        a0, a0l = double_double(a[0])
        a1, a1l = double_double(a[1])
        row = [a0, a0l, a1, a1l] + [round_double(v) for v in a[2:]]
        out.append("        {" + ", ".join(hexd(v) for v in row) + f"}},   // c = {c}\n")
    out.append("    };\n\n")
    out.append(erf_inverse_tables())
    out.append("}\n")
    return "".join(out)


ERFINV_CENTRAL_DEGREE = 14
ERFINV_TAIL_DEGREE = 12
ERFINV_TAIL_CUTS = [None, 3.2, 4.5, 7.0, 12.0, 20.0, None]   # bornes en s = √w ; extrêmes calculés


def erf_inverse_tables():
    """Approximation initiale de erf⁻¹(y) = y P, à 2^-35 près : P(w) au centre, P(√w) dans les queues,
    w = −log((1 − y)(1 + y)), chaque polynôme ajusté (Tchebychev) en u dans [−1, 1]."""
    out = []
    hi, lo = double_double(mp.sqrt(mp.pi) / 2)
    out.append(f"    inline constexpr double half_sqrt_pi_hi = {hexd(hi)};\n")
    out.append(f"    inline constexpr double half_sqrt_pi_lo = {hexd(lo)};\n\n")
    with mp.workprec(120):
        def central(u):
            w = (u + 1) * mpf(5) / 2
            y = mp.sqrt(-mp.expm1(-w))
            return mp.erfinv(y) / y if y != 0 else mp.sqrt(mp.pi) / 2
        coefficients, error = mp.chebyfit(central, [mpf(-1), mpf(1)], ERFINV_CENTRAL_DEGREE + 1, error=True)
        assert error < mpf(2) ** -34, error
        out.append("    // Centre : w dans [0, 5], u = (w − 5/2)/(5/2) ; coefficients du degré le plus haut.\n")
        out.append("    inline constexpr double erfinv_central[] = {\n")
        out += [f"        {hexd(round_double(c))},\n" for c in coefficients]
        out.append("    };\n\n")

        def tail(s):
            q = mp.exp(-s * s)
            z = q / (1 + mp.sqrt(1 - q))
            return erfc_inverse_exact(z) / (1 - z)
        cuts = list(ERFINV_TAIL_CUTS)
        cuts[0] = mp.sqrt(5)
        cuts[-1] = mp.sqrt(mp.log(2) * 1075)
        out.append("    // Queues : s = √w dans [√5, √(1075 ln 2)], six morceaux [a, b], u = (s − m)/h.\n")
        out.append("    inline constexpr double erfinv_tail_bounds[] = {")
        out.append(", ".join(hexd(round_double(c)) for c in cuts) + "};\n")
        out.append("    inline constexpr double erfinv_tail[][%d] = {\n" % (ERFINV_TAIL_DEGREE + 1))
        for a, b in zip(cuts, cuts[1:]):
            a, b = mpf(round_double(a)), mpf(round_double(b))
            mid, half = (a + b) / 2, (b - a) / 2
            coefficients, error = mp.chebyfit(lambda u: tail(mid + half * u), [mpf(-1), mpf(1)],
                                               ERFINV_TAIL_DEGREE + 1, error=True)
            assert error / abs(tail(a)) < mpf(2) ** -35, (a, b, error)
            out.append("        {" + ", ".join(hexd(round_double(c)) for c in coefficients) + "},\n")
        out.append("    };\n")
    return "".join(out)


LGAMMA_DEGREE = 26
LGAMMA_WIDE = {8: (7, 9), 16: (15, 17)}  # zéros 1 et 2 : leur morceau couvre aussi les voisins
STIRLING_TERMS = 10


def gamma_tables():
    out = [HEADER, "#pragma once\n\n#include <wsl/modes.hpp>\n\n",
           "// Constantes et tables de lgamma et tgamma (voir gamma.hpp).\n\n",
           "namespace wsl::inline WSL_DEFAULTS::special_functions::detail\n{\n"]
    for name, v in (("log_pi", mp.log(mp.pi)), ("half_log_two_pi", mp.log(2 * mp.pi) / 2)):
        hi, lo = double_double(v)
        out.append(f"    inline constexpr double {name}_hi = {hexd(hi)};\n    inline constexpr double {name}_lo = {hexd(lo)};\n")
    out.append("\n    // Stirling : lgamma(x) = (x − 1/2) log x − x + log(2π)/2 + Σ B_2k / (2k (2k − 1) x^(2k−1)).\n")
    out.append("    inline constexpr double stirling[] = {\n")
    for k in range(1, STIRLING_TERMS + 1):
        out.append(f"        {hexd(round_double(mp.bernoulli(2 * k) / (2 * k * (2 * k - 1))))},\n")
    out.append("    };\n\n")
    out.append(f"    inline constexpr int lgamma_first = {LGAMMA_FIRST};\n")
    out.append(f"    inline constexpr int lgamma_degree = {LGAMMA_DEGREE};\n\n")
    out.append("    // lgamma(c + t) = Σ a_k t^k pour c = k/8, |t| <= 1/16 : a_0 = lgamma(c), a_1 = ψ(c),\n")
    out.append("    // a_k = ψ^(k−1)(c)/k!. Par ligne : a_0, a_1, a_2 (hi, lo chacun), a_3 … a_26. Les centres\n")
    out.append("    // 1 et 2, zéros de lgamma, donnent a_0 = 0 exactement ; leurs morceaux s'étendent à\n")
    out.append("    // |t| <= 3/16 (k = 7 à 9 et 15 à 17) : près d'un zéro, partir d'un centre voisin\n")
    out.append("    // annulerait a_0 contre a_1 t et grossirait les erreurs d'arrondi.\n")
    out.append("    inline constexpr double lgamma_table[][6 + lgamma_degree - 2] = {\n")
    for k in range(LGAMMA_FIRST, LGAMMA_LAST + 1):
        c = mpf(k) / 8
        a = [mp.loggamma(c), mp.digamma(c)] + [mp.polygamma(n - 1, c) / mp.factorial(n) for n in range(2, LGAMMA_DEGREE + 1)]
        half = mpf(3) / 16 if k in LGAMMA_WIDE else mpf(1) / 16
        worst = 0
        for step in range(-16, 17):
            t = half * step / 16
            exact = mp.loggamma(c + t)
            if exact != 0:
                approx = sum(a[n] * t ** n for n in range(LGAMMA_DEGREE + 1))
                worst = max(worst, abs(approx - exact) / abs(exact))
        assert worst < mpf(2) ** -66, (k, worst)
        a0, a0l = double_double(a[0])
        a1, a1l = double_double(a[1])
        a2, a2l = double_double(a[2])
        row = [a0, a0l, a1, a1l, a2, a2l] + [round_double(v) for v in a[3:]]
        out.append("        {" + ", ".join(hexd(v) for v in row) + f"}},   // c = {k}/8\n")
    out.append("    };\n}\n")
    return "".join(out)


DIGAMMA_ROOT_DEGREE = 24
DIGAMMA_ROOT_HALF_WIDTH = mpf(1) / 8
DIGAMMA_ASYMPTOTIC_FROM = 10
DIGAMMA_ASYMPTOTIC_TERMS = 14


def digamma_tables():
    out = [HEADER, "#pragma once\n\n#include <wsl/modes.hpp>\n\n",
           "// Constantes et tables de digamma (voir gamma.hpp).\n\n",
           "namespace wsl::inline WSL_DEFAULTS::special_functions::detail\n{\n"]
    root = mp.findroot(mp.digamma, mpf("1.4616321449683623"))
    r1 = round_double(root)
    r2 = round_double(root - mpf(r1))
    r3 = round_double(root - mpf(r1) - mpf(r2))
    out.append("    // x₀, zéro positif de ψ, en trois parties.\n")
    out.append(f"    inline constexpr double digamma_root_hi = {hexd(r1)};\n")
    out.append(f"    inline constexpr double digamma_root_lo = {hexd(r2)};\n")
    out.append(f"    inline constexpr double digamma_root_lo2 = {hexd(r3)};\n\n")
    gamma_hi, gamma_lo = double_double(mp.euler)
    out.append(f"    inline constexpr double euler_gamma_hi = {hexd(gamma_hi)};\n")
    out.append(f"    inline constexpr double euler_gamma_lo = {hexd(gamma_lo)};\n\n")
    # Taylor autour de x₀ : ψ(x₀ + t) = Σ_{k>=1} c_k t^k, c_k = ψ^(k)(x₀)/k!.
    c = [None] + [mp.polygamma(k, root) / mp.factorial(k) for k in range(1, DIGAMMA_ROOT_DEGREE + 1)]
    worst = 0
    for step in range(-32, 33):
        t = DIGAMMA_ROOT_HALF_WIDTH * step / 32
        if t == 0:
            continue
        exact = mp.digamma(root + t)
        approx = sum(c[k] * t ** k for k in range(1, DIGAMMA_ROOT_DEGREE + 1))
        worst = max(worst, abs(approx - exact) / abs(exact))
    assert worst < mpf(2) ** -66, worst
    out.append(f"    inline constexpr int digamma_root_degree = {DIGAMMA_ROOT_DEGREE};\n")
    out.append(f"    inline constexpr double digamma_root_half_width = {hexd(float(DIGAMMA_ROOT_HALF_WIDTH))};\n")
    out.append("    // ψ(x₀ + t) = Σ c_k t^k, |t| <= 1/8 (reste < 2^-66 relativement) : c_1, c_2 en\n")
    out.append("    // double-double (hi, lo), puis c_3 … c_24.\n")
    row = list(double_double(c[1])) + list(double_double(c[2])) + [round_double(v) for v in c[3:]]
    out.append("    inline constexpr double digamma_root_taylor[] = {\n")
    out += [f"        {hexd(v)},\n" for v in row]
    out.append("    };\n\n")
    # Développement asymptotique : ψ(y) = log y − 1/(2y) − Σ_{k>=1} B_2k / (2k y^(2k)).
    y = mpf(DIGAMMA_ASYMPTOTIC_FROM)
    k = DIGAMMA_ASYMPTOTIC_TERMS + 1
    rest = abs(mp.bernoulli(2 * k) / (2 * k) / y ** (2 * k)) / mp.digamma(y)
    assert rest < mpf(2) ** -66, rest
    out.append(f"    inline constexpr double digamma_asymptotic_from = {hexd(float(y))};\n")
    out.append("    // B_2k / (2k), k = 1 … ; ψ(y) = log y − 1/(2y) − Σ c_k y^(−2k) pour y >= 10\n")
    out.append("    // (reste < 2^-66 relativement).\n")
    out.append("    inline constexpr double digamma_asymptotic[] = {\n")
    out += [f"        {hexd(round_double(mp.bernoulli(2 * j) / (2 * j)))},\n" for j in range(1, DIGAMMA_ASYMPTOTIC_TERMS + 1)]
    out.append("    };\n}\n")
    return "".join(out)


# Gamma incomplète : développement uniforme de Temme (DLMF 8.12) et lgamma(1 + a).
TEMME_FROM = 50                                 # a >= 50 et |η| <= 1
TEMME_ETA = 1
TEMME_TERMS = 12                                # c_0 … c_12 (reste < 2^-78 mesuré, a >= 50)
TEMME_SERIES_DEGREE = 60                        # degré des séries exactes en η
LGAMMA1P_TERMS = 40                             # lgamma(1 + a) = Σ_{k>=1} l_k a^k, 0 < a < 1/4


def _series_mul(a, b, n):
    r = [Fraction(0)] * (n + 1)
    for i, x in enumerate(a[:n + 1]):
        if x:
            for j, y in enumerate(b[:n + 1 - i]):
                r[i + j] += x * y
    return r


def _series_inv(a, n):
    r = [Fraction(0)] * (n + 1)
    r[0] = 1 / a[0]
    for k in range(1, n + 1):
        r[k] = -sum(a[j] * r[k - j] for j in range(1, min(k, len(a) - 1) + 1)) / a[0]
    return r


def temme_coefficients():
    """c_k(η) = Σ_n d_kn η^n, en rationnels exacts (DLMF 8.12.8–8.12.10)."""
    M = TEMME_SERIES_DEGREE
    # η = μ √(2 f(μ)/μ²), μ = λ − 1, f(μ) = μ − ln(1 + μ) ; série g(μ)/μ, puis réversion μ = η m(η).
    h = [Fraction(2 * (-1) ** j, j) for j in range(2, M + 3)]
    gm = [Fraction(0)] * (M + 1)
    gm[0] = Fraction(1)
    for k in range(1, M + 1):
        gm[k] = (h[k] - sum(gm[j] * gm[k - j] for j in range(1, k))) / 2
    m = [Fraction(1)] + [Fraction(0)] * M
    for _ in range(M + 1):
        mu = [Fraction(0)] + m[:M]
        comp = [Fraction(0)] * (M + 1)
        power = [Fraction(1)] + [Fraction(0)] * M
        for k in range(M + 1):
            if gm[k]:
                for i in range(M + 1):
                    comp[i] += gm[k] * power[i]
            power = _series_mul(power, mu, M)
        new = _series_inv(comp, M)
        if new == m:
            break
        m = new
    # g_k : Γ(z) ~ e^{−z} z^z √(2π/z) Σ g_k z^{−k}, Σ g_k t^k = exp(Σ_j B_2j t^(2j−1) / (2j (2j − 1))).
    K = TEMME_TERMS
    st = [Fraction(0)] * (K + 1)
    for j in range(1, K // 2 + 2):
        if 2 * j - 1 <= K:
            num, den = mp.bernfrac(2 * j)
            st[2 * j - 1] = Fraction(int(num), int(den)) / (2 * j * (2 * j - 1))
    g = [Fraction(1)] + [Fraction(0)] * K
    ds = [(k + 1) * st[k + 1] for k in range(K)]
    for k in range(1, K + 1):
        g[k] = sum(ds[j] * g[k - 1 - j] for j in range(k)) / k
    im = _series_inv(m, M)
    c = [[im[k + 1] for k in range(M)]]                     # c_0 = (1/m − 1)/η
    for k in range(1, K + 1):
        prev = c[-1]
        d = [(i + 1) * prev[i + 1] for i in range(len(prev) - 1)]
        num = [d[i] + (-1) ** k * g[k] * im[i] for i in range(len(d))]
        assert num[0] == 0, k
        c.append(num[1:])
    return c


def incomplete_gamma_tables():
    out = [HEADER, "#pragma once\n\n#include <wsl/modes.hpp>\n\n",
           "// Tables de la gamma incomplète (voir incomplete_gamma.hpp).\n\n",
           "namespace wsl::inline WSL_DEFAULTS::special_functions::detail\n{\n"]
    # lgamma(1 + a) = −γ a + Σ_{k>=2} (−1)^k ζ(k) a^k / k
    coefficients = [-mp.euler] + [(-1) ** k * mp.zeta(k) / k for k in range(2, LGAMMA1P_TERMS + 1)]
    for a in (mpf(1) / 4, mpf(1) / 1000, mpf(10) ** -30):
        approx = sum(cf * a ** (k + 1) for k, cf in enumerate(coefficients))
        assert abs(approx - mp.loggamma(1 + a)) / abs(mp.loggamma(1 + a)) < mpf(2) ** -70, a
    out.append("    // lgamma(1 + a) = Σ_{k>=1} l_k a^k pour 0 < a <= 1/4 (reste < 2^-70 relativement),\n")
    out.append("    // l_1 = −γ, l_k = (−1)^k ζ(k)/k ; en double-double (hi, lo).\n")
    out.append(f"    inline constexpr double lgamma1p_series[{LGAMMA1P_TERMS}][2] = {{\n")
    for cf in coefficients:
        hi, lo = double_double(cf)
        out.append(f"        {{{hexd(hi)}, {hexd(lo)}}},\n")
    out.append("    };\n\n")
    # Temme
    c = temme_coefficients()
    def value(fr):
        return mpf(fr.numerator) / fr.denominator
    degrees = []
    for k, ck in enumerate(c):
        # degré : reste Σ_{n>N} |d_kn| (|η| <= 1) · a^-k sous 2^-74 pour a >= TEMME_FROM
        scale = mpf(TEMME_FROM) ** -k
        n = len(ck) - 1
        tail = 0
        while n > 0 and (tail + abs(value(ck[n]))) * scale < mpf(2) ** -74:
            tail += abs(value(ck[n]))
            n -= 1
        assert n < len(ck) - 1 or k == 0 and False, (k, n)
        degrees.append(n)
    width = max(degrees) + 1
    out.append(f"    inline constexpr double temme_from = {hexd(float(TEMME_FROM))};\n")
    out.append(f"    inline constexpr double temme_eta = {hexd(float(TEMME_ETA))};\n")
    out.append(f"    inline constexpr int temme_terms = {TEMME_TERMS + 1};\n")
    out.append(f"    inline constexpr int temme_width = {width};\n")
    out.append("    // Développement uniforme de Temme (DLMF 8.12) :\n")
    out.append("    //     Q(a, x) = erfc(η √(a/2))/2 + e^{−aη²/2} / √(2πa) Σ_k c_k(η) a^{−k},\n")
    out.append("    //     η = signe(λ − 1) √(2 (λ − 1 − log λ)), λ = x/a,\n")
    out.append("    // c_k(η) = Σ_n d_kn η^n (rationnels exacts arrondis), tronqués pour |η| <= 1, a >= 50\n")
    out.append("    // (reste < 2^-74). Degrés par k, puis d_0n en double-double et d_kn (k >= 1).\n")
    out.append("    inline constexpr int temme_degree[] = {" + ", ".join(str(d) for d in degrees) + "};\n")
    out.append(f"    inline constexpr double temme_c0[{degrees[0] + 1}][2] = {{\n")
    for v in c[0][:degrees[0] + 1]:
        hi, lo = double_double(value(v))
        out.append(f"        {{{hexd(hi)}, {hexd(lo)}}},\n")
    out.append("    };\n")
    out.append(f"    inline constexpr double temme_c[{TEMME_TERMS}][{width}] = {{\n")
    for k in range(1, TEMME_TERMS + 1):
        row = [round_double(value(v)) for v in c[k][:degrees[k] + 1]] + [0.0] * (width - degrees[k] - 1)
        out.append("        {" + ", ".join(hexd(v) for v in row) + "},\n")
    out.append("    };\n}\n")
    return "".join(out)


# Bessel modifiée I_ν : développement uniforme de Debye (DLMF 10.41.3), ν >= BESSEL_DEBYE_FROM.
BESSEL_DEBYE_FROM = 50
BESSEL_DEBYE_TERMS = 28                         # u_0 … u_27 (reste < 2^-112 vérifié, ν >= 50)
BESSEL_HANKEL_FROM = 60                         # Hankel pour x >= max(60, ν²/2), ν < 50


def debye_polynomials(count):
    """u_k(t), DLMF 10.41.10 : u_{k+1} = ½ t²(1 − t²) u_k' + ⅛ ∫₀ᵗ (1 − 5s²) u_k(s) ds, en rationnels."""
    from fractions import Fraction

    def deriv(q):
        return {e - 1: c * e for e, c in q.items() if e > 0}

    def mul(a, b):
        r = {}
        for e1, c1 in a.items():
            for e2, c2 in b.items():
                r[e1 + e2] = r.get(e1 + e2, 0) + c1 * c2
        return r

    u = [{0: Fraction(1)}]
    while len(u) < count + 1:
        r = mul({2: Fraction(1, 2), 4: Fraction(-1, 2)}, deriv(u[-1]))
        for e, c in mul({0: Fraction(1), 2: Fraction(-5)}, u[-1]).items():
            r[e + 1] = r.get(e + 1, 0) + c / (e + 1) / 8
        u.append({e: c for e, c in r.items() if c != 0})
    return u


def bessel_tables():
    u = debye_polynomials(BESSEL_DEBYE_TERMS)
    worst = max(abs(sum(mpf(c.numerator) / c.denominator * mpf(t) ** e for e, c in u[BESSEL_DEBYE_TERMS].items()))
                for t in [i / mpf(400) for i in range(401)])
    rest = worst / mpf(BESSEL_DEBYE_FROM) ** BESSEL_DEBYE_TERMS
    assert rest < mpf(2) ** -112, rest
    out = [HEADER, "#pragma once\n\n#include <wsl/modes.hpp>\n\n",
           "// Tables de la fonction de Bessel modifiée I_ν (voir bessel.hpp).\n\n",
           "namespace wsl::inline WSL_DEFAULTS::special_functions::detail\n{\n",
           f"    inline constexpr double bessel_debye_from = {BESSEL_DEBYE_FROM};\n",
           f"    inline constexpr int bessel_debye_terms = {BESSEL_DEBYE_TERMS};\n",
           f"    inline constexpr double bessel_hankel_from = {BESSEL_HANKEL_FROM};\n\n",
           "    // Polynômes de Debye u_k(t) = Σ_j c_kj t^{k + 2j}, j = 0 … k, k = 0 … terms − 1 :\n",
           "    // c_kj (hi, lo) en k(k + 1)/2 + j. Reste après u_{terms − 1} < 2^-112 pour ν >= 50.\n",
           "    inline constexpr double bessel_debye[][2] = {\n"]
    for k in range(BESSEL_DEBYE_TERMS):
        for j in range(k + 1):
            c = u[k].get(k + 2 * j, 0)
            hi, lo = double_double(mpf(c.numerator) / c.denominator) if c != 0 else (0.0, 0.0)
            out.append(f"        {{{hexd(hi)}, {hexd(lo)}}},\n")
    out.append("    };\n}\n")
    return "".join(out)


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tables", action="store_true", help="réécrire les tables des en-têtes")
    arguments = parser.parse_args()
    if not arguments.tables:
        parser.error("préciser --tables")
    (ROOT / "include/wsl/elementary_functions/detail/exponential_tables.hpp").write_text(tables())
    (ROOT / "include/wsl/elementary_functions/detail/trigonometric_tables.hpp").write_text(trig_tables())
    (ROOT / "include/wsl/special_functions/detail/erf_tables.hpp").write_text(erf_tables())
    (ROOT / "include/wsl/special_functions/detail/gamma_tables.hpp").write_text(gamma_tables())
    (ROOT / "include/wsl/special_functions/detail/digamma_tables.hpp").write_text(digamma_tables())
    (ROOT / "include/wsl/special_functions/detail/incomplete_gamma_tables.hpp").write_text(incomplete_gamma_tables())
    (ROOT / "include/wsl/special_functions/detail/bessel_tables.hpp").write_text(bessel_tables())


if __name__ == "__main__":
    main()
