"""Moments rationnels exacts des lois (design/interfaces.md, décision 57) : la valeur exacte,
fonction rationnelle des paramètres (fractions exactes), arrondie une fois en double ou en float.
Les tests exigent l'égalité au bit près en wsl::exact."""

from fractions import Fraction as Q

from common import *                                         # noqa: F401,F403


def exact(q):
    """Un rationnel en mpf (256 bits) : exact s'il est dyadique, assez précis sinon pour un
    arrondi correct (un milieu entre deux flottants est dyadique)."""
    return mpf(q.numerator) / q.denominator


def positive(to, lo, hi):
    """Flottant positif tiré sur [2^lo, 2^hi), dans le type."""
    return to(2.0 ** rng.uniform(lo, hi) * rng.uniform(1, 2) / 2)


def entries(kind):
    to = (lambda v: v) if kind == "double" else to_f32
    out = []
    add = lambda name, a, b, q: out.append((name, a, b, [0.0], lambda _, q=q: exact(q)))
    for _ in range(60):
        r, a = positive(to, -40, 40), positive(to, -10, 30)
        add("exponential_mean", r, 0.0, 1 / Q(r))
        add("exponential_variance", r, 0.0, 1 / Q(r) ** 2)
        add("gamma_mean", r, a, Q(a) / Q(r))
        add("gamma_variance", r, a, Q(a) / Q(r) ** 2)
        add("gamma_excess_kurtosis", r, a, 6 / Q(a))
        if a > 1:
            add("gamma_mode", r, a, (Q(a) - 1) / Q(r))
        lo, hi = to(rng.uniform(-1e3, 1e3) * 2.0 ** rng.randint(-20, 20)), positive(to, -20, 20)
        hi = to(lo + hi)
        if hi > lo:
            add("uniform_mean", lo, hi, (Q(lo) + Q(hi)) / 2)
            add("uniform_variance", lo, hi, (Q(hi) - Q(lo)) ** 2 / 12)
        s = positive(to, -30, 30)
        add("normal_variance", 0.0, s, Q(s) ** 2)
        add("laplace_variance", 0.0, s, 2 * Q(s) ** 2)
        k = positive(to, -5, 20)
        add("chi_squared_variance", k, 0.0, 2 * Q(k))
        add("chi_squared_excess_kurtosis", k, 0.0, 12 / Q(k))
        if k > 2:
            add("chi_squared_mode", k, 0.0, Q(k) - 2)
        if kind == "double":
            p = rng.uniform(0, 1) if rng.random() < 0.7 else 2.0 ** -rng.uniform(1, 60)
            n = rng.choice([rng.randint(1, 100), rng.randint(1, 2 ** 40), rng.randint(2 ** 50, 2 ** 53)])   # exact en double
            add("binomial_mean", float(n), p, n * Q(p))
            add("binomial_variance", float(n), p, n * Q(p) * (1 - Q(p)))
            pq = Q(p) * (1 - Q(p))
            add("binomial_excess_kurtosis", float(n), p, (1 - 6 * pq) / (n * pq))
            add("binomial_mode", float(n), p, Q(min(int((n + 1) * Q(p)), n)))
            add("geometric_mean", p, 0.0, (1 - Q(p)) / Q(p))
            add("geometric_variance", p, 0.0, (1 - Q(p)) / Q(p) ** 2)
            add("geometric_excess_kurtosis", p, 0.0, 6 + Q(p) ** 2 / (1 - Q(p)))
            add("bernoulli_variance", p, 0.0, Q(p) * (1 - Q(p)))
            al, be = positive(to, -10, 10), positive(to, -10, 10)
            add("beta_mean", al, be, Q(al) / (Q(al) + Q(be)))
            add("beta_variance", al, be, Q(al) * Q(be) / ((Q(al) + Q(be)) ** 2 * (Q(al) + Q(be) + 1)))
            u = rng.randint(-2 ** 52, 2 ** 52)
            v = u + rng.choice([rng.randint(0, 100), rng.randint(0, 2 ** 52)])   # exacts en double
            add("discrete_uniform_mean", float(u), float(v), Q(u + v, 2))
            add("discrete_uniform_variance", float(u), float(v), (Q(v - u + 1) ** 2 - 1) / 12)
    return out


def main():
    run("moments", entries)
