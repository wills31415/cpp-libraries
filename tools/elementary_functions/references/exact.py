"""Valeurs exactes partagées (mpmath) : inverses d'erfc, gammas et bêtas incomplètes et leurs
inverses, racine cubique réelle… Utilisées par les familles de fonctions et par les lois
(tools/probability/references/)."""

from mpmath import mp, mpf


def erfc_inverse_exact(z):
    """erfc⁻¹(z), z dans (0, 1), par Newton sur log erfc (précis même pour z sous-normal)."""
    z = mpf(z)
    return mp.findroot(lambda x: mp.log(mp.erfc(x)) - mp.log(z), mp.sqrt(-mp.log(z)))


def erfcinv_exact(z):
    z = mpf(z)
    if z < 1:
        return erfc_inverse_exact(z)
    if z == 1:
        return mpf(0)
    return -erfc_inverse_exact(2 - z)


def real_cbrt(x):
    """Racine cubique réelle (mp.cbrt rend la racine complexe principale pour x < 0)."""
    return mp.sign(x) * mp.cbrt(abs(x))


def log_abs_gamma(x):
    return mp.re(mp.loggamma(x))                            # log |Γ(x)|, réel aussi pour x < 0


def pow_exact(x, y):
    mx, my = mpf(x), mpf(y)
    if mx < 0:                                              # y entier (garanti par les points)
        v = mp.power(-mx, my)
        return -v if int(y) % 2 else v
    return mp.power(mx, my)


def bessel_exact(nu, x):
    return mp.besseli(mpf(nu), mpf(x), maxterms=10 ** 7)


_igamma_cache = {}


def igamma_reference(a, x):
    """(P, Q) à 320 bits : série pour P si x < a + 1, fraction continue de Legendre (Lentz)
    pour Q sinon ; l'autre vaut 1 − elle, sans perte notable à 320 bits pour a >= 2^-60.
    (mp.gammainc ne converge pas pour a de l'ordre de 10^6.)"""
    with mp.workprec(320):
        a, x = mpf(a), mpf(x)
        tiny = mpf(2) ** -330
        if x < a + 1:                                   # la fraction continue converge mal en deçà
            term = s = mpf(1)
            n = 1
            while True:
                term *= x / (a + n)
                s += term
                if term < s * tiny:
                    break
                n += 1
            p_ = mp.exp(a * mp.log(x) - x - mp.loggamma(a + 1)) * s
            return p_, 1 - p_
        f = c = x + 1 - a
        d = mpf(0)
        n = 1
        while True:
            an = -n * (n - a)
            bn = x + 2 * n + 1 - a
            d = 1 / (bn + an * d)
            c = bn + an / c
            delta = c * d
            f *= delta
            if abs(delta - 1) < tiny:
                break
            n += 1
        q_ = mp.exp(a * mp.log(x) - x - mp.loggamma(a)) / f
        return 1 - q_, q_


def igamma_exact(a, x, upper):
    key = (a, x)
    if key not in _igamma_cache:
        _igamma_cache[key] = igamma_reference(a, x)
    return _igamma_cache[key][1 if upper else 0]


def igamma_inverse_exact(a, t, upper):
    """x tel que P(a, x) = t (Q si upper), à 320 bits : bissection en u = log x, puis Newton
    (dL/du = x f(x)/F, f la densité)."""
    with mp.workprec(320):
        a, t = mpf(a), mpf(t)
        lt = mp.log(t)
        def residual(u):
            p_, q_ = igamma_reference(a, mp.exp(u))
            v = q_ if upper else p_
            return (mp.log(v) - lt) if v > 0 else -mpf(10) ** 9
        sign = -1 if upper else 1                                      # L croît avec u côté P
        # Départ : Wilson–Hilferty (a >= 1), sinon les queues ; encadrement élargi au besoin.
        pside = (1 - t) if upper else t
        z = -mp.sqrt(2) * erfcinv_exact(2 * pside)
        w = 1 - 1 / (9 * a) + z / (3 * mp.sqrt(a))
        if a >= 1 and w > 0:
            u0 = mp.log(a * w ** 3)
        elif not upper:
            u0 = (lt + mp.loggamma(a + 1)) / a
        else:
            u0 = mp.log(max(a, mpf(1)) - lt)
        lo, hi, width = u0 - 1, u0 + 1, mpf(2)
        while sign * residual(lo) > 0:
            lo -= width
            width *= 2
        width = mpf(2)
        while sign * residual(hi) < 0:
            hi += width
            width *= 2
        for _ in range(200):
            if hi - lo < mpf(2) ** -8:
                break
            mid = (lo + hi) / 2
            if sign * residual(mid) > 0:
                hi = mid
            else:
                lo = mid
        u = (lo + hi) / 2
        for _ in range(60):
            x = mp.exp(u)
            p_, q_ = igamma_reference(a, x)
            v = q_ if upper else p_
            g = mp.log(v) - lt
            density = mp.exp((a - 1) * mp.log(x) - x - mp.loggamma(a))
            step = g / (sign * x * density / v)
            u -= step
            if abs(step) < mpf(2) ** -300:
                break
        return mp.exp(u)


_ibeta_cache = {}


def ibeta_reference(a, b, x):
    """(I, 1 − I) à 400 bits : fraction continue de Iₓ(a, b) (Lentz) si x < (a + 1)/(a + b + 2),
    sinon celle de I_{1−x}(b, a) ; l'autre vaut 1 − elle."""
    key = (a, b, x)
    if key in _ibeta_cache:
        return _ibeta_cache[key]
    with mp.workprec(400):
        a, b, x = mpf(a), mpf(b), mpf(x)
        y = 1 - x
        prefix = mp.exp(a * mp.log(x) + b * mp.log(y) - (mp.loggamma(a) + mp.loggamma(b) - mp.loggamma(a + b)))
        def fraction(a, b, x):
            tiny, eps = mpf(2) ** -1000, mpf(2) ** -410
            c, d = mpf(1), 1 - (a + b) * x / (a + 1)
            d = 1 / (d if abs(d) > tiny else tiny)
            h = d
            m = 1
            while True:
                for num in (m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)),
                            -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))):
                    d = 1 + num * d
                    d = 1 / (d if abs(d) > tiny else tiny)
                    c = 1 + num / c
                    c = c if abs(c) > tiny else tiny
                    delta = c * d
                    h *= delta
                if abs(delta - 1) < eps:
                    return h
                m += 1
        if x < (a + 1) / (a + b + 2):
            i = prefix * fraction(a, b, x) / a
            result = (i, 1 - i)
            derived = 1                                        # le côté obtenu par 1 − v
        else:
            j = prefix * fraction(b, a, y) / b
            result = (1 - j, j)
            derived = 0
        # Côté obtenu par 1 − v (paramètre minuscule) et trop petit pour 400 bits : directement.
        if result[derived] < mpf(2) ** -200:
            if derived == 0:
                result = (mp.betainc(a, b, 0, x, regularized=True), result[1])
            else:
                result = (result[0], mp.betainc(a, b, x, 1, regularized=True))
    _ibeta_cache[key] = result
    return result


def ibeta_inverse_exact(a, b, t, complement):
    """x tel que Iₓ(a, b) = t (1 − Iₓ(a, b) = t si complement), à 400 bits : variable u = x
    (ou 1 − x, paramètres échangés) dans (0, 1/2], côté minoritaire, bissection en log u puis
    Newton."""
    with mp.workprec(400):
        a, b, t = mpf(a), mpf(b), mpf(t)
        # Sans jamais former 1 − t (nul à 400 bits pour t < 2^-400) : on résout sur le côté
        # demandé, dans la variable où la solution est <= 1/2.
        half_i, half_j = ibeta_reference(a, b, mpf(1) / 2)
        in_x = (t >= half_j) if complement else (t <= half_i)
        aa, bb = (a, b) if in_x else (b, a)
        upper = complement if in_x else not complement         # côté 1 − Iᵤ(aa, bb)
        target = mp.log(t)
        sign = -1 if upper else 1
        def residual(v):
            i_, j_ = ibeta_reference(aa, bb, mp.exp(v))
            f = j_ if upper else i_
            return mp.log(f) - target if f > 0 else -mpf(10) ** 9
        lo, hi = mpf(-3000), mp.log(mpf(1) / 2)
        if sign * residual(hi) < 0:                            # (ne devrait pas arriver)
            return mpf(1) / 2 if in_x else mpf(1) / 2
        for _ in range(80):
            mid = (lo + hi) / 2
            if sign * residual(mid) > 0:
                hi = mid
            else:
                lo = mid
            if hi - lo < mpf(2) ** -10:
                break
        v = (lo + hi) / 2
        lb = mp.loggamma(aa) + mp.loggamma(bb) - mp.loggamma(aa + bb)
        for _ in range(60):
            u = mp.exp(v)
            i_, j_ = ibeta_reference(aa, bb, u)
            f = j_ if upper else i_
            g = mp.log(f) - target
            density_u = mp.exp(aa * mp.log(u) + (bb - 1) * mp.log(1 - u) - lb)   # u f(u)
            step = g / (sign * density_u / f)
            v -= step
            if abs(step) < mpf(2) ** -380:
                break
        u = mp.exp(v)
        return u if in_x else 1 - u

