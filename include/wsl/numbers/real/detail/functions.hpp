#pragma once

// Fonctions élémentaires et constantes en précision arbitraire, sur des boules (#108) : calculées
// en arithmétique de boules, donc chaque résultat contient la valeur exacte pour tout point de la
// boule d'entrée ; seul le reste des séries tronquées est majoré à part et ajouté au rayon.
//
//   π     Machin : 16 atan(1/5) − 4 atan(1/239)
//   ln 2  2 atanh(1/3)
//   exp   x = k ln 2 + t, t / 2^s, Taylor, s élévations au carré, · 2^k
//   log   x = m 2^e, m^(1/2^j) par racines, 2^(j+1) atanh((m − 1)/(m + 1)) + e ln 2
//   sin, cos  x = k π/2 + t, Taylor de sin t ou cos t selon le quadrant
//   atan  j réductions y ← y / (1 + √(1 + y²)), puis la série
//
// La réduction prend ln 2 et π avec autant de bits de plus que l'argument en a avant la virgule :
// tout double fini est réduit (exp(10¹⁰) se lit +∞, sin(10³⁰⁰) correctement arrondi). Au-delà de
// 2^1100, une boule sans borne.

#include <wsl/numbers/real/detail/ball.hpp>

#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace wsl::detail::reals
{
    inline ball scaled(ball b, std::int64_t k)                   // b · 2^k, exact
    {
        if (!b.center.is_zero())
            b.center.e += k;
        if (!b.radius.infinite && b.radius.m != 0)
            b.radius.e += k;
        return b;
    }
    inline ball integer_ball(std::int64_t n)
    {
        std::uint64_t const m = n < 0 ? std::uint64_t(0) - static_cast<std::uint64_t>(n) : static_cast<std::uint64_t>(n);
        return ball::exact({n < 0, big(m), 0});
    }
    inline ball widened(ball b, bound e)
    {
        b.radius = add_up(b.radius, e);
        return b;
    }
    // Majorant de |x| sur la boule.
    inline bound upper_abs(ball const& b) { return add_up(magnitude_up(b.center), b.radius); }
    // Une approximation double de x (pour choisir une réduction, jamais pour un résultat).
    inline double approximate(dyadic const& x)
    {
        if (x.is_zero())
            return 0;
        int const L = x.m.bit_length();
        int const keep = L > 60 ? 60 : L;
        double const head = static_cast<double>(x.m.shifted_right(L - keep).bits_at(0));
        double const v = std::ldexp(head, static_cast<int>(x.e + (L - keep)));
        return x.negative ? -v : v;
    }
    // 2^⌈log2 majorant⌉ d'un reste de série de terme général |x|^n / d(n) : log2 donné en double,
    // avec deux bits de marge.
    inline bound remainder_bound(double log2_value)
    {
        if (!(log2_value > -1e7))
            log2_value = -1e7;                                   // reste nul ou négligeable : 2^−10⁷
        return bound::power_of_two(static_cast<std::int64_t>(std::ceil(log2_value)) + 2);
    }
    // log2 d'un majorant de |x| (borné pour les calculs en double).
    inline double log2_upper(ball const& b)
    {
        std::int64_t const l = upper_abs(b).log2_ceiling();
        return l < -1000000 ? -1e6 : static_cast<double>(l);
    }

    // atan(y) = Σ (−1)^n y^(2n+1)/(2n+1) pour |y| ≤ 1/2 ; reste ≤ |y|^(2N+1)/(2N+1).
    inline ball atan_series(ball const& y, int w)
    {
        double const l = log2_upper(y);                          // |y| ≤ 2^l, l ≤ −1
        int N = 1;
        while ((2 * N + 1) * l - std::log2(2.0 * N + 1) > -w - 4)
            ++N;
        ball const y2 = mul(y, y, w);
        ball sum = ball::exact({});
        for (int n = N - 1; n >= 0; --n)                         // Horner : Σ (−1)^n y2^n / (2n + 1)
        {
            ball const term = div(integer_ball(n % 2 == 0 ? 1 : -1), integer_ball(2 * n + 1), w);
            sum = add(term, mul(y2, sum, w), w);
        }
        return widened(mul(y, sum, w), remainder_bound((2 * N + 1) * l - std::log2(2.0 * N + 1)));
    }

    // atanh(z) = Σ z^(2k+1)/(2k+1) pour |z| ≤ 1/2 ; reste ≤ 2 |z|^(2N+1)/(2N+1).
    inline ball atanh_series(ball const& z, int w)
    {
        double const l = log2_upper(z);
        int N = 1;
        while ((2 * N + 1) * l - std::log2(2.0 * N + 1) + 1 > -w - 4)
            ++N;
        ball const z2 = mul(z, z, w);
        ball sum = ball::exact({});
        for (int n = N - 1; n >= 0; --n)
            sum = add(div(integer_ball(1), integer_ball(2 * n + 1), w), mul(z2, sum, w), w);
        return widened(mul(z, sum, w), remainder_bound((2 * N + 1) * l - std::log2(2.0 * N + 1) + 1));
    }

    inline ball pi(int p)
    {
        int const w = p + 16;
        ball const a = atan_series(div(integer_ball(1), integer_ball(5), w), w);
        ball const b = atan_series(div(integer_ball(1), integer_ball(239), w), w);
        return add(scaled(a, 4), -scaled(b, 2), w);
    }

    inline ball ln2(int p)
    {
        int const w = p + 16;
        return scaled(atanh_series(div(integer_ball(1), integer_ball(3), w), w), 1);
    }

    inline ball exp(ball const& x, int p)
    {
        if (x.radius.infinite)
            return ball::unbounded();
        std::int64_t const size = upper_abs(x).log2_ceiling();
        if (size > 60)
            return ball::unbounded();                            // |x| > 2^60 : e^x hors de toute échelle
        int const s = static_cast<int>(std::sqrt(static_cast<double>(p))) / 2 + 2;
        int const w = p + 32 + s;
        int const extra = static_cast<int>(size > 0 ? size : 0) + 32;
        double const quotient = approximate(x.center) / 0.6931471805599453;
        auto const k = static_cast<std::int64_t>(quotient < 0 ? quotient - 0.5 : quotient + 0.5);
        ball t = x;
        if (k != 0)
            t = add(x, -mul(integer_ball(k), ln2(w + extra), w + extra), w + extra);
        ball const u = scaled(t, -s);
        double const l = log2_upper(u);
        // Taylor : Σ u^n / n!, N termes ; reste ≤ 2 |u|^N / N!.
        int N = 1;
        double log_fact = 0;
        while (N * l - log_fact + 1 > -w - 4)
        {
            ++N;
            log_fact += std::log2(static_cast<double>(N));
        }
        ball sum = integer_ball(1);
        for (int n = N - 1; n >= 1; --n)                         // 1 + u/1 (1 + u/2 (1 + …))
            sum = add(integer_ball(1), mul(div(u, integer_ball(n), w), sum, w), w);
        sum = widened(sum, remainder_bound(N * l - log_fact + 1));
        for (int i = 0; i < s; ++i)
            sum = mul(sum, sum, w);
        return scaled(sum, k);
    }

    // log x, x > 0 sur toute la boule ; entièrement ≤ 0 : std::domain_error ; à cheval sur 0 : sans borne.
    inline ball log(ball const& x, int p)
    {
        if (x.radius.infinite)
            return ball::unbounded();
        dyadic const r = to_dyadic(x.radius);
        dyadic const high = add(x.center, r), low = add(x.center, -r);
        if (high.negative || high.is_zero())
            throw std::domain_error("wsl::real : logarithme d'un réel négatif ou nul");
        if (low.negative || low.is_zero())
            return ball::unbounded();
        int const j = static_cast<int>(std::sqrt(static_cast<double>(p))) / 2 + 2;
        int const w = p + 32 + j;
        std::int64_t const e = x.center.top();
        ball m = scaled(x, -e);                                  // ≈ [1, 2)
        for (int i = 0; i < j; ++i)
        {
            auto const root = sqrt(m, w);
            if (!root)
                return ball::unbounded();
            m = *root;
        }
        ball const z = div(add(m, integer_ball(-1), w), add(m, integer_ball(1), w), w);
        ball result = scaled(atanh_series(z, w), j + 1);
        if (e != 0)
            result = add(result, mul(integer_ball(e), ln2(w + 64), w + 64), w);
        return result;
    }

    // sin x (cosine = false) ou cos x.
    inline ball sin_cos(ball const& x, int p, bool cosine)
    {
        if (x.radius.infinite)
            return ball::unbounded();
        if (x.radius.log2_ceiling() >= 0)
            return {{}, bound::power_of_two(0)};                 // |sin|, |cos| ≤ 1
        std::int64_t const top = x.center.is_zero() ? 0 : x.center.top();
        if (top > 1100)
            return ball::unbounded();
        int const w = p + 32 + static_cast<int>(top > 0 ? top : 0);
        // k = rond(x / (π/2)), en grand entier : x · (2/π) à la précision des bits de tête de x.
        ball const two_over_pi = div(integer_ball(2), pi(w + 64), w + 64);
        ball const q = mul(x, two_over_pi, w + 64);
        // Partie entière la plus proche du centre de q, exactement (dyadique → entier).
        dyadic kd = q.center;
        bool const kneg = kd.negative;
        big kmag;
        if (kd.e >= 0)
            kmag = kd.m.shifted_left(static_cast<int>(kd.e));
        else
        {
            int const drop = static_cast<int>(-kd.e);
            kmag = kd.m.shifted_right(drop);
            if (drop >= 1 && kd.m.bit(drop - 1))
                kmag = kmag + big(1);
        }
        ball t = x;
        std::int64_t k_mod4 = 0;
        if (!kmag.is_zero())
        {
            dyadic const kk{kneg, kmag, 0};
            t = add(x, -mul(ball::exact(kk), scaled(pi(w + 64), -1), w + 64), w + 64);
            k_mod4 = static_cast<std::int64_t>(kmag.bits_at(0) & 3);
            if (kneg)
                k_mod4 = (4 - k_mod4) % 4;
        }
        int const quadrant = static_cast<int>(((k_mod4 + (cosine ? 1 : 0)) % 4 + 4) % 4);
        bool const use_cos = quadrant % 2 == 1;                  // sin(t + qπ/2) : sin, cos, −sin, −cos
        double const l = log2_upper(t);
        int const first = use_cos ? 0 : 1;
        // Termes t^(first + 2n) / (first + 2n)!, N termes ; reste ≤ |t|^(first+2N)/(first+2N)!.
        int N = 1;
        auto log2_term = [&](int n) {
            double lf = 0;
            for (int i = 2; i <= first + 2 * n; ++i)
                lf += std::log2(static_cast<double>(i));
            return (first + 2 * n) * l - lf;
        };
        while (log2_term(N) > -w - 4)
            ++N;
        ball const t2 = mul(t, t, w);
        ball sum = integer_ball(1);
        for (int n = N - 1; n >= 1; --n)                         // 1 − t²/((a)(a+1)) (1 − …)
        {
            int const a = first + 2 * n - 1, b = first + 2 * n;
            ball const factor = div(t2, integer_ball(static_cast<std::int64_t>(a) * b), w);
            sum = add(integer_ball(1), -mul(factor, sum, w), w);
        }
        if (!use_cos)
            sum = mul(t, sum, w);
        sum = widened(sum, remainder_bound(log2_term(N)));
        return quadrant >= 2 ? -sum : sum;
    }

    inline ball atan(ball const& x, int p)
    {
        if (x.radius.infinite)
            return ball::unbounded();
        int const j = static_cast<int>(std::sqrt(static_cast<double>(p))) / 2 + 3;
        int const w = p + 32 + j;
        ball y = x;
        for (int i = 0; i < j; ++i)                              // y ← y / (1 + √(1 + y²)) : atan(y)/2
        {
            auto const root = sqrt(add(integer_ball(1), mul(y, y, w), w), w);
            if (!root)
                return ball::unbounded();
            y = div(y, add(integer_ball(1), *root, w), w);
        }
        if (upper_abs(y).log2_ceiling() > -1)
            return ball::unbounded();
        return scaled(atan_series(y, w), j);
    }
}
