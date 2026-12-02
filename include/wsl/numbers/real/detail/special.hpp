#pragma once

// atan2, fonctions spéciales et constante d'Euler en précision arbitraire, sur des boules (#125) :
// chaque résultat contient la valeur exacte pour tout point de la boule d'entrée ; les restes des
// séries tronquées sont majorés à part et ajoutés au rayon.
//
//   atan2   par quadrant : atan(y/x), ± π, ± π/2 − atan(x/y) ; à cheval sur la coupure : sans borne
//   erf     (2/√π) e^(−x²) Σ 2ⁿ x^(2n+1) / (1·3·…·(2n+1)) : termes positifs, sans cancellation ;
//           |x| grand : ±1 à erfc(|x|) ≤ e^(−x²)/(|x|√π) près
//   erf_inv encadrement par dichotomie, puis Newton par intervalles (théorème des accroissements finis)
//   erfc    1 − erf, avec x² log2 e bits de plus (erfc ≈ e^(−x²)) ; très grand x : [0, e^(−x²)/(x√π)]
//   lgamma  Stirling, x décalé au-delà de p/4 par Γ(x + m) = Γ(x) x (x + 1)…(x + m − 1), reste
//           majoré par le premier terme omis ; nombres de Bernoulli exacts (nombres tangents,
//           Brent et Harvey 2011) ; x < 0 : réflexion Γ(x) Γ(1 − x) = π / sin πx
//   γ       Brent et McMillan (1980), algorithme B1 : γ = A/B − ln n, erreur < π e^(−4n)

#include <wsl/numbers/real/detail/functions.hpp>

#include <cmath>
#include <cstdint>
#include <mutex>
#include <stdexcept>
#include <vector>

namespace wsl::detail::reals
{
    // Signe d'une boule : 1 (> 0), −1 (< 0), 0 (exactement nulle), 2 (indécis).
    inline int sign_of(ball const& b)
    {
        if (b.radius.infinite)
            return 2;
        if (b.radius.is_zero() && b.center.is_zero())
            return 0;
        dyadic const r = to_dyadic(b.radius);
        dyadic const low = add(b.center, -r), high = add(b.center, r);
        if (!low.negative && !low.is_zero())
            return 1;
        if (high.negative && !high.is_zero())
            return -1;
        return 2;
    }

    // Un majorant de |x| en double (borné), et un minorant (0 si la boule touche 0).
    inline double upper_double(ball const& b)
    {
        bound const u = upper_abs(b);
        if (u.infinite || u.e > 900)
            return 1e300;
        return std::ldexp(static_cast<double>(u.m), static_cast<int>(u.e < -1100 ? -1100 : u.e)) * (1 + 0x1p-40);
    }
    inline double lower_double(ball const& b)
    {
        if (b.radius.infinite)
            return 0;
        double const c = std::fabs(approximate(b.center)), r = upper_double({{}, b.radius});
        double const l = (c - r) * (1 - 0x1p-40);
        return l > 0 ? l : 0;
    }

    // atan2(y, x) : l'angle de (x, y), dans ]−π, π] ; atan2(0, 0) : std::domain_error.
    inline ball atan2(ball const& y, ball const& x, int p)
    {
        int const sx = sign_of(x), sy = sign_of(y);
        int const w = p + 16;
        if (sx == 0 && sy == 0)
            throw std::domain_error("wsl::real : atan2(0, 0) n'est pas défini");
        if (sx == 1)
            return atan(div(y, x, w), p);
        if (sx == -1)
        {
            if (sy == 2)
                return ball::unbounded();                       // la coupure (y = 0, x < 0)
            ball const a = atan(div(y, x, w), w), half_turn = pi(w);
            return sy == -1 ? add(a, -half_turn, p) : add(a, half_turn, p);
        }
        if (sy == 1)
            return add(scaled(pi(w), -1), -atan(div(x, y, w), w), p);
        if (sy == -1)
            return add(-scaled(pi(w), -1), -atan(div(x, y, w), w), p);
        return ball::unbounded();
    }

    // x^y : y entier exact (boule ponctuelle, centre entier) par carrés successifs ; sinon exp(y ln x).
    inline ball power(ball const& x, ball const& y, int p)
    {
        dyadic const& c = y.center;
        bool const integral = !y.radius.infinite && y.radius.is_zero()
                           && (c.is_zero() || (c.top() < 63 && (c.e >= 0 || !c.m.any_below(static_cast<int>(-c.e)))));
        if (integral)
        {
            std::uint64_t n = c.is_zero() ? 0 : (c.e >= 0 ? c.m.shifted_left(static_cast<int>(c.e)) : c.m.shifted_right(static_cast<int>(-c.e))).bits_at(0);
            int const w = p + 16 + static_cast<int>(std::log2(static_cast<double>(n) + 2)) * 2;
            ball r = integer_ball(1), b = x;
            while (n > 0)
            {
                if (n & 1)
                    r = mul(r, b, w);
                b = mul(b, b, w);
                n >>= 1;
            }
            return c.negative ? div(integer_ball(1), r, p) : r;
        }
        return exp(mul(y, log(x, p + 32), p + 32), p);
    }

    // log2 de la majoration de erfc(a) ≤ e^(−a²)/(a √π), a > 0.
    inline double log2_erfc_bound(double a) { return -a * a * 1.4426950408889634 - std::log2(a * 1.7724538509055160); }

    inline ball erf(ball const& x, int p)
    {
        if (x.radius.infinite)
            return ball::unbounded();
        int const s = sign_of(x);
        double const low = lower_double(x);
        if (s != 2 && s != 0 && low > 1 && log2_erfc_bound(low) < -p - 10)
            return {{s < 0, big(1), 0}, bound::power_of_two(-p - 10)};   // ±1, à erfc(|x|) près
        double const a = upper_double(x);
        int const peak = static_cast<int>(2 * a * a) + 1;               // les termes décroissent au-delà
        int const w = p + 48 + static_cast<int>(std::log2(peak + 2.0));
        ball const two_x2 = scaled(mul(x, x, w), 1);
        ball term = x, sum = x;
        double log2_term = std::log2(a > 0 ? a : 1e-300);
        for (int n = 1;; ++n)
        {
            term = div(mul(term, two_x2, w), integer_ball(2 * n + 1), w);
            sum = add(sum, term, w);
            log2_term += std::log2(2 * a * a / (2 * n + 1.0) + 1e-300);
            // Rapport des termes suivants ≤ 1/2 : le reste est au plus le dernier terme.
            if (2 * a * a <= (2 * n + 3) / 2.0 && log2_term < -w - 4)
                break;
            if (n > 50000000)
                return ball::unbounded();
        }
        sum = widened(sum, upper_abs(term));
        ball const two_over_sqrt_pi = div(integer_ball(2), *sqrt(pi(w), w), w);
        return mul(mul(two_over_sqrt_pi, exp(-mul(x, x, w), w), w), sum, p);
    }

    inline ball erfc(ball const& x, int p)
    {
        if (x.radius.infinite)
            return ball::unbounded();
        double const c = approximate(x.center);
        if (c <= 0.5)
            return add(integer_ball(1), -erf(x, p + 8), p);
        double const low = lower_double(x), a = upper_double(x);
        if (low > 1 && log2_erfc_bound(low) < -100000)
        {
            // erfc(x) ∈ ]0, 2^k] : la boule de centre 2^(k−1) et de rayon 2^(k−1).
            auto const k = static_cast<std::int64_t>(std::ceil(log2_erfc_bound(low))) + 1;
            return {{false, big(1), k - 1}, bound::power_of_two(k - 1)};
        }
        int const extra = static_cast<int>(a * a * 1.4426950408889634 + std::log2(a + 1)) + 16;
        return add(integer_ball(1), -erf(x, p + extra), p);
    }

    // erf⁻¹(y), |y| < 1 : un encadrement [a, b] (erf(a) < y < erf(b), décidé), resserré par
    // dichotomie, puis Newton par intervalles : r = m − (erf(m) − y) / erf'(ξ), ξ ∈ [a, b], et
    // erf'(X) = (2/√π) e^(−X²) encadré sur la boule X ; chaque pas double les bits exacts.
    inline ball erf_inv(ball const& y, int p)
    {
        if (y.radius.infinite)
            return ball::unbounded();
        int const above = sign_of(add(integer_ball(1), -y, 64)), below = sign_of(add(integer_ball(1), y, 64));
        if (above == -1 || above == 0 || below == -1 || below == 0)
            throw std::domain_error("wsl::real : erf_inv hors de (−1, 1)");
        if (above == 2 || below == 2)
            return ball::unbounded();
        int const w = p + 32;
        auto side = [&](dyadic const& x) {                       // signe de erf(x) − y
            return sign_of(add(erf(ball::exact(x), w), -y, w));
        };
        dyadic a{true, big(1), 0}, b{false, big(1), 0};
        for (int i = 0; i < 2000 && side(b) != 1; ++i)
            b.e += 1;
        for (int i = 0; i < 2000 && side(a) != -1; ++i)
            a.e += 1;
        if (side(b) != 1 || side(a) != -1)
            return ball::unbounded();
        // Dichotomie jusqu'à 2^−40 (ou jusqu'à un milieu indécis : la racine en est tout près).
        for (int i = 0; i < 200; ++i)
        {
            dyadic const width = add(b, -a);
            if (!width.is_zero() && width.top() < -40)
                break;
            dyadic middle = add(a, b);
            middle.e -= 1;
            int const s = side(middle);
            if (s == 0)
                return ball::exact(middle);                     // erf(m) = y exactement
            if (s == 1)
                b = middle;
            else if (s == -1)
                a = middle;
            else
                break;
        }
        // Newton par intervalles.
        ball const two_over_sqrt_pi = div(integer_ball(2), *sqrt(pi(w), w), w);
        dyadic centre = add(a, b);
        centre.e -= 1;
        ball X{centre, magnitude_up(add(b, -centre))};
        for (int i = 0; i < 64; ++i)
        {
            if (!X.radius.is_zero() && X.radius.log2_ceiling() < -p - 4)
                break;
            ball const m = ball::exact(X.center);
            // erf' décroît en |x| : sur X, entre (2/√π) e^(−M²) et (2/√π) e^(−μ²), M = max |x|, μ = min |x|.
            dyadic const M = to_dyadic(upper_abs(X));
            dyadic mu{};
            if (sign_of(X) != 2)
            {
                dyadic const r = to_dyadic(X.radius);
                mu = add(X.center.negative ? dyadic{false, X.center.m, X.center.e} : X.center, -r);
            }
            ball const lowest = mul(two_over_sqrt_pi, exp(-ball::exact(mul(M, M)), w), w);
            ball const highest = mul(two_over_sqrt_pi, exp(-ball::exact(mul(mu, mu)), w), w);
            dyadic const L = add(lowest.center, -to_dyadic(lowest.radius)), H = add(highest.center, to_dyadic(highest.radius));
            dyadic mid = add(L, H);
            if (!mid.is_zero())
                mid.e -= 1;
            ball const derivative{mid, magnitude_up(add(H, -mid))};
            ball const next = add(m, -div(add(erf(m, w), -y, w), derivative, w), w);
            if (next.radius.infinite)
                return X;
            if (i > 2 && !(next.radius.log2_ceiling() < X.radius.log2_ceiling()))
            {
                X = next;
                break;                                          // plus de progrès : la précision d'entrée est atteinte
            }
            X = next;
        }
        return X;
    }

    // --- Nombres de Bernoulli B₂ₖ = (−1)^(k−1) 2k Tₖ / (2^(2k) (2^(2k) − 1)) ------------------

    struct bernoulli_table
    {
        std::mutex lock;
        std::vector<big> tangent;                               // T₁, T₂… (nombres tangents)

        // T₁ … Tₙ, recalculés en entier si n grandit (Brent et Harvey, algorithme TangentNumbers).
        big tangent_number(int k)
        {
            std::lock_guard<std::mutex> guard(lock);
            if (static_cast<int>(tangent.size()) < k)
            {
                int const n = k < 2 * static_cast<int>(tangent.size()) ? 2 * static_cast<int>(tangent.size()) : k;
                std::vector<big> T(static_cast<std::size_t>(n) + 1);
                T[1] = big(1);
                for (int i = 2; i <= n; ++i)
                    T[static_cast<std::size_t>(i)] = T[static_cast<std::size_t>(i) - 1] * big(static_cast<std::uint64_t>(i - 1));
                for (int i = 2; i <= n; ++i)
                    for (int j = i; j <= n; ++j)
                        T[static_cast<std::size_t>(j)] = T[static_cast<std::size_t>(j) - 1] * big(static_cast<std::uint64_t>(j - i))
                                                       + T[static_cast<std::size_t>(j)] * big(static_cast<std::uint64_t>(j - i + 2));
                tangent.assign(T.begin() + 1, T.end());
            }
            return tangent[static_cast<std::size_t>(k) - 1];
        }
    };
    inline bernoulli_table& bernoulli_numbers()
    {
        static bernoulli_table table;
        return table;
    }

    // B₂ₖ, exact, en boule ; log2 |B₂ₖ| approché.
    inline ball bernoulli(int k, int w)
    {
        big const t = bernoulli_numbers().tangent_number(k);
        dyadic const numerator{k % 2 == 0, t * big(static_cast<std::uint64_t>(2 * k)), 0};
        // 2^(2k) (2^(2k) − 1) = 2^(4k) − 2^(2k).
        ball const d = add(ball::exact({false, big(1), 4 * static_cast<std::int64_t>(k)}),
                           -ball::exact({false, big(1), 2 * static_cast<std::int64_t>(k)}), w);
        return div(ball::exact(numerator), d, w);
    }
    inline double log2_bernoulli(int k)
    {
        // |B₂ₖ| ≈ 2 (2k)! / (2π)^(2k).
        return 1 + std::lgamma(2.0 * k + 1) / 0.6931471805599453 - 2.0 * k * std::log2(2 * 3.141592653589793);
    }

    // ln Γ(z), z > 0 assez grand (au-delà de w/4) : Stirling.
    inline ball lgamma_stirling(ball const& z, int w, double z_low)
    {
        ball const half = ball::exact({false, big(1), -1});
        ball result = add(mul(add(z, -half, w), log(z, w), w), -z, w);
        result = add(result, scaled(log(scaled(pi(w), 1), w), -1), w);  // ½ ln 2π
        ball const z2 = mul(z, z, w);
        ball power = z;                                                  // z^(2k−1)
        int k = 1;
        for (;; ++k)
        {
            result = add(result, div(bernoulli(k, w), mul(integer_ball(2 * k * (2 * k - 1)), power, w), w), w);
            power = mul(power, z2, w);
            // Le premier terme omis majore le reste (z réel > 0).
            double const next = log2_bernoulli(k + 1) - std::log2((2.0 * k + 2) * (2 * k + 1)) - (2.0 * k + 1) * std::log2(z_low);
            if (next < -w - 4)
                return widened(result, remainder_bound(next));
            if (k > 20000)
                return ball::unbounded();
        }
    }

    // ln Γ(x) pour x > 0 : décalage, puis Stirling.
    inline ball lgamma_positive(ball const& x, int p)
    {
        int const w = p + 40;
        double const target = w / 4.0 + 8;
        double const low = lower_double(x);
        int const m = low >= target ? 0 : static_cast<int>(std::ceil(target - low));
        if (m == 0)
            return lgamma_stirling(x, w, low);
        ball const z = add(x, integer_ball(m), w);
        ball product = x;
        for (int i = 1; i < m; ++i)
            product = mul(product, add(x, integer_ball(i), w), w);
        return add(lgamma_stirling(z, w, low + m), -log(product, w), p);
    }

    // x contient-il un entier ≤ 0 (un pôle de Γ) ? 1 : sûrement pas ; 0 : x est ce pôle exactement ;
    // 2 : peut-être.
    inline int pole_status(ball const& x)
    {
        if (x.radius.infinite)
            return 2;
        double const c = approximate(x.center);
        if (c > 0.5 && sign_of(x) == 1)
            return 1;
        double const k = std::nearbyint(c);
        if (k > 0)
            return sign_of(x) == 1 ? 1 : 2;
        ball const d = add(x, integer_ball(static_cast<std::int64_t>(-k)), 128);
        int const s = sign_of(d);
        if (s == 0)
            return 0;
        return s == 2 ? 2 : 1;
    }

    // |sin πx|, pour la réflexion.
    inline ball sin_pi(ball const& x, int w) { return sin_cos(mul(pi(w), x, w), w, false); }

    inline ball lgamma(ball const& x, int p)
    {
        if (sign_of(x) == 1)
            return lgamma_positive(x, p);
        int const status = pole_status(x);
        if (status == 0)
            throw std::domain_error("wsl::real : lgamma en un pôle (entier négatif ou nul)");
        if (status == 2)
            return ball::unbounded();
        int const w = p + 40;
        ball s = sin_pi(x, w);
        s.center.negative = false;                              // |sin πx|
        ball const one_minus_x = add(integer_ball(1), -x, w);
        return add(log(div(pi(w), s, w), w), -lgamma_positive(one_minus_x, w), p);
    }

    inline ball tgamma(ball const& x, int p)
    {
        if (sign_of(x) == 1)
            return exp(lgamma_positive(x, p + 16), p);
        int const status = pole_status(x);
        if (status == 0)
            throw std::domain_error("wsl::real : tgamma en un pôle (entier négatif ou nul)");
        if (status == 2)
            return ball::unbounded();
        int const w = p + 40;
        ball const one_minus_x = add(integer_ball(1), -x, w);
        ball const g = exp(lgamma_positive(one_minus_x, w), w);    // Γ(1 − x)
        return div(pi(w), mul(sin_pi(x, w), g, w), p);
    }

    // γ d'Euler : Brent et McMillan, B1.
    inline ball euler_gamma(int p)
    {
        int const n = static_cast<int>(std::ceil((p + 10) * 0.6931471805599453 / 4)) + 1;
        int const K = static_cast<int>(std::ceil(4.9707 * n)) + 1;
        int const w = p + 40 + static_cast<int>(std::log2(K + 1.0));
        std::int64_t const n2 = static_cast<std::int64_t>(n) * n;
        ball term = integer_ball(1), harmonic = ball::exact({}), A = ball::exact({}), B = integer_ball(1);
        for (int k = 1; k <= K; ++k)
        {
            term = div(mul(term, integer_ball(n2), w), integer_ball(static_cast<std::int64_t>(k) * k), w);
            harmonic = add(harmonic, div(integer_ball(1), integer_ball(k), w), w);
            A = add(A, mul(term, harmonic, w), w);
            B = add(B, term, w);
        }
        ball const g = add(div(A, B, w), -log(integer_ball(n), w), p);
        // |erreur| < π e^(−4n).
        return widened(g, remainder_bound(std::log2(3.1415926535897932) - 4.0 * n * 1.4426950408889634));
    }
}
