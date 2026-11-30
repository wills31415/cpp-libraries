#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>

// Rationnel exact n/d · 2^e (n signé, d > 0, grands entiers), pour calculer exactement une
// constante qui est une fonction rationnelle des paramètres d'une loi (moyenne 1/λ, variance
// n p (1 − p)…), puis l'arrondir une fois au plus proche, pair en cas d'égalité (design/
// interfaces.md, décision 57). Un double est un rationnel dyadique : ses paramètres s'y
// écrivent sans perte. Lent (division bit à bit) : réservé à wsl::exact.

#include <wsl/floating_point_arithmetic/detail/primitives.hpp>
#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/random/detail/big.hpp>
#include <wsl/random/detail/rational.hpp>

#include <bit>
#include <concepts>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace wsl::inline WSL_DEFAULTS::probability::detail
{
    struct exact_rational
    {
        random::detail::signed_big n{};
        random::detail::big d{1};
        int e = 0;

        // Un double fini, exactement.
        static constexpr exact_rational of(double x)
        {
            exact_rational r;
            if (x == 0)
                return r;
            std::uint64_t const b = std::bit_cast<std::uint64_t>(x);
            int const biased = static_cast<int>((b >> 52) & 0x7ff);
            std::uint64_t m = b & ((std::uint64_t{1} << 52) - 1);
            if (biased != 0)
                m |= std::uint64_t{1} << 52;
            r.n = {x < 0, random::detail::big(m)};
            r.e = (biased == 0 ? 1 : biased) - 1075;
            return r;
        }
        static constexpr exact_rational of(float x) { return of(static_cast<double>(x)); }
        // Un entier, exactement.
        template <std::integral I>
        static constexpr exact_rational of(I k)
        {
            exact_rational r;
            bool const negative = k < 0;
            using U = std::make_unsigned_t<I>;
            U const magnitude = negative ? static_cast<U>(U(0) - static_cast<U>(k)) : static_cast<U>(k);
            r.n = {negative, random::detail::big(static_cast<std::uint64_t>(magnitude))};
            return r;
        }

        constexpr bool is_zero() const noexcept { return n.magnitude.is_zero(); }

        friend constexpr exact_rational operator-(exact_rational a)
        {
            a.n.negative = !a.n.negative && !a.is_zero();
            return a;
        }
        friend constexpr exact_rational operator+(exact_rational const& a, exact_rational const& b)
        {
            int const m = a.e < b.e ? a.e : b.e;
            auto const lift = [m](exact_rational const& x, random::detail::big const& other_d) {
                return random::detail::signed_big{x.n.negative, (x.n.magnitude * other_d).shifted_left(x.e - m)};
            };
            exact_rational r;
            r.n = lift(a, b.d) + lift(b, a.d);
            r.d = a.d * b.d;
            r.e = m;
            return r;
        }
        friend constexpr exact_rational operator-(exact_rational const& a, exact_rational const& b) { return a + (-b); }
        friend constexpr exact_rational operator*(exact_rational const& a, exact_rational const& b)
        {
            exact_rational r;
            r.n = a.n * b.n;
            r.d = a.d * b.d;
            r.e = a.e + b.e;
            return r;
        }
        // b ≠ 0.
        friend constexpr exact_rational operator/(exact_rational const& a, exact_rational const& b)
        {
            exact_rational r;
            r.n = {(a.n.negative != b.n.negative) && !a.is_zero(), a.n.magnitude * b.d};
            r.d = a.d * b.n.magnitude;
            r.e = a.e - b.e;
            return r;
        }

        // ⌊x⌋ pour x >= 0 (entier sur 64 bits).
        constexpr std::uint64_t floor_nonnegative() const
        {
            namespace rd = random::detail;
            if (is_zero() || n.negative)
                return 0;
            rd::big const num = e >= 0 ? n.magnitude.shifted_left(e) : n.magnitude;
            rd::big const den = e >= 0 ? d : d.shifted_left(-e);
            return rd::divide(num, den).quotient.bits_at(0);
        }

        // L'arrondi au plus proche (pair en cas d'égalité) dans T : sous-normaux, débordement (±∞).
        template <std::floating_point T>
            requires(std::numeric_limits<T>::digits <= 53)
        constexpr T rounded() const
        {
            if (is_zero())
                return T(0);
            namespace rd = random::detail;
            constexpr int P = std::numeric_limits<T>::digits;
            constexpr int emin = std::numeric_limits<T>::min_exponent - 1;      // plus petit exposant normal
            constexpr int emax = std::numeric_limits<T>::max_exponent - 1;
            // q = ⌊N 2^k / D⌋ d'au moins P + 3 bits ; valeur (q + reste/D) · 2^(e − k).
            int const k = (P + 3) - (n.magnitude.bit_length() - d.bit_length()) + 1;
            rd::big num = k >= 0 ? n.magnitude.shifted_left(k) : n.magnitude;
            rd::big den = k >= 0 ? d : d.shifted_left(-k);
            auto const [q, r] = rd::divide(num, den);
            bool const sticky = !r.is_zero();
            int const L = q.bit_length();
            int const E = L - 1 + e - k;                                        // 2^E <= |valeur| < 2^(E+1)
            int const p = E >= emin ? P : P - (emin - E);                      // précision effective
            int const drop = L - p;                                            // bits à retirer (>= 3 si normal)
            std::uint64_t keep = 0;
            bool up = false;
            if (drop <= L)
            {
                keep = drop >= L ? 0 : q.shifted_right(drop).bits_at(0);
                bool const half = drop >= 1 && q.bit(drop - 1);
                bool const below = drop >= 2 && q.any_below(drop - 1);
                up = half && (below || sticky || (keep & 1) != 0);
            }
            // drop > L : la valeur est sous la moitié du plus petit sous-normal, arrondie à 0.
            if (up)
                ++keep;
            int const scale = e - k + (drop > 0 ? drop : 0);
            double v = static_cast<double>(keep);
            // Débordement : au-delà du plus grand fini.
            if (keep != 0 && (std::bit_width(keep) - 1) + scale > emax)
                v = std::numeric_limits<double>::infinity();
            else
                v = floating_point_arithmetic::detail::scale_by_power_of_two(v, scale);
            T const t = static_cast<T>(v);
            return n.negative ? -t : t;
        }
    };

    // Les paramètres d'une loi, exactement : flottants, entiers, intensités p/q · 2^e,
    // double-doubles à l'échelle (hi + lo) · 2^e.
    constexpr exact_rational rational(double x) { return exact_rational::of(x); }
    constexpr exact_rational rational(float x) { return exact_rational::of(x); }
    template <std::integral I>
    constexpr exact_rational rational(I k) { return exact_rational::of(k); }
    constexpr exact_rational rational(random::detail::exact_rate const& r)
    {
        auto x = exact_rational::of(r.p) / exact_rational::of(r.q);
        x.e += r.e;
        return x;
    }
    constexpr exact_rational rational(random::detail::scaled const& v)
    {
        auto x = exact_rational::of(v.hi) + exact_rational::of(v.lo);
        x.e += v.e;
        return x;
    }

    // Le mode demandé est-il l'exact ?
    template <class... Mode>
    inline constexpr bool exact_requested_v = std::same_as<algorithm_of<Mode...>, exact_t>;
}
