#pragma once

// wsl::rational : les nombres rationnels ℚ, n/d sous forme réduite (d > 0, pgcd(n, d) = 1)
// (design/interfaces.md, décisions 59, 60, 62 et 74). Exact : toute opération rend la vraie
// valeur ; ℚ est un corps, clos par + − × ÷.
//
//   wsl::rational q(1, 3);                    // 1/3
//   q * 3 == 1;  q + wsl::rational(1, 6);     // 1/2
//   wsl::rational(0.1);                       // la valeur exacte du double 0.1 : 3602879701896397/2^55
//   static_cast<double>(q);                   // arrondi correct (au plus proche, pair)
//   wsl::integer(1) / 3;                      // un rationnel : ℤ n'est pas clos par la division
//
// Mélange : entiers machine et wsl::integer se convertissent implicitement (ℤ ⊂ ℚ) ; un flottant
// est refusé à la compilation (décision 60) ; wsl::rational(x) prend la valeur exacte d'un
// flottant fini, et refuse ±∞ et NaN (std::domain_error, décision 69).

#include <wsl/number.hpp>
#include <wsl/numbers/integer.hpp>

#include <bit>
#include <compare>
#include <concepts>
#include <cstdint>
#include <format>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace wsl
{
    class rational
    {
    public:
        constexpr rational() : denominator_(1) {}

        template <detail::numbers::machine_integer I>
        constexpr rational(I v) : numerator_(v), denominator_(1)
        {
        }
        constexpr rational(integer n) : numerator_(std::move(n)), denominator_(1) {}

        // n/d, réduit ; d = 0 : std::domain_error.
        constexpr rational(integer n, integer d) : numerator_(std::move(n)), denominator_(std::move(d))
        {
            if (denominator_.is_zero())
                throw std::domain_error("wsl::rational : dénominateur nul");
            reduce();
        }

        // La valeur exacte d'un flottant fini (un rationnel dyadique) ; ±∞ et NaN :
        // std::domain_error (décision 69).
        template <std::floating_point F>
            requires number<F>
        constexpr explicit rational(F x) : denominator_(1)
        {
            if (!(x == x) || x - x != 0)
                throw std::domain_error("wsl::rational : ±∞ et NaN ne sont pas des rationnels");
            double const d = static_cast<double>(x);
            if (d == 0)
                return;
            std::uint64_t const b = std::bit_cast<std::uint64_t>(d);
            int const biased = static_cast<int>((b >> 52) & 0x7ff);
            std::uint64_t m = b & ((std::uint64_t{1} << 52) - 1);
            int e = biased - 1075;
            if (biased == 0)
                e = -1074;
            else
                m |= std::uint64_t{1} << 52;
            int const t = std::countr_zero(m);                  // m impair, puis 2^e
            m >>= t;
            e += t;
            numerator_ = integer(m);
            if (e >= 0)
                numerator_ = numerator_ * integer(2).pow(static_cast<unsigned>(e));
            else
                denominator_ = integer(2).pow(static_cast<unsigned>(-e));
            if (d < 0)
                numerator_ = -numerator_;
        }

        constexpr integer const& numerator() const noexcept { return numerator_; }
        constexpr integer const& denominator() const noexcept { return denominator_; }
        constexpr int sign() const noexcept { return numerator_.sign(); }
        constexpr bool is_zero() const noexcept { return numerator_.is_zero(); }

        // q^k, k entier (q ≠ 0 si k < 0).
        constexpr rational pow(int k) const
        {
            if (k < 0)
            {
                if (is_zero())
                    throw std::domain_error("wsl::rational : 0 à une puissance négative");
                return rational(denominator_, numerator_).pow(-k);
            }
            rational r;
            r.numerator_ = numerator_.pow(static_cast<unsigned>(k));
            r.denominator_ = denominator_.pow(static_cast<unsigned>(k));
            return r;                                           // déjà réduit
        }

        friend constexpr rational abs(rational q)
        {
            q.numerator_ = abs(q.numerator_);
            return q;
        }
        // ⌊q⌋ et ⌈q⌉.
        friend constexpr integer floor(rational const& q) { return div_euclid(q.numerator_, q.denominator_); }
        friend constexpr integer ceil(rational const& q) { return -floor(-q); }

        constexpr rational operator+() const { return *this; }
        constexpr rational operator-() const
        {
            rational r = *this;
            r.numerator_ = -r.numerator_;
            return r;
        }

        friend constexpr rational operator+(rational const& a, rational const& b)
        {
            return rational(a.numerator_ * b.denominator_ + b.numerator_ * a.denominator_, a.denominator_ * b.denominator_);
        }
        friend constexpr rational operator-(rational const& a, rational const& b) { return a + (-b); }
        friend constexpr rational operator*(rational const& a, rational const& b)
        {
            return rational(a.numerator_ * b.numerator_, a.denominator_ * b.denominator_);
        }
        // b = 0 : std::domain_error.
        friend constexpr rational operator/(rational const& a, rational const& b)
        {
            if (b.is_zero())
                throw std::domain_error("wsl::rational : division par zéro");
            return rational(a.numerator_ * b.denominator_, a.denominator_ * b.numerator_);
        }

        constexpr rational& operator+=(rational const& b) { return *this = *this + b; }
        constexpr rational& operator-=(rational const& b) { return *this = *this - b; }
        constexpr rational& operator*=(rational const& b) { return *this = *this * b; }
        constexpr rational& operator/=(rational const& b) { return *this = *this / b; }

        friend constexpr std::strong_ordering operator<=>(rational const& a, rational const& b)
        {
            return a.numerator_ * b.denominator_ <=> b.numerator_ * a.denominator_;
        }
        friend constexpr bool operator==(rational const& a, rational const& b) noexcept
        {
            return a.numerator_ == b.numerator_ && a.denominator_ == b.denominator_;   // forme réduite unique
        }

        // Arrondi correct (au plus proche, pair) dans float ou double, sous-normaux et débordement compris.
        template <std::floating_point F>
            requires number<F>
        constexpr explicit operator F() const
        {
            if (is_zero())
                return F(0);
            using magnitude = detail::integers::big;
            magnitude const& n = numerator_.magnitude_;
            magnitude const& d = denominator_.magnitude_;
            // q = ⌊n 2^k / d⌋ sur au moins p + 3 bits ; valeur (q + δ) 2^(−k).
            constexpr int P = std::numeric_limits<F>::digits;
            int const k = (P + 3) - (n.bit_length() - d.bit_length()) + 1;
            auto const [q, r] = detail::integers::divide(k >= 0 ? n.shifted_left(k) : n.shifted_right(-k), d);
            bool sticky = !r.is_zero();
            if (k < 0 && n.any_below(-k))
                sticky = true;                                  // bits de n perdus au décalage
            return detail::integers::round_scaled<F>(numerator_.negative_, q, -k, sticky);
        }

        // « n/d », ou « n » si d = 1.
        friend constexpr std::string to_string(rational const& q)
        {
            std::string s = to_string(q.numerator_);
            if (!(q.denominator_ == 1))
                s += "/" + to_string(q.denominator_);
            return s;
        }
        friend std::ostream& operator<<(std::ostream& os, rational const& q) { return os << to_string(q); }

        // Refus des mélanges avec un flottant (décision 60).
#define WSL_RATIONAL_REFUSE(op)                                                                                        \
        template <std::floating_point F>                                                                               \
        friend constexpr rational operator op(rational const&, F)                                                      \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<F>();                                                                 \
            return {};                                                                                                 \
        }                                                                                                              \
        template <std::floating_point F>                                                                               \
        friend constexpr rational operator op(F, rational const&)                                                      \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<F>();                                                                 \
            return {};                                                                                                 \
        }
        WSL_RATIONAL_REFUSE(+)
        WSL_RATIONAL_REFUSE(-)
        WSL_RATIONAL_REFUSE(*)
        WSL_RATIONAL_REFUSE(/)
#undef WSL_RATIONAL_REFUSE
        template <std::floating_point F>
        friend constexpr bool operator==(rational const&, F)
        {
            detail::numbers::refuse_floating_mix<F>();
            return false;
        }
        template <std::floating_point F>
        friend constexpr std::strong_ordering operator<=>(rational const&, F)
        {
            detail::numbers::refuse_floating_mix<F>();
            return std::strong_ordering::equal;
        }

    private:
        constexpr void reduce()
        {
            if (denominator_.sign() < 0)
            {
                numerator_ = -numerator_;
                denominator_ = -denominator_;
            }
            integer const g = gcd(numerator_, denominator_);
            if (!(g == 1))
            {
                numerator_ = div_euclid(numerator_, g);       // exacte : g divise n et d
                denominator_ = div_euclid(denominator_, g);
            }
        }

        integer numerator_;
        integer denominator_;
    };

    // ℤ n'est pas clos par la division : le quotient exact (déclaré dans wsl::integer).
    constexpr rational operator/(integer const& a, integer const& b)
    {
        if (b.is_zero())
            throw std::domain_error("wsl::integer : division par zéro");
        return rational(a, b);
    }
}

template <>
struct std::formatter<wsl::rational> : std::formatter<std::string_view>
{
    auto format(wsl::rational const& q, std::format_context& context) const
    {
        return std::formatter<std::string_view>::format(to_string(q), context);
    }
};
