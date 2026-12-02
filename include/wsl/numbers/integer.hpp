#pragma once

// wsl::integer : les entiers relatifs ℤ, sans borne (design/interfaces.md, décisions 59, 60, 62
// et 74). Exact : toute opération rend la vraie valeur. ℤ n'est pas clos par la division :
// a / b est un wsl::rational (<wsl/numbers/rational>) ; la division euclidienne est div_euclid,
// rem_euclid.
//
//   wsl::integer n = wsl::integer(2).pow(200);        // 2²⁰⁰ exactement
//   n * 3 - 1;  n % … ;  wsl::gcd(n, wsl::integer(6));
//   static_cast<double>(n);                           // arrondi correct (au plus proche, pair)
//   wsl::integer("123456789012345678901234567890");   // depuis l'écriture décimale
//
// Mélange : un entier machine se mêle à tout ; un flottant est refusé à la compilation
// (décision 60) ; wsl::integer(x) convertit un flottant entier fini, et refuse le reste
// (std::domain_error, décision 69).

#include <wsl/number.hpp>
#include <wsl/number/detail/magnitude.hpp>

#include <algorithm>
#include <bit>
#include <compare>
#include <concepts>
#include <cstddef>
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
    class integer
    {
        using magnitude_type = detail::integers::big;

    public:
        constexpr integer() = default;

        template <detail::numbers::machine_integer I>
        constexpr integer(I v)
        {
            if constexpr (std::is_signed_v<I>)
            {
                negative_ = v < 0;
                using U = std::make_unsigned_t<I>;
                U const m = negative_ ? static_cast<U>(U(0) - static_cast<U>(v)) : static_cast<U>(v);
                magnitude_ = magnitude_type(static_cast<std::uint64_t>(m));
            }
            else
                magnitude_ = magnitude_type(static_cast<std::uint64_t>(v));
        }

        // Un flottant dont la valeur est un entier, exactement ; sinon std::domain_error (±∞, NaN,
        // partie fractionnaire).
        template <std::floating_point F>
            requires number<F>
        constexpr explicit integer(F x)
        {
            if (!(x == x) || x - x != 0)
                throw std::domain_error("wsl::integer : ±∞ et NaN ne sont pas des entiers");
            double const d = static_cast<double>(x);
            std::uint64_t const b = std::bit_cast<std::uint64_t>(d);
            int const biased = static_cast<int>((b >> 52) & 0x7ff);
            if (d == 0)
                return;
            int const e = biased - 1075;                       // d = m · 2^e
            std::uint64_t const m = (b & ((std::uint64_t{1} << 52) - 1)) | (std::uint64_t{1} << 52);
            if (biased == 0 || (e < 0 && (m & ((std::uint64_t{1} << (-e < 64 ? -e : 63)) - 1)) != 0) || e < -52)
                throw std::domain_error("wsl::integer : le flottant n'est pas un entier");
            negative_ = d < 0;
            magnitude_ = e >= 0 ? magnitude_type(m).shifted_left(e) : magnitude_type(m >> -e);
        }

        // Depuis l'écriture décimale : un signe facultatif, des chiffres ; sinon std::invalid_argument.
        constexpr explicit integer(std::string_view digits)
        {
            std::size_t i = 0;
            bool negative = false;
            if (i < digits.size() && (digits[i] == '-' || digits[i] == '+'))
                negative = digits[i++] == '-';
            if (i == digits.size())
                throw std::invalid_argument("wsl::integer : écriture décimale vide");
            for (; i < digits.size(); ++i)
            {
                if (digits[i] < '0' || digits[i] > '9')
                    throw std::invalid_argument("wsl::integer : caractère qui n'est pas un chiffre");
                magnitude_ = magnitude_ * magnitude_type(10) + magnitude_type(static_cast<std::uint64_t>(digits[i] - '0'));
            }
            negative_ = negative && !magnitude_.is_zero();
        }

        // −1, 0 ou 1.
        constexpr int sign() const noexcept { return magnitude_.is_zero() ? 0 : negative_ ? -1 : 1; }
        constexpr bool is_zero() const noexcept { return magnitude_.is_zero(); }
        // Nombre de bits de |n| (0 pour 0).
        constexpr int bit_length() const noexcept { return magnitude_.bit_length(); }

        // n^k, k ≥ 0 (0⁰ = 1), par exponentiation rapide.
        constexpr integer pow(unsigned k) const
        {
            integer result = 1, base = *this;
            for (; k != 0; k >>= 1)
            {
                if (k & 1)
                    result *= base;
                if (k > 1)
                    base *= base;
            }
            return result;
        }

        friend constexpr integer abs(integer n) noexcept
        {
            n.negative_ = false;
            return n;
        }

        constexpr integer operator+() const { return *this; }
        constexpr integer operator-() const
        {
            integer r = *this;
            r.negative_ = !r.negative_ && !r.is_zero();
            return r;
        }

        friend constexpr integer operator+(integer const& a, integer const& b)
        {
            integer r;
            if (a.negative_ == b.negative_)
            {
                r.magnitude_ = a.magnitude_ + b.magnitude_;
                r.negative_ = a.negative_;
            }
            else if (!(a.magnitude_ < b.magnitude_))
            {
                r.magnitude_ = a.magnitude_ - b.magnitude_;
                r.negative_ = a.negative_;
            }
            else
            {
                r.magnitude_ = b.magnitude_ - a.magnitude_;
                r.negative_ = b.negative_;
            }
            r.negative_ = r.negative_ && !r.is_zero();
            return r;
        }
        friend constexpr integer operator-(integer const& a, integer const& b) { return a + (-b); }
        friend constexpr integer operator*(integer const& a, integer const& b)
        {
            integer r;
            r.magnitude_ = a.magnitude_ * b.magnitude_;
            r.negative_ = a.negative_ != b.negative_ && !r.is_zero();
            return r;
        }
        // ℤ n'est pas clos par la division : le quotient exact, un rationnel (<wsl/numbers/rational>).
        friend constexpr rational operator/(integer const& a, integer const& b);

        constexpr integer& operator+=(integer const& b) { return *this = *this + b; }
        constexpr integer& operator-=(integer const& b) { return *this = *this - b; }
        constexpr integer& operator*=(integer const& b) { return *this = *this * b; }

        // Division euclidienne : a = q b + r, 0 ≤ r < |b| ; b = 0 : std::domain_error.
        friend constexpr integer div_euclid(integer const& a, integer const& b)
        {
            return euclid(a, b).first;
        }
        friend constexpr integer rem_euclid(integer const& a, integer const& b)
        {
            return euclid(a, b).second;
        }

        // Plus grand commun diviseur, ≥ 0 (gcd(0, 0) = 0), par l'algorithme binaire.
        friend constexpr integer gcd(integer const& a, integer const& b)
        {
            integer g;
            g.magnitude_ = gcd(a.magnitude_, b.magnitude_);
            return g;
        }

        friend constexpr std::strong_ordering operator<=>(integer const& a, integer const& b) noexcept
        {
            if (a.sign() != b.sign())
                return a.sign() <=> b.sign();
            auto const c = a.magnitude_ <=> b.magnitude_;
            return a.negative_ ? 0 <=> c : c;
        }
        friend constexpr bool operator==(integer const& a, integer const& b) noexcept
        {
            return a.negative_ == b.negative_ && a.magnitude_ == b.magnitude_;
        }

        // Arrondi correct (au plus proche, pair) dans float ou double ; ±∞ au-delà du plus grand fini.
        template <std::floating_point F>
            requires number<F>
        constexpr explicit operator F() const
        {
            return detail::integers::round_scaled<F>(negative_, magnitude_, 0);
        }

        // Vers un entier machine : std::domain_error si la valeur n'y tient pas.
        template <detail::numbers::machine_integer I>
        constexpr explicit operator I() const
        {
            using limits = std::numeric_limits<I>;
            if (bit_length() > 64 || *this < integer(limits::min()) || *this > integer(limits::max()))
                throw std::domain_error("wsl::integer : la valeur ne tient pas dans le type demandé");
            std::uint64_t const m = magnitude_.bits_at(0);
            if constexpr (std::is_signed_v<I>)
                return negative_ ? static_cast<I>(std::uint64_t(0) - m) : static_cast<I>(m);
            else
                return static_cast<I>(m);
        }

        // Écriture décimale (aussi wsl::to_string(n) : décision 76).
        friend constexpr std::string to_string(integer const& n);

        friend std::ostream& operator<<(std::ostream& os, integer const& n) { return os << to_string(n); }

        // Refus des mélanges avec un flottant (décision 60).
#define WSL_INTEGER_REFUSE(op)                                                                                         \
        template <std::floating_point F>                                                                               \
        friend constexpr integer operator op(integer const&, F)                                                        \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<F>();                                                                 \
            return {};                                                                                                 \
        }                                                                                                              \
        template <std::floating_point F>                                                                               \
        friend constexpr integer operator op(F, integer const&)                                                        \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<F>();                                                                 \
            return {};                                                                                                 \
        }
        WSL_INTEGER_REFUSE(+)
        WSL_INTEGER_REFUSE(-)
        WSL_INTEGER_REFUSE(*)
        WSL_INTEGER_REFUSE(/)
#undef WSL_INTEGER_REFUSE
        template <std::floating_point F>
        friend constexpr bool operator==(integer const&, F)
        {
            detail::numbers::refuse_floating_mix<F>();
            return false;
        }
        template <std::floating_point F>
        friend constexpr std::strong_ordering operator<=>(integer const&, F)
        {
            detail::numbers::refuse_floating_mix<F>();
            return std::strong_ordering::equal;
        }

    private:
        friend class rational;

        static constexpr std::pair<integer, integer> euclid(integer const& a, integer const& b)
        {
            if (b.is_zero())
                throw std::domain_error("wsl::integer : division par zéro");
            auto const [q, r] = detail::integers::divide(a.magnitude_, b.magnitude_);
            integer quotient, remainder;
            quotient.magnitude_ = q;
            remainder.magnitude_ = r;
            // Troncature de |a| / |b|, puis ajustement pour 0 ≤ r < |b|.
            quotient.negative_ = (a.negative_ != b.negative_) && !quotient.is_zero();
            if (a.negative_ && !remainder.is_zero())
            {
                remainder = abs(b) - remainder;
                quotient = b.negative_ ? quotient + 1 : quotient - 1;
            }
            return {quotient, remainder};
        }

        bool negative_ = false;
        magnitude_type magnitude_;
    };

    constexpr std::string to_string(integer const& n)
    {
        if (n.is_zero())
            return "0";
        std::string digits;
        auto m = n.magnitude_;
        constexpr std::uint64_t chunk = 10'000'000'000'000'000'000u;   // 10^19
        while (!m.is_zero())
        {
            auto [q, r] = detail::integers::divide(m, chunk);
            m = std::move(q);
            for (int k = 0; k < 19 && (r != 0 || !m.is_zero()); ++k)
            {
                digits.push_back(static_cast<char>('0' + r % 10));
                r /= 10;
            }
        }
        if (n.negative_)
            digits.push_back('-');
        return {digits.rbegin(), digits.rend()};
    }

    // n chiffres significatifs, arrondis au pair : wsl::to_string(integer(12345), 2) = "1.2e+04".
    inline std::string to_string(integer const& n, int digits)
    {
        std::string const text = to_string(n);
        bool const negative = text[0] == '-';
        detail::numbers::decimal_text d{negative, negative ? text.substr(1) : text, 0};
        d.exponent = static_cast<int>(d.digits.size()) - 1;
        detail::numbers::decimal_spec const spec{'g', digits};
        return detail::numbers::render(detail::numbers::round_digits_at(d, d.exponent - detail::numbers::significant_digits(spec) + 1), spec);
    }
}

template <>
struct std::formatter<wsl::integer>
{
    wsl::detail::numbers::decimal_spec spec;
    constexpr auto parse(std::format_parse_context& context)
    {
        return wsl::detail::numbers::parse_decimal_spec(context, spec, false, "");
    }
    auto format(wsl::integer const& n, std::format_context& context) const
    {
        auto const spec = wsl::detail::numbers::resolved(this->spec, context);
        namespace dn = wsl::detail::numbers;
        std::string text = wsl::to_string(n);
        if (spec.precision >= 0 || spec.type != 'g')
        {
            bool const negative = text[0] == '-';
            dn::decimal_text d{negative, negative ? text.substr(1) : text, 0};
            d.exponent = static_cast<int>(d.digits.size()) - 1;
            int const k = spec.type == 'f' ? -(spec.precision < 0 ? 6 : spec.precision)
                                           : d.exponent - dn::significant_digits(spec) + 1;
            text = dn::render(dn::round_digits_at(d, k), spec);
        }
        return std::ranges::copy(text, context.out()).out;
    }
};
