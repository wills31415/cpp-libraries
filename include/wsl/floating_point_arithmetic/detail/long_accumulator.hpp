#pragma once

#include <wsl/modes.hpp>
#include <wsl/floating_point_arithmetic/detail/primitives.hpp>

// Accumulateur long (Kulisch) : somme exacte de doubles et de produits de doubles, arrondie une
// seule fois à la fin (design/interfaces.md, décision 52). Le bit 0 vaut 2^-2148 : l'accumulateur
// contient sans perte tout produit a·b de doubles finis (|a·b| entre 2^-2148 et 2^2048). Un
// produit est calculé exactement sur ses mantisses entières (106 bits), sans two_product : ni
// dépassement ni sous-normal intermédiaire. Représentation du « petit superaccumulateur » de
// Neal (2015) : des tranches de 32 bits, chacune dans un entier signé de 64 bits, si bien qu'un
// terme s'ajoute à trois tranches sans propager de retenue ; les retenues sont propagées tous
// les 2^30 termes, et à l'arrondi.
//
//   long_accumulator s;
//   s.add(x); s.add_product(a, b);
//   double r = s.rounded();                 // arrondi correct (au plus proche, pair) de la somme exacte
//   float f = s.rounded<float>();           // un seul arrondi, vers float
//
// Valeurs spéciales comme IEEE 754 : un NaN, ou +∞ et −∞ ensemble, donnent NaN ; un infini
// l'emporte sur tout terme fini ; un produit ∞ × 0 donne NaN. Une somme exactement nulle rend
// +0 (comme x + (−x) au plus proche), sauf si tous les termes sont des −0. Le résultat ne
// dépend pas de l'ordre des termes.

#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace wsl::floating_point_arithmetic::detail
{
    class long_accumulator
    {
    public:
        static constexpr int words = 67;
        static constexpr int offset = 2148;   // le bit 0 vaut 2^-offset

        constexpr long_accumulator() noexcept = default;

        constexpr void add(double x) noexcept
        {
            has_term_ = true;
            std::uint64_t const bits = std::bit_cast<std::uint64_t>(x);
            bool const negative = (bits >> 63) != 0;
            int const biased = static_cast<int>((bits >> 52) & 0x7ff);
            std::uint64_t mantissa = bits & ((std::uint64_t{1} << 52) - 1);
            if (biased == 0x7ff)
            {
                special(x);
                return;
            }
            if (biased == 0 && mantissa == 0)
            {
                all_negative_zero_ = all_negative_zero_ && negative;
                return;
            }
            all_negative_zero_ = false;
            int exponent = biased - 1075;               // x = mantissa · 2^exponent
            if (biased == 0)
                exponent = -1074;
            else
                mantissa |= std::uint64_t{1} << 52;
            add_at(mantissa, exponent + offset, negative);
        }

        constexpr void add_product(double a, double b) noexcept
        {
            has_term_ = true;
            std::uint64_t const ab = std::bit_cast<std::uint64_t>(a), bb = std::bit_cast<std::uint64_t>(b);
            int const ea = static_cast<int>((ab >> 52) & 0x7ff), eb = static_cast<int>((bb >> 52) & 0x7ff);
            if (ea == 0x7ff || eb == 0x7ff)
            {
                special(a * b);                          // ∞ × 0 : NaN, comme IEEE
                return;
            }
            bool const negative = ((ab ^ bb) >> 63) != 0;
            std::uint64_t ma = ab & ((std::uint64_t{1} << 52) - 1), mb = bb & ((std::uint64_t{1} << 52) - 1);
            if ((ea == 0 && ma == 0) || (eb == 0 && mb == 0))
            {
                all_negative_zero_ = all_negative_zero_ && negative;
                return;
            }
            all_negative_zero_ = false;
            int xa = ea - 1075, xb = eb - 1075;
            if (ea == 0)
                xa = -1074;
            else
                ma |= std::uint64_t{1} << 52;
            if (eb == 0)
                xb = -1074;
            else
                mb |= std::uint64_t{1} << 52;
            uint128 const p = static_cast<uint128>(ma) * mb;
            int const position = xa + xb + offset;      // >= 0 : xa + xb >= -2148
            add_at(static_cast<std::uint64_t>(p), position, negative);
            add_at(static_cast<std::uint64_t>(p >> 64), position + 64, negative);
            count_ += 1;   // deux termes
        }

        // ± v · 2^exponent, v < 2^64 entier, exponent >= −2148 (pour le grand accumulateur).
        constexpr void add_scaled(std::uint64_t v, int exponent, bool negative) noexcept
        {
            has_term_ = true;
            all_negative_zero_ = false;
            add_at(v, exponent + offset, negative);
        }

        constexpr void add(long_accumulator const& other) noexcept
        {
            normalize();
            long_accumulator o = other;
            o.normalize();
            for (int i = 0; i < chunks; ++i)
                c_[i] += o.c_[i];
            count_ = 1;
            nan_ = nan_ || other.nan_;
            plus_infinity_ = plus_infinity_ || other.plus_infinity_;
            minus_infinity_ = minus_infinity_ || other.minus_infinity_;
            all_negative_zero_ = all_negative_zero_ && other.all_negative_zero_;
            has_term_ = has_term_ || other.has_term_;
        }

        // Signe de la somme exacte des termes finis (−1, 0 ou 1), sans arrondi : vaut même pour une
        // somme plus petite que le plus petit sous-normal. Les termes infinis et NaN sont ignorés.
        constexpr int sign() const noexcept
        {
            long_accumulator s = *this;
            s.normalize();
            if (s.c_[chunks - 1] < 0)
                return -1;
            for (int i = chunks - 1; i >= 0; --i)
                if (s.c_[i] != 0)
                    return 1;
            return 0;
        }

        // Arrondi correct, au plus proche (pair), de la somme exacte vers T (float ou double).
        template <class T = double>
            requires std::is_same_v<T, double> || std::is_same_v<T, float>
        constexpr T rounded() const noexcept
        {
            using limits = std::numeric_limits<T>;
            if (nan_ || (plus_infinity_ && minus_infinity_))
                return limits::quiet_NaN();
            if (plus_infinity_)
                return limits::infinity();
            if (minus_infinity_)
                return -limits::infinity();
            // Valeur en complément à deux sur des mots de 64 bits, retenues propagées.
            std::uint64_t w[words]{};
            std::int64_t carry = 0;
            for (int i = 0; i < chunks; ++i)
            {
                std::int64_t const v = c_[i] + carry;
                std::uint64_t const piece = static_cast<std::uint64_t>(v) & 0xffffffffu;
                carry = v >> 32;                                   // décalage arithmétique
                w[i / 2] |= piece << (32 * (i % 2));
            }
            bool const negative = carry < 0;
            std::uint64_t m[words];
            for (int i = 0; i < words; ++i)
                m[i] = negative ? ~w[i] : w[i];
            if (negative)                               // valeur absolue : −w = ~w + 1
                for (int i = 0; i < words && ++m[i] == 0; ++i)
                {
                }
            int top = -1;
            for (int i = words - 1; i >= 0 && top < 0; --i)
                if (m[i] != 0)
                    top = 64 * i + 63 - std::countl_zero(m[i]);
            if (top < 0)
                return has_term_ && all_negative_zero_ ? T(-0.0) : T(0.0);
            constexpr int precision = limits::digits;                 // 53, 24
            constexpr int lowest = limits::min_exponent - precision;  // −1074, −149 : exposant du plus petit sous-normal
            constexpr int highest = limits::max_exponent;             // 1024, 128
            int const value_top = top - offset;                       // 2^value_top <= |s| < 2^(value_top + 1)
            if (value_top >= highest)
                return negative ? -limits::infinity() : limits::infinity();
            int low = top - (precision - 1);                          // bit de poids le plus faible gardé
            if (low - offset < lowest)
                low = lowest + offset;
            std::uint64_t kept = 0;
            for (int b = top; b >= low; --b)
                kept = (kept << 1) | bit(m, b);
            bool const round_bit = low >= 1 && bit(m, low - 1) != 0;
            bool sticky = false;
            if (low >= 2)
            {
                int const b = low - 2;                                // bits 0..b
                std::uint64_t const mask = (b % 64 == 63) ? ~std::uint64_t{0} : ((std::uint64_t{1} << (b % 64 + 1)) - 1);
                sticky = (m[b / 64] & mask) != 0;
                for (int i = b / 64 - 1; i >= 0 && !sticky; --i)
                    sticky = m[i] != 0;
            }
            if (round_bit && (sticky || (kept & 1) != 0))
                ++kept;
            int exponent = low - offset;                              // |r| = kept · 2^exponent
            if (kept >> precision)                                    // retenue : 2^precision
            {
                kept >>= 1;
                ++exponent;
            }
            if (exponent + precision - 1 >= highest)
                return negative ? -limits::infinity() : limits::infinity();
            T r = compose<T>(kept, exponent);
            return negative ? -r : r;
        }

    private:
        static constexpr std::uint64_t bit(std::uint64_t const* m, int b) noexcept { return (m[b / 64] >> (b % 64)) & 1; }

        // kept · 2^exponent, exact (kept < 2^precision ; normal ou sous-normal).
        template <class T>
        static constexpr T compose(std::uint64_t kept, int exponent) noexcept
        {
            using limits = std::numeric_limits<T>;
            constexpr int precision = limits::digits;
            using U = std::conditional_t<std::is_same_v<T, double>, std::uint64_t, std::uint32_t>;
            constexpr int bias = limits::max_exponent - 1;
            if (kept < (std::uint64_t{1} << (precision - 1)))          // sous-normal (exponent est le plus bas)
                return std::bit_cast<T>(static_cast<U>(kept));
            int const biased = exponent + precision - 1 + bias;
            U const bits = (static_cast<U>(biased) << (precision - 1)) | static_cast<U>(kept & ((std::uint64_t{1} << (precision - 1)) - 1));
            return std::bit_cast<T>(bits);
        }

        constexpr void special(double x) noexcept
        {
            all_negative_zero_ = false;
            if (x != x)
                nan_ = true;
            else if (x > 0)
                plus_infinity_ = true;
            else
                minus_infinity_ = true;
        }

        // ± v · 2^position, v < 2^64 : trois tranches de 32 bits, sans retenue.
        constexpr void add_at(std::uint64_t v, int position, bool negative) noexcept
        {
            if (v == 0)
                return;
            int const i = position / 32, s = position % 32;
            uint128 const u = static_cast<uint128>(v) << s;      // < 2^96
            auto const p0 = static_cast<std::int64_t>(static_cast<std::uint64_t>(u) & 0xffffffffu);
            auto const p1 = static_cast<std::int64_t>(static_cast<std::uint64_t>(u >> 32) & 0xffffffffu);
            auto const p2 = static_cast<std::int64_t>(static_cast<std::uint64_t>(u >> 64));
            std::int64_t const sign = -static_cast<std::int64_t>(negative);           // sans branche : signes aléatoires
            c_[i] += (p0 ^ sign) - sign;
            c_[i + 1] += (p1 ^ sign) - sign;
            c_[i + 2] += (p2 ^ sign) - sign;
            if (++count_ >= (std::int64_t{1} << 30))
                normalize();
        }

        // Retenues propagées : chaque tranche ramenée dans [0, 2^32), la dernière signée. Hors ligne :
        // rare, elle ne doit pas empêcher l'intégration de add.
        [[gnu::noinline]] constexpr void normalize() noexcept
        {
            std::int64_t carry = 0;
            for (int i = 0; i < chunks - 1; ++i)
            {
                std::int64_t const v = c_[i] + carry;
                c_[i] = v & 0xffffffff;
                carry = v >> 32;
            }
            c_[chunks - 1] += carry;
            count_ = 0;
        }

        static constexpr int chunks = 2 * words;
        std::int64_t c_[chunks]{};
        std::int64_t count_ = 0;
        bool nan_ = false, plus_infinity_ = false, minus_infinity_ = false, all_negative_zero_ = true, has_term_ = false;
    };

    // Grand superaccumulateur de Neal (2015) : une case de 64 bits par signe et exposant, où les
    // mantisses s'ajoutent sans décalage ; une case est versée dans le petit accumulateur tous les
    // 2^11 termes, et toutes à l'arrondi. Plus rapide sur les longues sommes ; même résultat que
    // long_accumulator (40 Kio : pour les sommes de plusieurs milliers de termes).
    class large_long_accumulator
    {
    public:
        constexpr large_long_accumulator() noexcept
        {
            for (int& r : remaining_)
                r = capacity;
        }

        constexpr void add(double x) noexcept
        {
            std::uint64_t const bits = std::bit_cast<std::uint64_t>(x);
            int const index = static_cast<int>(bits >> 52);          // signe et exposant
            int const biased = index & 0x7ff;
            std::uint64_t mantissa = bits & ((std::uint64_t{1} << 52) - 1);
            if (biased == 0x7ff || (biased == 0 && mantissa == 0))
            {
                small_.add(x);                                       // spéciaux et zéros signés
                return;
            }
            if (biased != 0)
                mantissa |= std::uint64_t{1} << 52;
            sum_[index] += mantissa;
            if (--remaining_[index] == 0)
                flush(index);
        }

        // a · b : avec une fma matérielle, et quand le produit est loin des bornes (exposant de
        // 2^-968 à 2^1021, ni sous-normal ni dépassement), produit et erreur exacts par
        // two_product, deux doubles ajoutés aux cases ; sinon par les mantisses entières.
        constexpr void add_product(double a, double b) noexcept
        {
            if constexpr (hardware_fma)
            {
                if (!std::is_constant_evaluated())
                {
                    int const ea = static_cast<int>((std::bit_cast<std::uint64_t>(a) >> 52) & 0x7ff);
                    int const eb = static_cast<int>((std::bit_cast<std::uint64_t>(b) >> 52) & 0x7ff);
                    int const e = ea + eb - 2046;
                    if (ea != 0 && eb != 0 && ea != 0x7ff && eb != 0x7ff && e >= -968 && e <= 1021)
                    {
                        auto const [product, error] = two_product(a, b);
                        add(product);
                        add(error);
                        return;
                    }
                }
            }
            small_.add_product(a, b);
        }

        constexpr double rounded() const noexcept { return merged().rounded(); }
        template <class T>
        constexpr T rounded() const noexcept
        {
            return merged().template rounded<T>();
        }

        // Le petit accumulateur équivalent (toutes les cases versées).
        constexpr long_accumulator merged() const noexcept
        {
            long_accumulator s = small_;
            for (int i = 0; i < 4096; ++i)
                if (sum_[i] != 0)
                    s.add_scaled(sum_[i], exponent_of(i), (i & 0x800) != 0);
            return s;
        }

    private:
        static constexpr int capacity = 1 << 11;                     // 2^11 mantisses < 2^53 : < 2^64

        static constexpr int exponent_of(int index) noexcept
        {
            int const biased = index & 0x7ff;
            return biased == 0 ? -1074 : biased - 1075;
        }

        constexpr void flush(int index) noexcept
        {
            small_.add_scaled(sum_[index], exponent_of(index), (index & 0x800) != 0);
            sum_[index] = 0;
            remaining_[index] = capacity;
        }

        long_accumulator small_;
        std::uint64_t sum_[4096]{};
        int remaining_[4096]{};
    };
}
