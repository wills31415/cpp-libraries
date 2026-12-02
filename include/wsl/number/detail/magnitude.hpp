#pragma once

// Grands entiers non signés (valeur absolue de wsl::integer ; conversion exacte des littéraux _q) : addition, soustraction,
// multiplication, décalages, comparaison, division euclidienne. Mots de 64 bits, poids faible
// d'abord, sans mot nul de tête. constexpr. Venus des tirages exacts de random (même code, mêmes
// résultats) ; random::detail::big en est un alias.

#include <algorithm>
#include <bit>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace wsl::detail::integers
{
    __extension__ typedef unsigned __int128 uint128;

    struct big_division;

    class big
    {
    public:
        friend constexpr big_division divide(big const& a, big const& b);

        constexpr big() = default;
        constexpr explicit big(std::uint64_t v)
        {
            if (v != 0)
                words_.push_back(v);
        }

        // Entier dont les chiffres en base 2^64 sont donnés poids fort d'abord.
        static constexpr big from_digits(std::vector<std::uint64_t> const& most_significant_first)
        {
            big r;
            r.words_.assign(most_significant_first.rbegin(), most_significant_first.rend());
            r.trim();
            return r;
        }

        constexpr bool is_zero() const noexcept { return words_.empty(); }

        constexpr int bit_length() const noexcept
        {
            if (words_.empty())
                return 0;
            return static_cast<int>(64 * (words_.size() - 1)) + std::bit_width(words_.back());
        }

        constexpr bool bit(int i) const noexcept
        {
            auto const word = static_cast<std::size_t>(i / 64);
            return word < words_.size() && ((words_[word] >> (i % 64)) & 1) != 0;
        }

        // Un bit à 1 strictement sous le rang i ?
        constexpr bool any_below(int i) const noexcept
        {
            if (i <= 0)
                return false;
            auto const full = static_cast<std::size_t>(i / 64);
            for (std::size_t w = 0; w < std::min(full, words_.size()); ++w)
                if (words_[w] != 0)
                    return true;
            if (full < words_.size() && i % 64 != 0)
                return (words_[full] & ((std::uint64_t{1} << (i % 64)) - 1)) != 0;
            return false;
        }

        // Les 64 bits de rang [i, i + 64).
        constexpr std::uint64_t bits_at(int i) const noexcept
        {
            auto const word = static_cast<std::size_t>(i / 64);
            int const shift = i % 64;
            std::uint64_t const low = word < words_.size() ? words_[word] >> shift : 0;
            std::uint64_t const high = (shift != 0 && word + 1 < words_.size()) ? words_[word + 1] << (64 - shift) : 0;
            return low | high;
        }

        constexpr big shifted_left(int n) const
        {
            if (is_zero() || n == 0)
                return *this;
            big r;
            auto const whole = static_cast<std::size_t>(n / 64);
            int const shift = n % 64;
            r.words_.assign(whole, 0);
            std::uint64_t carry = 0;
            for (std::uint64_t w : words_)
            {
                r.words_.push_back(shift == 0 ? w : (w << shift) | carry);
                carry = shift == 0 ? 0 : w >> (64 - shift);
            }
            if (carry != 0)
                r.words_.push_back(carry);
            return r;
        }

        constexpr big shifted_right(int n) const
        {
            big r;
            auto const whole = static_cast<std::size_t>(n / 64);
            if (whole >= words_.size())
                return r;
            int const shift = n % 64;
            for (std::size_t i = whole; i < words_.size(); ++i)
            {
                std::uint64_t w = words_[i] >> shift;
                if (shift != 0 && i + 1 < words_.size())
                    w |= words_[i + 1] << (64 - shift);
                r.words_.push_back(w);
            }
            r.trim();
            return r;
        }

        friend constexpr big operator+(big const& a, big const& b)
        {
            big r;
            std::size_t const n = std::max(a.words_.size(), b.words_.size());
            r.words_.resize(n + 1, 0);
            std::uint64_t carry = 0;
            for (std::size_t i = 0; i < n; ++i)
            {
                uint128 const s = uint128{i < a.words_.size() ? a.words_[i] : 0} + (i < b.words_.size() ? b.words_[i] : 0) + carry;
                r.words_[i] = static_cast<std::uint64_t>(s);
                carry = static_cast<std::uint64_t>(s >> 64);
            }
            r.words_[n] = carry;
            r.trim();
            return r;
        }

        // a − b, pour a >= b.
        friend constexpr big operator-(big const& a, big const& b)
        {
            big r;
            r.words_.resize(a.words_.size(), 0);
            std::uint64_t borrow = 0;
            for (std::size_t i = 0; i < a.words_.size(); ++i)
            {
                std::uint64_t const bi = i < b.words_.size() ? b.words_[i] : 0;
                std::uint64_t const d = a.words_[i] - bi - borrow;
                borrow = (a.words_[i] < bi || (a.words_[i] == bi && borrow != 0)) ? 1 : 0;
                r.words_[i] = d;
            }
            r.trim();
            return r;
        }

        friend constexpr big operator*(big const& a, big const& b)
        {
            big r;
            if (a.is_zero() || b.is_zero())
                return r;
            r.words_.assign(a.words_.size() + b.words_.size(), 0);
            for (std::size_t i = 0; i < a.words_.size(); ++i)
            {
                std::uint64_t carry = 0;
                for (std::size_t j = 0; j < b.words_.size(); ++j)
                {
                    uint128 const t = uint128{a.words_[i]} * b.words_[j] + r.words_[i + j] + carry;
                    r.words_[i + j] = static_cast<std::uint64_t>(t);
                    carry = static_cast<std::uint64_t>(t >> 64);
                }
                r.words_[i + b.words_.size()] = carry;
            }
            r.trim();
            return r;
        }

        friend constexpr std::strong_ordering operator<=>(big const& a, big const& b) noexcept
        {
            if (a.words_.size() != b.words_.size())
                return a.words_.size() <=> b.words_.size();
            for (std::size_t i = a.words_.size(); i-- > 0;)
                if (a.words_[i] != b.words_[i])
                    return a.words_[i] <=> b.words_[i];
            return std::strong_ordering::equal;
        }
        friend constexpr bool operator==(big const&, big const&) = default;

        // Plus grand commun diviseur (algorithme binaire, en place : aucune allocation par tour).
        friend constexpr big gcd(big a, big b)
        {
            if (a.is_zero())
                return b;
            if (b.is_zero())
                return a;
            int const za = a.trailing_zeros(), zb = b.trailing_zeros();
            a.shift_right_in_place(za);
            b.shift_right_in_place(zb);
            for (;;)                                            // a et b impairs
            {
                auto const c = a <=> b;
                if (c == 0)
                    break;
                if (c < 0)
                    std::swap(a.words_, b.words_);
                a.subtract_in_place(b);                         // a − b, pair et > 0
                a.shift_right_in_place(a.trailing_zeros());
            }
            return a.shifted_left(za < zb ? za : zb);
        }

    private:
        constexpr void trim() noexcept
        {
            while (!words_.empty() && words_.back() == 0)
                words_.pop_back();
        }

        constexpr int trailing_zeros() const noexcept      // non nul
        {
            int k = 0;
            std::size_t i = 0;
            while (words_[i] == 0)
            {
                ++i;
                k += 64;
            }
            return k + std::countr_zero(words_[i]);
        }

        constexpr void shift_right_in_place(int n) noexcept
        {
            auto const whole = static_cast<std::size_t>(n / 64);
            int const shift = n % 64;
            std::size_t const size = words_.size();
            for (std::size_t i = 0; i + whole < size; ++i)
            {
                std::uint64_t w = words_[i + whole] >> shift;
                if (shift != 0 && i + whole + 1 < size)
                    w |= words_[i + whole + 1] << (64 - shift);
                words_[i] = w;
            }
            words_.resize(whole < size ? size - whole : 0);
            trim();
        }

        constexpr void subtract_in_place(big const& b) noexcept   // *this ≥ b
        {
            std::uint64_t borrow = 0;
            for (std::size_t i = 0; i < words_.size(); ++i)
            {
                std::uint64_t const bi = i < b.words_.size() ? b.words_[i] : 0;
                std::uint64_t const d = words_[i] - bi - borrow;
                borrow = (words_[i] < bi || (words_[i] == bi && borrow)) ? 1 : 0;
                words_[i] = d;
            }
            trim();
        }

        std::vector<std::uint64_t> words_;
    };

    // Division euclidienne (b > 0) : quotient et reste, par l'algorithme D de Knuth (TAOCP 2,
    // §4.3.1), mot par mot sur 128 bits.
    struct big_division
    {
        big quotient, remainder;
    };

    // Division par un entier d'un mot (d > 0), mot par mot sur 128 bits.
    struct big_by_word
    {
        big quotient;
        std::uint64_t remainder;
    };

    constexpr big_by_word divide(big const& a, std::uint64_t d)
    {
        int const n = (a.bit_length() + 63) / 64;
        std::vector<std::uint64_t> digits(static_cast<std::size_t>(n), 0);  // poids fort d'abord
        uint128 r = 0;
        for (int i = n - 1; i >= 0; --i)
        {
            uint128 const cur = (r << 64) | a.bits_at(64 * i);
            digits[static_cast<std::size_t>(n - 1 - i)] = static_cast<std::uint64_t>(cur / d);
            r = cur % d;
        }
        return {big::from_digits(digits), static_cast<std::uint64_t>(r)};
    }

    constexpr big_division divide(big const& a, big const& b)
    {
        if (a < b)
            return {big(), a};
        std::size_t const n = b.words_.size();
        if (n == 1)
        {
            auto [q, r] = divide(a, b.words_[0]);
            return {std::move(q), big(r)};
        }
        std::size_t const m = a.words_.size() - n;
        // Normalisation : le mot de tête du diviseur a son bit de poids fort à 1.
        int const s = std::countl_zero(b.words_.back());
        std::vector<std::uint64_t> v(n), u(m + n + 1);
        for (std::size_t i = n; i-- > 0;)
            v[i] = (b.words_[i] << s) | (s != 0 && i > 0 ? b.words_[i - 1] >> (64 - s) : 0);
        u[m + n] = s != 0 ? a.words_[m + n - 1] >> (64 - s) : 0;
        for (std::size_t i = m + n; i-- > 0;)
            u[i] = (a.words_[i] << s) | (s != 0 && i > 0 ? a.words_[i - 1] >> (64 - s) : 0);
        big q;
        q.words_.assign(m + 1, 0);
        constexpr uint128 base = uint128{1} << 64;
        for (std::size_t j = m + 1; j-- > 0;)
        {
            uint128 const numerator = (uint128{u[j + n]} << 64) | u[j + n - 1];
            uint128 qhat = numerator / v[n - 1], rhat = numerator % v[n - 1];
            while (qhat >= base || qhat * v[n - 2] > ((rhat << 64) | u[j + n - 2]))
            {
                --qhat;
                rhat += v[n - 1];
                if (rhat >= base)
                    break;
            }
            // u[j .. j + n] −= qhat · v
            std::uint64_t borrow = 0, carry = 0;
            for (std::size_t i = 0; i < n; ++i)
            {
                uint128 const p = qhat * v[i] + carry;
                carry = static_cast<std::uint64_t>(p >> 64);
                std::uint64_t const low = static_cast<std::uint64_t>(p);
                std::uint64_t const t = u[i + j] - low - borrow;
                borrow = (u[i + j] < low || (u[i + j] == low && borrow)) ? 1 : 0;
                u[i + j] = t;
            }
            std::uint64_t const t = u[j + n] - carry - borrow;
            bool const negative = u[j + n] < carry || (u[j + n] == carry && borrow);
            u[j + n] = t;
            if (negative)                                       // qhat trop grand d'un : rajouter v
            {
                --qhat;
                std::uint64_t c = 0;
                for (std::size_t i = 0; i < n; ++i)
                {
                    uint128 const sum = uint128{u[i + j]} + v[i] + c;
                    u[i + j] = static_cast<std::uint64_t>(sum);
                    c = static_cast<std::uint64_t>(sum >> 64);
                }
                u[j + n] += c;
            }
            q.words_[j] = static_cast<std::uint64_t>(qhat);
        }
        q.trim();
        big r;
        r.words_.resize(n);
        for (std::size_t i = 0; i < n; ++i)
            r.words_[i] = (u[i] >> s) | (s != 0 ? u[i + 1] << (64 - s) : 0);
        r.trim();
        return {std::move(q), std::move(r)};
    }


    // Grand entier signé (signe et valeur absolue), pour les bornes d'intervalles.
    struct signed_big
    {
        bool negative = false;
        big magnitude;

        friend constexpr signed_big operator+(signed_big const& a, signed_big const& b)
        {
            if (a.negative == b.negative)
                return {a.negative, a.magnitude + b.magnitude};
            if (!(a.magnitude < b.magnitude))
                return {a.negative && !(a.magnitude == b.magnitude), a.magnitude - b.magnitude};
            return {b.negative, b.magnitude - a.magnitude};
        }
        friend constexpr signed_big operator*(signed_big const& a, signed_big const& b)
        {
            big m = a.magnitude * b.magnitude;
            bool const negative = (a.negative != b.negative) && !m.is_zero();
            return {negative, std::move(m)};
        }
    };

    // (q + δ) · 2^e arrondi au plus proche (pair en cas d'égalité) dans T (float ou double), δ dans
    // [0, 1) et sticky = (δ > 0) ; si sticky, q doit avoir au moins p + 2 bits. Sous-normaux,
    // débordement (±∞).
    template <class T>
    constexpr T round_scaled(bool negative, big const& q, int e, bool sticky = false)
    {
        constexpr int P = std::numeric_limits<T>::digits;
        constexpr int emin = std::numeric_limits<T>::min_exponent - 1;
        constexpr int emax = std::numeric_limits<T>::max_exponent - 1;
        if (q.is_zero())
            return negative ? -T(0) : T(0);
        int const L = q.bit_length();
        int const E = L - 1 + e;                                   // 2^E ≤ valeur < 2^(E+1)
        if (E > emax)
            return negative ? -std::numeric_limits<T>::infinity() : std::numeric_limits<T>::infinity();
        int const precision = E >= emin ? P : P - (emin - E);      // bits gardés (sous-normal : moins)
        int const drop = L - precision;
        std::uint64_t keep = 0;
        bool up = false;
        if (drop <= 0)
            keep = q.bits_at(0);                                    // exact (sticky impossible ici)
        else if (drop <= L)
        {
            keep = drop >= L ? 0 : q.shifted_right(drop).bits_at(0);
            bool const half = q.bit(drop - 1);
            bool const below = (drop >= 2 && q.any_below(drop - 1)) || sticky;
            up = half && (below || (keep & 1) != 0);
        }
        // drop > L : sous la moitié du plus petit sous-normal, arrondi à 0.
        if (up)
            ++keep;
        int const scale = e + (drop > 0 ? drop : 0);
        if (keep != 0 && (std::bit_width(keep) - 1) + scale > emax)
            return negative ? -std::numeric_limits<T>::infinity() : std::numeric_limits<T>::infinity();
        double v = static_cast<double>(keep);
        for (int k = scale; k != 0;)                                // v · 2^scale, exact (résultat représentable)
        {
            int const step = k > 1000 ? 1000 : k < -1000 ? -1000 : k;
            v *= std::bit_cast<double>(static_cast<std::uint64_t>(step + 1023) << 52);
            k -= step;
        }
        T const t = static_cast<T>(v);
        return negative ? -t : t;
    }
}
