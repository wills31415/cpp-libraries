#pragma once

// wsl::real : les nombres réels calculables (design/interfaces.md, décisions 61, 64, 70 et 74 ;
// #108). Paresseux : un réel garde le graphe de son calcul et le réévalue à précision croissante,
// à la demande ; aucune opération n'arrondit. La lecture en double est l'arrondi correct de toute
// l'expression (Ziv sur le graphe entier), quand il est décidable.
//
//   wsl::real x = wsl::real(2);
//   wsl::real y = sqrt(x) * sqrt(x) - 2;      // rien n'est calculé : un graphe
//   static_cast<double>(sqrt(x));             // l'arrondi correct de √2
//   y.enclosure(200);                         // [a, b] rationnels, b − a ≤ 2⁻²⁰⁰, contient y
//   sqrt(x) < 1.5_q;                          // wsl::tribool : tranché (vrai)
//   y == 0;                                   // indécis : l'égalité d'un réel n'est pas décidable
//
// Indécidable (théorème de Richardson) : une lecture en double dont la valeur exacte est le
// milieu de deux doubles, une comparaison de deux réels égaux. Une valeur exactement nulle se lit
// +0 (le signe d'un zéro n'est pas décidable). Au plafond de précision, la lecture
// lève wsl::undecidable, la comparaison rend wsl::undecided.
//
// Sûr comme la bibliothèque standard entre fils (décision 70) : des nœuds partagés (comptage
// atomique), un cache par niveau de précision protégé par un verrou ; un résultat ne dépend que du
// graphe et du niveau, jamais de l'ordre des lectures.
//
// Mélange : entiers, wsl::integer, wsl::rational et constantes (0.1_q) se convertissent sans
// perte ; un flottant est refusé (décision 60) : wsl::real(x) prend la valeur exacte du flottant x.

#include <wsl/number.hpp>
#include <wsl/numbers/integer.hpp>
#include <wsl/numbers/interval.hpp>
#include <wsl/numbers/rational.hpp>
#include <wsl/numbers/real/detail/ball.hpp>

#include <array>
#include <concepts>
#include <cstdint>
#include <format>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace wsl
{
    namespace detail::reals
    {
        // Niveaux de précision : 64 · 2^k bits, k < levels (plafond : 65 536 bits).
        inline constexpr int levels = 11;
        constexpr int precision_of(int level) { return 64 << level; }

        // Un nœud du graphe : immuable, partagé ; ses boules, une par niveau, en cache.
        class node
        {
        public:
            virtual ~node() = default;

            ball evaluate(int level) const
            {
                {
                    std::lock_guard lock(mutex_);
                    if (cache_[static_cast<std::size_t>(level)])
                        return *cache_[static_cast<std::size_t>(level)];
                }
                ball b = compute(level);                    // hors du verrou : les enfants en prennent
                std::lock_guard lock(mutex_);
                auto& slot = cache_[static_cast<std::size_t>(level)];
                if (!slot)
                    slot = std::move(b);
                return *slot;
            }

        private:
            virtual ball compute(int level) const = 0;

            mutable std::mutex mutex_;
            mutable std::array<std::optional<ball>, levels> cache_{};
        };
        using node_ptr = std::shared_ptr<node const>;

        // Une valeur exacte, dyadique (entier, flottant) : la même boule à tous les niveaux.
        class exact_node final : public node
        {
        public:
            explicit exact_node(dyadic v) : value_(std::move(v)) {}

        private:
            ball compute(int) const override { return ball::exact(value_); }
            dyadic value_;
        };

        // Un rationnel n/d : arrondi à la précision du niveau.
        class rational_node final : public node
        {
        public:
            explicit rational_node(dyadic n, dyadic d) : numerator_(std::move(n)), denominator_(std::move(d)) {}

        private:
            ball compute(int level) const override
            {
                auto [c, err] = divide(numerator_, denominator_, precision_of(level));
                return {std::move(c), err};
            }
            dyadic numerator_, denominator_;
        };

        enum class operation
        {
            plus,
            minus,
            times,
            divided,
            negate,
            absolute,
            square_root
        };

        class operation_node final : public node
        {
        public:
            operation_node(operation op, node_ptr a, node_ptr b = nullptr) : op_(op), a_(std::move(a)), b_(std::move(b)) {}

        private:
            ball compute(int level) const override
            {
                int const p = precision_of(level);
                ball const x = a_->evaluate(level);
                switch (op_)
                {
                case operation::plus: return add(x, b_->evaluate(level), p);
                case operation::minus: return add(x, -b_->evaluate(level), p);
                case operation::times: return mul(x, b_->evaluate(level), p);
                case operation::divided: return div(x, b_->evaluate(level), p);
                case operation::negate: return -x;
                case operation::absolute:
                {
                    ball r = x;
                    r.center.negative = false;
                    return r;                                // ||x| − |c|| ≤ |x − c|
                }
                case operation::square_root:
                {
                    auto const r = sqrt(x, p);
                    if (!r)
                        throw std::domain_error("wsl::real : racine carrée d'un réel négatif");
                    return *r;
                }
                }
                return ball::unbounded();
            }
            operation op_;
            node_ptr a_, b_;
        };

        // Bornes d'une boule, en dyadiques exacts.
        inline std::pair<dyadic, dyadic> bounds(ball const& b)
        {
            dyadic const r = to_dyadic(b.radius);
            return {add(b.center, -r), add(b.center, r)};
        }

        // L'arrondi au plus proche d'un dyadique dans F (sous-normaux, débordement).
        template <class F>
        F round_to(dyadic const& x)
        {
            if (x.is_zero())
                return F(0);
            std::int64_t const top = x.top();
            if (top > 2000)
                return x.negative ? -std::numeric_limits<F>::infinity() : std::numeric_limits<F>::infinity();
            if (top < -2000)
                return x.negative ? -F(0) : F(0);
            // Ramener l'exposant dans les int : garder 80 bits de tête et un bit collant.
            int const L = x.m.bit_length();
            if (L > 80)
            {
                int const drop = L - 80;
                big const head = x.m.shifted_right(drop);
                return integers::round_scaled<F>(x.negative, head, static_cast<int>(x.e + drop), x.m.any_below(drop));
            }
            return integers::round_scaled<F>(x.negative, x.m, static_cast<int>(x.e));
        }

        inline rational to_rational(dyadic const& x)
        {
            integer m;
            {
                // Le grand entier, mot par mot.
                std::uint64_t const words = static_cast<std::uint64_t>((x.m.bit_length() + 63) / 64);
                for (std::uint64_t i = words; i-- > 0;)
                    m = m * integer(2).pow(64) + integer(x.m.bits_at(static_cast<int>(64 * i)));
            }
            if (x.negative)
                m = -m;
            if (x.e >= 0)
                return rational(m * integer(2).pow(static_cast<unsigned>(x.e)));
            return rational(m, integer(2).pow(static_cast<unsigned>(-x.e)));
        }
    }

    class real
    {
        using node_ptr = detail::reals::node_ptr;

    public:
        real() : real(0) {}
        template <detail::numbers::machine_integer I>
        real(I v) : real(integer(v))
        {
        }
        real(integer const& n) : node_(std::make_shared<detail::reals::exact_node>(dyadic_of(n))) {}
        real(rational const& q)
        {
            if (q.denominator() == 1)
                node_ = std::make_shared<detail::reals::exact_node>(dyadic_of(q.numerator()));
            else
                node_ = std::make_shared<detail::reals::rational_node>(dyadic_of(q.numerator()), dyadic_of(q.denominator()));
        }
        // La valeur exacte d'un flottant fini ; ±∞ et NaN : std::domain_error (décision 69).
        template <std::floating_point F>
            requires number<F>
        explicit real(F x)
        {
            if (!(x == x) || x - x != 0)
                throw std::domain_error("wsl::real : ±∞ et NaN ne sont pas des réels");
            node_ = std::make_shared<detail::reals::exact_node>(detail::reals::of_double(static_cast<double>(x)));
        }

        // L'arrondi correct dans float ou double (Ziv sur le graphe entier) ; wsl::undecidable si
        // le plafond de précision ne suffit pas (valeur exactement au milieu de deux flottants…).
        template <std::floating_point F>
            requires number<F>
        explicit operator F() const
        {
            for (int level = 0; level < detail::reals::levels; ++level)
            {
                auto const b = node_->evaluate(level);
                if (b.radius.infinite)
                    continue;
                auto const [low, high] = detail::reals::bounds(b);
                F const a = detail::reals::round_to<F>(low), c = detail::reals::round_to<F>(high);
                if (std::bit_cast<std::conditional_t<sizeof(F) == 8, std::uint64_t, std::uint32_t>>(a)
                    == std::bit_cast<std::conditional_t<sizeof(F) == 8, std::uint64_t, std::uint32_t>>(c))
                    return a;
                if (a == 0 && c == 0)
                    return F(0);       // à cheval sur 0, sous le plus petit sous-normal : la valeur 0 (signe +)
            }
            throw undecidable();
        }

        // Un encadrement rationnel [a, b] de largeur au plus 2^−bits ; wsl::undecidable si le
        // plafond de précision ne suffit pas.
        interval<rational> enclosure(int bits) const
        {
            for (int level = 0; level < detail::reals::levels; ++level)
            {
                auto const b = node_->evaluate(level);
                if (!b.radius.infinite && b.radius.log2_ceiling() < -static_cast<std::int64_t>(bits))
                {
                    auto const [low, high] = detail::reals::bounds(b);
                    return interval<rational>(detail::reals::to_rational(low), detail::reals::to_rational(high));
                }
            }
            throw undecidable();
        }

        // Le signe de x − y, tranché jusqu'à une précision absolue de 2^−bits (ou au plafond).
        friend tribool less(real const& x, real const& y, int bits = std::numeric_limits<int>::max())
        {
            int const s = compare_with(x - y, bits);
            return s < 0 ? tribool(true) : s > 0 ? tribool(false) : tribool(undecided);
        }

        friend real operator+(real const& a, real const& b) { return make(detail::reals::operation::plus, a, b); }
        friend real operator-(real const& a, real const& b) { return make(detail::reals::operation::minus, a, b); }
        friend real operator*(real const& a, real const& b) { return make(detail::reals::operation::times, a, b); }
        // b exactement nul : la lecture du quotient ne se tranche jamais (wsl::undecidable).
        friend real operator/(real const& a, real const& b) { return make(detail::reals::operation::divided, a, b); }
        real operator-() const { return make(detail::reals::operation::negate, *this); }
        real operator+() const { return *this; }
        friend real abs(real const& x) { return make(detail::reals::operation::absolute, x); }
        // Un réel négatif : std::domain_error à la lecture.
        friend real sqrt(real const& x) { return make(detail::reals::operation::square_root, x); }

        real& operator+=(real const& b) { return *this = *this + b; }
        real& operator-=(real const& b) { return *this = *this - b; }
        real& operator*=(real const& b) { return *this = *this * b; }
        real& operator/=(real const& b) { return *this = *this / b; }

        // Comparaisons à trois valeurs (décision 64) : tranchées dès que la précision sépare les
        // deux réels ; wsl::undecided au plafond (deux réels égaux, ou trop proches).
        friend tribool operator<(real const& x, real const& y) { return less(x, y); }
        friend tribool operator>(real const& x, real const& y) { return less(y, x); }
        friend tribool operator<=(real const& x, real const& y) { return !less(y, x); }
        friend tribool operator>=(real const& x, real const& y) { return !less(x, y); }
        friend tribool operator==(real const& x, real const& y)
        {
            int const s = compare_with(x - y, std::numeric_limits<int>::max(), true);
            return s == 2 ? tribool(true) : s == 0 ? tribool(undecided) : tribool(false);
        }
        friend tribool operator!=(real const& x, real const& y) { return !(x == y); }

        // Affichage : la valeur en double (std::format, <<).
        friend std::string to_string(real const& x) { return std::format("{}", static_cast<double>(x)); }
        friend std::ostream& operator<<(std::ostream& os, real const& x) { return os << to_string(x); }

        // Un flottant mêlé à un réel est refusé (décision 60) : wsl::real(x) pour sa valeur exacte.
#define WSL_REAL_REFUSE(op)                                                                                            \
        template <std::floating_point F>                                                                               \
        friend real operator op(real const&, F)                                                                        \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<F>();                                                                 \
            return {};                                                                                                 \
        }                                                                                                              \
        template <std::floating_point F>                                                                               \
        friend real operator op(F, real const&)                                                                        \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<F>();                                                                 \
            return {};                                                                                                 \
        }
        WSL_REAL_REFUSE(+)
        WSL_REAL_REFUSE(-)
        WSL_REAL_REFUSE(*)
        WSL_REAL_REFUSE(/)
#undef WSL_REAL_REFUSE

    private:
        explicit real(node_ptr n) : node_(std::move(n)) {}

        static real make(detail::reals::operation op, real const& a, real const& b)
        {
            return real(std::make_shared<detail::reals::operation_node>(op, a.node_, b.node_));
        }
        static real make(detail::reals::operation op, real const& a)
        {
            return real(std::make_shared<detail::reals::operation_node>(op, a.node_));
        }

        static detail::reals::dyadic dyadic_of(integer const& n)
        {
            // |n| mot par mot, depuis son écriture binaire.
            integer a = abs(n);
            std::vector<std::uint64_t> words;
            integer const base = integer(2).pow(64);
            while (!a.is_zero())
            {
                words.push_back(static_cast<std::uint64_t>(rem_euclid(a, base)));
                a = div_euclid(a, base);
            }
            std::vector<std::uint64_t> most_significant_first(words.rbegin(), words.rend());
            return {n.sign() < 0, detail::reals::big::from_digits(most_significant_first), 0};
        }

        // Signe de d (−1, 1), tranché à la précision absolue 2^−bits au plus ; 0 si indécis. Avec
        // exact = true : 2 si d est exactement nul (boule réduite au point 0).
        static int compare_with(real const& d, int bits, bool exact = false)
        {
            for (int level = 0; level < detail::reals::levels; ++level)
            {
                auto const b = d.node_->evaluate(level);
                if (b.radius.infinite)
                    continue;
                if (exact && b.radius.is_zero() && b.center.is_zero())
                    return 2;
                auto const [low, high] = detail::reals::bounds(b);
                if (high.negative && !high.is_zero())
                    return -1;
                if (!low.negative && !low.is_zero())
                    return 1;
                if (b.radius.log2_ceiling() < -static_cast<std::int64_t>(bits))
                    return 0;
            }
            return 0;
        }

        node_ptr node_;
    };

    namespace detail::numbers
    {
        // Les constantes nommées (π, e…) en real : à venir (#108, fonctions en précision arbitraire).
    }
}

template <>
struct std::formatter<wsl::real> : std::formatter<double>
{
    auto format(wsl::real const& x, std::format_context& context) const
    {
        return std::formatter<double>::format(static_cast<double>(x), context);
    }
};
