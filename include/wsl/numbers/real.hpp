#pragma once

// wsl::real : les nombres réels calculables (design/interfaces.md, décisions 61, 64, 70 et 74 ;
// #108). Paresseux : un réel garde le graphe de son calcul et le réévalue à précision croissante,
// à la demande ; aucune opération n'arrondit. La lecture en double est l'arrondi correct de toute
// l'expression (Ziv sur le graphe entier), quand il est décidable.
//
//   wsl::real x = wsl::real(2);
//   wsl::real y = sqrt(x) * sqrt(x) - 2;      // rien n'est calculé : un graphe
//   static_cast<double>(sqrt(x));             // l'arrondi correct de √2
//   wsl::certified<double>(sqrt(x));          // l'encadrement le plus serré, pour calculer vite ensuite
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
// perte ; un flottant est refusé (décision 60) : wsl::real(x) prend la valeur exacte du flottant x ;
// avec un wsl::certified, le résultat est certifié (décision 59 : le réel est encadré).

#include <wsl/number.hpp>
#include <wsl/numbers/integer.hpp>
#include <wsl/numbers/certified.hpp>
#include <wsl/numbers/rational.hpp>
#include <wsl/numbers/real/detail/ball.hpp>
#include <wsl/numbers/real/detail/functions.hpp>
#include <wsl/numbers/real/detail/special.hpp>

#include <algorithm>
#include <array>
#include <functional>
#include <ios>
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
        // Niveaux de précision : 64 · 2^k bits, k < levels (plafond : 16 384 bits, soit environ 4 900
        // chiffres décimaux ; au-delà, le coût des fonctions transcendantes devient prohibitif).
        inline constexpr int levels = 9;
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
            square_root,
            exponential,
            logarithm,
            sine,
            cosine,
            arctangent,
            arctangent2,                                    // atan2(a, b)
            power,                                          // pow(a, b)
            error_function,
            complementary_error_function,
            inverse_error_function,
            log_gamma,
            gamma_function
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
                case operation::exponential: return reals::exp(x, p);
                case operation::logarithm: return reals::log(x, p);
                case operation::sine: return sin_cos(x, p, false);
                case operation::cosine: return sin_cos(x, p, true);
                case operation::arctangent: return reals::atan(x, p);
                case operation::arctangent2: return reals::atan2(x, b_->evaluate(level), p);
                case operation::power: return reals::power(x, b_->evaluate(level), p);
                case operation::error_function: return reals::erf(x, p);
                case operation::complementary_error_function: return reals::erfc(x, p);
                case operation::inverse_error_function: return reals::erf_inv(x, p);
                case operation::log_gamma: return reals::lgamma(x, p);
                case operation::gamma_function: return reals::tgamma(x, p);
                }
                return ball::unbounded();
            }
            operation op_;
            node_ptr a_, b_;
        };

        // Le réel 0,d₀d₁d₂… en base 2⁶⁴, chaque chiffre dₖ = digit(k) lu à la demande (digit pure :
        // même k, même mot) ; à la précision p, les p/64 + 2 premiers chiffres.
        class digits_node final : public node
        {
        public:
            explicit digits_node(std::function<std::uint64_t(std::uint64_t)> digit) : digit_(std::move(digit)) {}

        private:
            ball compute(int level) const override
            {
                std::uint64_t const k = static_cast<std::uint64_t>(precision_of(level)) / 64 + 2;
                std::vector<std::uint64_t> words(k);
                for (std::uint64_t i = 0; i < k; ++i)
                    words[i] = digit_(i);
                big const n = big::from_digits(words);
                // [n, n + 1] · 2^(−64k) : centre (2n + 1) 2^(−64k−1), rayon 2^(−64k−1).
                auto const e = -64 * static_cast<std::int64_t>(k) - 1;
                return {{false, n.shifted_left(1) + big(1), e}, bound::power_of_two(e)};
            }
            std::function<std::uint64_t(std::uint64_t)> digit_;
        };

        // π et ln 2 : leurs boules à la précision du niveau.
        class constant_node final : public node
        {
        public:
            enum class kind
            {
                pi,
                ln2,
                euler
            };
            explicit constant_node(kind k) : kind_(k) {}

        private:
            ball compute(int level) const override
            {
                int const p = precision_of(level);
                return kind_ == kind::pi ? pi(p) : kind_ == kind::ln2 ? ln2(p) : euler_gamma(p);
            }
            kind kind_;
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

        // L'arrondi dirigé d'un dyadique dans F : vers +∞ (up) ou vers −∞.
        template <class F>
        F round_toward(dyadic const& x, bool up)
        {
            constexpr F inf = std::numeric_limits<F>::infinity(), big = std::numeric_limits<F>::max();
            F const r = round_to<F>(x);
            if (r == inf)
                return up ? r : big;
            if (r == -inf)
                return up ? -big : r;
            auto const c = compare(of_double(static_cast<double>(r)), x);
            if (up && c < 0)
                return floating_point_arithmetic::successor(r);
            if (!up && c > 0)
                return floating_point_arithmetic::predecessor(r);
            return r;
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

    namespace detail::reals
    {
        struct inspector;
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
            int const shift = q.denominator().bit_length() - 1;
            if (q.denominator() == integer(2).pow(static_cast<unsigned>(shift)))
            {
                auto d = dyadic_of(q.numerator());             // dénominateur 2^k : un dyadique exact
                if (!d.is_zero())
                    d.e -= shift;
                node_ = std::make_shared<detail::reals::exact_node>(d);
            }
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

        // Fonctions élémentaires (en précision arbitraire, à la lecture) ; un argument hors du domaine :
        // std::domain_error à la lecture (log d'un réel ≤ 0).
        friend real exp(real const& x) { return make(detail::reals::operation::exponential, x); }
        friend real log(real const& x) { return make(detail::reals::operation::logarithm, x); }
        friend real sin(real const& x) { return make(detail::reals::operation::sine, x); }
        friend real cos(real const& x) { return make(detail::reals::operation::cosine, x); }
        friend real tan(real const& x) { return sin(x) / cos(x); }
        friend real atan(real const& x) { return make(detail::reals::operation::arctangent, x); }
        // L'angle de (x, y) dans ]−π, π] ; atan2(0, 0) : std::domain_error ; y à cheval sur 0 avec
        // x < 0 (la coupure) : indécidable.
        friend real atan2(real const& y, real const& x) { return make(detail::reals::operation::arctangent2, y, x); }
        // Fonctions spéciales (#125) : erf, erfc ; ln Γ et Γ (pôles aux entiers ≤ 0 : std::domain_error).
        friend real erf(real const& x) { return make(detail::reals::operation::error_function, x); }
        friend real erfc(real const& x) { return make(detail::reals::operation::complementary_error_function, x); }
        // erf⁻¹ sur (−1, 1) ; |x| ≥ 1 : std::domain_error.
        friend real erf_inv(real const& x) { return make(detail::reals::operation::inverse_error_function, x); }
        friend real lgamma(real const& x) { return make(detail::reals::operation::log_gamma, x); }
        friend real tgamma(real const& x) { return make(detail::reals::operation::gamma_function, x); }
        friend real exp2(real const& x) { return exp(x * ln2()); }
        friend real expm1(real const& x) { return exp(x) - 1; }
        friend real log2(real const& x) { return log(x) / ln2(); }
        friend real log10(real const& x) { return log(x) / log(real(10)); }
        friend real log1p(real const& x) { return log(x + 1); }
        // x^y : y entier exact, par carrés (x quelconque) ; sinon exp(y ln x), x > 0.
        friend real pow(real const& x, real const& y) { return make(detail::reals::operation::power, x, y); }
        friend real hypot(real const& x, real const& y) { return sqrt(x * x + y * y); }
        // ∛x pour x > 0 ou x < 0 (exp(log|x| / 3), signé) ; 0 exactement : indécidable.
        friend real cbrt(real const& x) { return x / abs(x) * exp(log(abs(x)) / 3); }

        static real pi() { return constant(detail::reals::constant_node::kind::pi); }
        static real ln2() { return constant(detail::reals::constant_node::kind::ln2); }
        // Le réel de [0, 1] dont les chiffres en base 2⁶⁴ sont digit(0), digit(1)… (digit pure) : un
        // tirage uniforme exact, ses chiffres lus à la demande dans un flux à compteur (décision 79).
        static real from_digits(std::function<std::uint64_t(std::uint64_t)> digit)
        {
            return real(std::make_shared<detail::reals::digits_node>(std::move(digit)));
        }
        // γ d'Euler (Brent et McMillan).
        static real egamma() { return constant(detail::reals::constant_node::kind::euler); }

        // Pour elementary_functions (ef::exp(x) sur un real), sans que les en-têtes se connaissent.
        static real apply(detail::numbers::elementary f, real const& x)
        {
            using detail::numbers::elementary;
            switch (f)
            {
            case elementary::exp: return exp(x);
            case elementary::exp2: return exp2(x);
            case elementary::expm1: return expm1(x);
            case elementary::log: return log(x);
            case elementary::log2: return log2(x);
            case elementary::log10: return log10(x);
            case elementary::log1p: return log1p(x);
            case elementary::sin: return sin(x);
            case elementary::cos: return cos(x);
            case elementary::tan: return tan(x);
            case elementary::atan: return atan(x);
            case elementary::cbrt: return cbrt(x);
            case elementary::sqrt: return sqrt(x);
            case elementary::erf: return erf(x);
            case elementary::erfc: return erfc(x);
            case elementary::erf_inv: return erf_inv(x);
            case elementary::lgamma: return lgamma(x);
            case elementary::tgamma: return tgamma(x);
            }
            return x;
        }
        static real apply_atan2(real const& y, real const& x) { return atan2(y, x); }
        static real apply_pow(real const& x, real const& y) { return pow(x, y); }
        static real apply_hypot(real const& x, real const& y) { return hypot(x, y); }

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

        // Affichage (décision 76) : wsl::to_string(x, n), std::format("{:.50}", x)… ; la précision est
        // exigée (un réel n'a pas de nombre de chiffres naturel) ; un flux prend la sienne.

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
        template <class U, class G>
        friend struct detail::numbers::encloser;
        friend struct detail::reals::inspector;

        explicit real(node_ptr n) : node_(std::move(n)) {}
        static real constant(detail::reals::constant_node::kind k) { return real(std::make_shared<detail::reals::constant_node>(k)); }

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
        // real → certified<F> : l'encadrement le plus serré (un ulp), affiné niveau par niveau ;
        // au plafond, ce qui est prouvé (deux ulps autour d'un flottant égal au réel sans preuve).
        template <class F>
        struct encloser<real, F>
        {
            static std::pair<F, F> bounds(real const& x)
            {
                constexpr F inf = std::numeric_limits<F>::infinity();
                std::pair<F, F> best{-inf, inf};
                for (int level = 0; level < reals::levels; ++level)
                {
                    auto const b = x.node_->evaluate(level);
                    if (b.radius.infinite)
                        continue;
                    auto const [low, high] = reals::bounds(b);
                    best = {reals::round_toward<F>(low, false), reals::round_toward<F>(high, true)};
                    if (best.second <= floating_point_arithmetic::successor(best.first))
                        break;
                }
                return best;
            }
        };
    }

    namespace detail::numbers
    {
        // Les fonctions spéciales sur un certified (special_functions) : évaluées en arithmétique de
        // boules sur tout l'encadrement, à 128 bits, puis arrondies vers l'extérieur ; une borne
        // infinie est remplacée par le plus grand fini (fonctions monotones ou saturées au-delà).
        template <class F>
        struct certified_evaluator
        {
            static std::pair<F, F> apply(elementary f, F lo, F hi)
            {
                namespace dr = reals;
                constexpr F big_value = std::numeric_limits<F>::max();
                double const a = lo == -std::numeric_limits<F>::infinity() ? -double(big_value) : double(lo);
                double const b = hi == std::numeric_limits<F>::infinity() ? double(big_value) : double(hi);
                dr::dyadic center = dr::add(dr::of_double(a), dr::of_double(b));
                if (!center.is_zero())
                    center.e -= 1;
                dr::ball const x{center, dr::magnitude_up(dr::add(dr::of_double(b), -center))};
                int const p = 128;
                dr::ball r;
                switch (f)
                {
                case elementary::erf: r = dr::erf(x, p); break;
                case elementary::erfc: r = dr::erfc(x, p); break;
                case elementary::erf_inv: r = dr::erf_inv(x, p); break;
                case elementary::lgamma: r = dr::lgamma(x, p); break;
                case elementary::tgamma: r = dr::tgamma(x, p); break;
                default: throw std::logic_error("wsl::certified : fonction non prise en charge");
                }
                if (r.radius.infinite)
                    throw undecidable();
                auto const [low, high] = dr::bounds(r);
                return {dr::round_toward<F>(low, false), dr::round_toward<F>(high, true)};
            }
        };
    }

    namespace detail::reals
    {
        // Pour les tests : un encadrement rationnel [a, b] de x, b − a ≤ 2^−bits (ou au plafond).
        struct inspector
        {
            // L'écriture décimale : le premier niveau qui décide la précision demandée ; au plafond,
            // les chiffres garantis suivis de « … ».
            static std::string text(real const& x, numbers::decimal_spec const& spec)
            {
                std::string last = "…";
                for (int level = 0; level < levels; ++level)
                {
                    auto const b = x.node_->evaluate(level);
                    if (b.radius.infinite)
                        continue;
                    auto const [low, high] = reals::bounds(b);
                    last = numbers::decided(to_rational(low), to_rational(high), spec);
                    if (!last.ends_with("…"))
                        return last;
                }
                return last;
            }

            static std::pair<rational, rational> enclosure(real const& x, int bits)
            {
                for (int level = 0; level < levels; ++level)
                {
                    auto const b = x.node_->evaluate(level);
                    if (!b.radius.infinite && (b.radius.log2_ceiling() < -static_cast<std::int64_t>(bits) || level + 1 == levels))
                    {
                        auto const [low, high] = reals::bounds(b);
                        return {to_rational(low), to_rational(high)};
                    }
                }
                throw undecidable();
            }
        };
    }

    inline std::ostream& operator<<(std::ostream& os, real const& x)
    {
        auto const field = os.flags() & std::ios_base::floatfield;
        char const type = field == std::ios_base::fixed ? 'f' : field == std::ios_base::scientific ? 'e' : 'g';
        return os << detail::reals::inspector::text(x, {type, static_cast<int>(os.precision())});
    }

    // n chiffres significatifs, arrondis au pair : wsl::to_string(real::pi(), 50).
    inline std::string to_string(real const& x, int digits) { return detail::reals::inspector::text(x, {'g', digits}); }
    // Sans précision : refusé (décision 76).
    template <class R>
        requires std::same_as<R, real>
    std::string to_string(R const&)
    {
        static_assert(!std::same_as<R, real>, "wsl::real : préciser le nombre de chiffres, wsl::to_string(x, n)");
        return {};
    }

    // certified et real : certifié (décision 59), le réel encadré au plus serré.
#define WSL_REAL_CERTIFIED(op)                                                                                         \
    template <class F>                                                                                                 \
    certified<F> operator op(certified<F> const& x, real const& y)                                                     \
    {                                                                                                                  \
        return x op certified<F>(y);                                                                                   \
    }                                                                                                                  \
    template <class F>                                                                                                 \
    certified<F> operator op(real const& x, certified<F> const& y)                                                     \
    {                                                                                                                  \
        return certified<F>(x) op y;                                                                                   \
    }
    WSL_REAL_CERTIFIED(+)
    WSL_REAL_CERTIFIED(-)
    WSL_REAL_CERTIFIED(*)
    WSL_REAL_CERTIFIED(/)
#undef WSL_REAL_CERTIFIED

    namespace detail::numbers
    {
        // Les constantes nommées (π, e…) en real : leur valeur exacte, calculée à la lecture.
        template <class Tag>
        struct named_value<Tag, real>
        {
            static real value()
            {
                switch (Tag::id)
                {
                case constant_id::e: return exp(real(1));
                case constant_id::log2e: return 1 / real::ln2();
                case constant_id::log10e: return 1 / log(real(10));
                case constant_id::pi: return real::pi();
                case constant_id::inv_pi: return 1 / real::pi();
                case constant_id::inv_sqrtpi: return 1 / sqrt(real::pi());
                case constant_id::ln2: return real::ln2();
                case constant_id::ln10: return log(real(10));
                case constant_id::sqrt2: return sqrt(real(2));
                case constant_id::sqrt3: return sqrt(real(3));
                case constant_id::inv_sqrt3: return 1 / sqrt(real(3));
                case constant_id::egamma: return real::egamma();
                case constant_id::phi: return (1 + sqrt(real(5))) / 2;
                }
                return {};
            }
        };
    }
}

template <>
struct std::formatter<wsl::real>
{
    wsl::detail::numbers::decimal_spec spec;
    constexpr auto parse(std::format_parse_context& context)
    {
        return wsl::detail::numbers::parse_decimal_spec(context, spec, true,
                                                        "wsl::real : préciser le nombre de chiffres ({:.50})");
    }
    auto format(wsl::real const& x, std::format_context& context) const
    {
        auto const spec = wsl::detail::numbers::resolved(this->spec, context);
        std::string const text = wsl::detail::reals::inspector::text(x, spec);
        return std::ranges::copy(text, context.out()).out;
    }
};
