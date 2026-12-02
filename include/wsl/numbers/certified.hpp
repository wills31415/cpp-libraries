#pragma once

// wsl::certified<F> : un nombre réel connu par un encadrement certifié [a, b] de flottants F
// (design/interfaces.md, décisions 61, 64, 69 et 76). Un procédé de calcul : garder la garantie
// plus vite qu'avec wsl::real, pas un objet mathématique (les intervalles sont des ensembles :
// wsl::sets::interval). Chaque opération rend un encadrement qui contient le résultat exact,
// arrondi vers l'extérieur par les arrondis dirigés de floating_point_arithmetic, sans toucher au
// mode du processeur : mêmes bits partout.
//
//   wsl::certified<double> x(2), y = wsl::numbers::pi;
//   auto z = sqrt(x) * y + 0.1_q;   // 0.1_q : son encadrement le plus serré ; un double est refusé
//   z.lower();  z.upper();          // le nombre est entre les deux
//   z.midpoint();                   // une valeur approchée
//   double(z);                      // l'arrondi correct, ou wsl::undecidable
//   z < 4;                          // wsl::tribool
//
// Un certified naît d'une valeur exacte (entier, wsl::integer, wsl::rational, wsl::real,
// constante, double explicite : le point) ou d'un calcul, jamais de bornes données. Hors du
// domaine d'une opération : std::domain_error si l'encadrement en est entièrement dehors,
// wsl::undecidable s'il est à cheval (1 / [−1, 1], sqrt de [−1, 4]) ; l'hypothèse s'écrit
// (sqrt(max(x, 0))). La dépendance n'est pas suivie : x − x contient 0 sans valoir 0.

#include <wsl/floating_point_arithmetic/rounding.hpp>
#include <wsl/number.hpp>
#include <wsl/numbers/rational.hpp>

#include <algorithm>
#include <concepts>
#include <cstdint>
#include <format>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>

namespace wsl
{
    namespace detail::numbers
    {
        // L'encadrement d'un nombre U dans des flottants F, pour les types qui le savent (real) :
        // static std::pair<F, F> bounds(U const&), spécialisé par leur en-tête.
        template <class U, class F>
        struct encloser;
    }

    template <class F>
    class certified;
    template <class F>
    std::string to_string(certified<F> const& x);
    template <class F>
    std::string to_string(certified<F> const& x, int digits);

    template <class F>
    class certified
    {
        static_assert(std::same_as<F, float> || std::same_as<F, double>, "wsl::certified<F> : F est float ou double");
        static constexpr F inf = std::numeric_limits<F>::infinity();

    public:
        using value_type = F;

        // Le point 0, comme tout nombre initialisé par défaut (éléments d'un mdarray…).
        constexpr certified() = default;
        // Un entier : le point, ou l'encadrement le plus serré s'il n'est pas représentable (2⁵³ + 1).
        template <detail::numbers::machine_integer I>
        constexpr certified(I n)
        {
            constexpr auto limit = std::uint64_t(1) << std::numeric_limits<F>::digits;
            auto const magnitude = n < 0 ? std::uint64_t(0) - static_cast<std::uint64_t>(n) : static_cast<std::uint64_t>(n);
            if (magnitude <= limit)
                lower_ = upper_ = static_cast<F>(n);
            else
                *this = certified(rational(n));
        }
        // La valeur exacte d'un flottant fini (le point) ; ±∞ et NaN : std::domain_error (décision 69).
        template <std::floating_point G>
            requires number<G>
        constexpr explicit certified(G x)
        {
            if (!(x == x) || x - x != 0)
                throw std::domain_error("wsl::certified : ±∞ et NaN ne sont pas des réels");
            if constexpr (sizeof(G) <= sizeof(F))
                lower_ = upper_ = clean(static_cast<F>(x));
            else
                *this = certified(rational(x));
        }
        // L'encadrement le plus serré d'un entier ou d'un rationnel.
        constexpr explicit certified(integer const& n) : certified(rational(n)) {}
        constexpr explicit certified(rational const& q)
        {
            F const r = static_cast<F>(q);
            if (r == inf || r == -inf)
            {
                lower_ = r > 0 ? std::numeric_limits<F>::max() : -inf;
                upper_ = r > 0 ? inf : -std::numeric_limits<F>::max();
                return;
            }
            auto const c = rational(r) <=> q;                   // r au-dessus ou au-dessous de q
            lower_ = clean(c > 0 ? floating_point_arithmetic::predecessor(r) : r);
            upper_ = clean(c < 0 ? floating_point_arithmetic::successor(r) : r);
        }
        // L'encadrement d'un autre nombre (real : le plus serré, un ulp ; deux si sa valeur est un
        // flottant sans que ce soit prouvable).
        template <class U>
            requires requires(U const& u) { detail::numbers::encloser<U, F>::bounds(u); }
        explicit certified(U const& u)
        {
            auto const [a, b] = detail::numbers::encloser<U, F>::bounds(u);
            *this = certified(detail::numbers::from_bounds, a, b);
        }
        // Des bornes calculées (fonctions de la bibliothèque) : jamais de bornes données par
        // l'utilisateur (décision 76).
        constexpr certified(detail::numbers::from_bounds_t, F a, F b) : lower_(clean(a)), upper_(clean(b))
        {
            if (!(lower_ <= upper_) || lower_ == inf || upper_ == -inf)
                throw std::logic_error("wsl::certified : bornes calculées invalides");
        }

        // Le nombre est dans [lower(), upper()] (bornes infinies possibles après un dépassement).
        constexpr F lower() const noexcept { return lower_; }
        constexpr F upper() const noexcept { return upper_; }
        // Une valeur approchée (un point de l'encadrement ; ±plus grand fini pour une demi-droite).
        constexpr F midpoint() const noexcept
        {
            constexpr F big = std::numeric_limits<F>::max();
            if (lower_ == -inf && upper_ == inf)
                return F(0);
            if (lower_ == -inf)
                return -big;
            if (upper_ == inf)
                return big;
            F const m = lower_ / 2 + upper_ / 2;                // sans débordement ; dans [a, b]
            return m < lower_ ? lower_ : m > upper_ ? upper_ : m;
        }
        // Un majorant r de la distance du nombre au milieu : [m − r, m + r] contient l'encadrement.
        constexpr F radius() const noexcept
        {
            namespace fpa = floating_point_arithmetic;
            F const m = midpoint();
            return std::max(fpa::subtract(m, lower_, fpa::toward_positive), fpa::subtract(upper_, m, fpa::toward_positive));
        }

        // L'arrondi correct du nombre dans G, s'il est décidé : tout l'encadrement s'arrondit au
        // même flottant (vers float, souvent ; vers F, seulement pour un point) ; sinon wsl::undecidable.
        template <std::floating_point G>
            requires number<G>
        constexpr explicit operator G() const
        {
            G const a = static_cast<G>(lower_), b = static_cast<G>(upper_);
            if (a == b)
                return a == 0 ? G(0) : a;
            throw undecidable();
        }

        // --- Arithmétique ----------------------------------------------------------------------

        constexpr certified operator+() const { return *this; }
        constexpr certified operator-() const { return bounded(-upper_, -lower_); }

        friend constexpr certified operator+(certified const& x, certified const& y)
        {
            namespace fpa = floating_point_arithmetic;
            return bounded(fpa::add(x.lower_, y.lower_, fpa::toward_negative), fpa::add(x.upper_, y.upper_, fpa::toward_positive));
        }
        friend constexpr certified operator-(certified const& x, certified const& y) { return x + (-y); }
        friend constexpr certified operator*(certified const& x, certified const& y)
        {
            F const p[4] = {down_mul(x.lower_, y.lower_), down_mul(x.lower_, y.upper_), down_mul(x.upper_, y.lower_),
                            down_mul(x.upper_, y.upper_)};
            F const q[4] = {up_mul(x.lower_, y.lower_), up_mul(x.lower_, y.upper_), up_mul(x.upper_, y.lower_),
                            up_mul(x.upper_, y.upper_)};
            return bounded(std::min({p[0], p[1], p[2], p[3]}), std::max({q[0], q[1], q[2], q[3]}));
        }
        // x / y : y = 0 certain, std::domain_error ; y peut-être nul, wsl::undecidable.
        friend constexpr certified operator/(certified const& x, certified const& y)
        {
            namespace fpa = floating_point_arithmetic;
            if (y.lower_ == 0 && y.upper_ == 0)
                throw std::domain_error("wsl::certified : division par zéro");
            if (y.lower_ <= 0 && 0 <= y.upper_)
                throw undecidable();
            F const a = x.lower_, b = x.upper_, c = y.lower_, d = y.upper_;
            F const lo[4] = {fpa::divide(a, c, fpa::toward_negative), fpa::divide(a, d, fpa::toward_negative),
                             fpa::divide(b, c, fpa::toward_negative), fpa::divide(b, d, fpa::toward_negative)};
            F const hi[4] = {fpa::divide(a, c, fpa::toward_positive), fpa::divide(a, d, fpa::toward_positive),
                             fpa::divide(b, c, fpa::toward_positive), fpa::divide(b, d, fpa::toward_positive)};
            return bounded(std::min({lo[0], lo[1], lo[2], lo[3]}), std::max({hi[0], hi[1], hi[2], hi[3]}));
        }
        // √x : x < 0 certain, std::domain_error ; peut-être négatif, wsl::undecidable.
        friend constexpr certified sqrt(certified const& x)
        {
            namespace fpa = floating_point_arithmetic;
            if (x.upper_ < 0)
                throw std::domain_error("wsl::certified : racine carrée d'un négatif");
            if (x.lower_ < 0)
                throw undecidable();
            return bounded(fpa::sqrt(x.lower_, fpa::toward_negative), fpa::sqrt(x.upper_, fpa::toward_positive));
        }
        friend constexpr certified abs(certified const& x)
        {
            if (x.lower_ >= 0)
                return x;
            if (x.upper_ <= 0)
                return -x;
            return bounded(F(0), std::max(-x.lower_, x.upper_));
        }
        friend constexpr certified min(certified const& x, certified const& y)
        {
            return bounded(std::min(x.lower_, y.lower_), std::min(x.upper_, y.upper_));
        }
        friend constexpr certified max(certified const& x, certified const& y)
        {
            return bounded(std::max(x.lower_, y.lower_), std::max(x.upper_, y.upper_));
        }

        constexpr certified& operator+=(certified const& y) { return *this = *this + y; }
        constexpr certified& operator-=(certified const& y) { return *this = *this - y; }
        constexpr certified& operator*=(certified const& y) { return *this = *this * y; }
        constexpr certified& operator/=(certified const& y) { return *this = *this / y; }

        // Avec un entier ou un rationnel (décision 59) : son encadrement le plus serré.
#define WSL_CERTIFIED_EXACT(op)                                                                                        \
        template <class U>                                                                                             \
            requires(std::same_as<U, integer> || std::same_as<U, rational>)                                            \
        friend constexpr certified operator op(certified const& x, U const& u)                                         \
        {                                                                                                              \
            return x op certified(u);                                                                                  \
        }                                                                                                              \
        template <class U>                                                                                             \
            requires(std::same_as<U, integer> || std::same_as<U, rational>)                                            \
        friend constexpr certified operator op(U const& u, certified const& x)                                         \
        {                                                                                                              \
            return certified(u) op x;                                                                                  \
        }
        WSL_CERTIFIED_EXACT(+)
        WSL_CERTIFIED_EXACT(-)
        WSL_CERTIFIED_EXACT(*)
        WSL_CERTIFIED_EXACT(/)
#undef WSL_CERTIFIED_EXACT

        // --- Comparaisons (décision 64) : certainement vrai, certainement faux, ou indécis ------

        friend constexpr tribool operator<(certified const& x, certified const& y)
        {
            if (x.upper_ < y.lower_)
                return true;
            if (y.upper_ <= x.lower_)
                return false;
            return undecided;
        }
        friend constexpr tribool operator>(certified const& x, certified const& y) { return y < x; }
        friend constexpr tribool operator<=(certified const& x, certified const& y) { return !(y < x); }
        friend constexpr tribool operator>=(certified const& x, certified const& y) { return !(x < y); }
        // Vraie pour deux points égaux, fausse pour deux encadrements disjoints.
        friend constexpr tribool operator==(certified const& x, certified const& y)
        {
            if (x.upper_ < y.lower_ || y.upper_ < x.lower_)
                return false;
            if (x.lower_ == x.upper_ && y.lower_ == y.upper_)
                return true;
            return undecided;
        }
        friend constexpr tribool operator!=(certified const& x, certified const& y) { return !(x == y); }

        // Écriture (décision 76) : wsl::to_string(x), tous les chiffres garantis ; wsl::to_string(x, n),
        // n chiffres significatifs s'ils sont décidés, sinon les chiffres garantis suivis de « … ».
        friend std::ostream& operator<<(std::ostream& os, certified const& x) { return os << wsl::to_string(x); }

        // Un flottant mêlé à un certified est refusé (décision 60) : certified(x) pour le point x.
#define WSL_CERTIFIED_REFUSE(op)                                                                                       \
        template <std::floating_point G>                                                                               \
        friend constexpr certified operator op(certified const&, G)                                                    \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<G>();                                                                 \
            return {};                                                                                                 \
        }                                                                                                              \
        template <std::floating_point G>                                                                               \
        friend constexpr certified operator op(G, certified const&)                                                    \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<G>();                                                                 \
            return {};                                                                                                 \
        }
        WSL_CERTIFIED_REFUSE(+)
        WSL_CERTIFIED_REFUSE(-)
        WSL_CERTIFIED_REFUSE(*)
        WSL_CERTIFIED_REFUSE(/)
#undef WSL_CERTIFIED_REFUSE

    private:
        static constexpr certified bounded(F a, F b) { return certified(detail::numbers::from_bounds, a, b); }
        // Une borne nulle est +0 (−0 et +0 sont le même réel ; affichage net).
        static constexpr F clean(F x) { return x == 0 ? F(0) : x; }
        // Produits de bornes avec 0 × ∞ = 0 : une borne infinie n'est pas atteinte.
        static constexpr F down_mul(F a, F b)
        {
            return a == 0 || b == 0 ? F(0) : floating_point_arithmetic::multiply(a, b, floating_point_arithmetic::toward_negative);
        }
        static constexpr F up_mul(F a, F b)
        {
            return a == 0 || b == 0 ? F(0) : floating_point_arithmetic::multiply(a, b, floating_point_arithmetic::toward_positive);
        }

        F lower_ = 0, upper_ = 0;
    };

    namespace detail::numbers
    {
        // L'écriture d'un certified selon une spécification ; sans précision : tous les chiffres
        // garantis (un point : l'écriture la plus courte de son flottant).
        template <class F>
        std::string certified_text(certified<F> const& x, decimal_spec spec)
        {
            constexpr F inf = std::numeric_limits<F>::infinity();
            if (x.lower() == -inf || x.upper() == inf)
                return x.lower() == x.upper() ? std::format("{}", x.lower()) : "…";
            rational const lo(x.lower()), hi(x.upper());
            if (spec.precision >= 0 || spec.type != 'g')
                return decided(lo, hi, spec);
            if (x.lower() == x.upper())
                return std::format("{}", x.lower());
            int best = 0;
            for (int n = 1; n <= std::numeric_limits<F>::max_digits10 + 2; ++n)
            {
                decimal_spec const s{'g', n};
                if (!(round_decimal(lo, s) == round_decimal(hi, s)))
                    break;
                best = n;
            }
            return best == 0 ? "…" : render(round_decimal(lo, {'g', best}), {'g', best});
        }
    }

    template <class F>
    std::string to_string(certified<F> const& x)
    {
        return detail::numbers::certified_text(x, {});
    }
    template <class F>
    std::string to_string(certified<F> const& x, int digits)
    {
        return detail::numbers::certified_text(x, {'g', digits});
    }

    namespace detail::numbers
    {
        // Une constante nommée (π, e…) : l'encadrement le plus serré.
        template <class Tag, class F>
        struct named_value<Tag, certified<F>>
        {
            static constexpr certified<F> value()
            {
                F const r = std::same_as<F, double> ? static_cast<F>(Tag::as_double) : static_cast<F>(Tag::as_float);
                bool const below = std::same_as<F, double> ? Tag::double_below : Tag::float_below;
                return below ? certified<F>(from_bounds, r, floating_point_arithmetic::successor(r))
                             : certified<F>(from_bounds, floating_point_arithmetic::predecessor(r), r);
            }
        };
    }
}

template <class F>
struct std::formatter<wsl::certified<F>>
{
    wsl::detail::numbers::decimal_spec spec;
    constexpr auto parse(std::format_parse_context& context)
    {
        return wsl::detail::numbers::parse_decimal_spec(context, spec, false, "");
    }
    auto format(wsl::certified<F> const& x, std::format_context& context) const
    {
        auto const spec = wsl::detail::numbers::resolved(this->spec, context);
        std::string const text = wsl::detail::numbers::certified_text(x, spec);
        return std::ranges::copy(text, context.out()).out;
    }
};
