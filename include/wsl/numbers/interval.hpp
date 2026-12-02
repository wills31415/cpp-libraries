#pragma once

// wsl::interval<T> : l'intervalle de l'ensemble ordonné représenté par T, {x : a ≤ x ≤ b}
// (design/interfaces.md, décisions 61, 64, 69, 74 et 75).
//
//   - T = float ou double : [a, b] ⊂ ℝ, bornes éventuellement infinies, arithmétique certifiée
//     (IEEE 1788) : le résultat d'une opération contient tous les résultats exacts, arrondi vers
//     l'extérieur par les arrondis dirigés de floating_point_arithmetic, sans toucher au mode du
//     processeur ; l'encadrement le plus serré, mêmes bits partout.
//   - T entier (entiers machine, wsl::integer) : ⟦a, b⟧ ⊂ ℤ, arithmétique exacte (+, −, ×).
//
//   wsl::interval<double> I(1, 3), J(2, 5);
//   I + J;                          // [3, 8]
//   I * J;  I / J;  sqrt(I);
//   wsl::intersection(I, J);        // [2, 3]
//   wsl::convex_hull(I, J);         // [1, 5]
//   I < J;                          // wsl::undecided : ni vrai ni faux
//   I * 0.1_q;                      // 0.1_q : son encadrement le plus serré ; un double est refusé
//
// L'intervalle vide est un intervalle (interval<T>::empty()) ; wsl::interval(3, 1) est une erreur.
// La dépendance n'est pas suivie : I − I vaut [−2, 2] pour I = [1, 3], et non 0.

#include <wsl/floating_point_arithmetic/rounding.hpp>
#include <wsl/number.hpp>
#include <wsl/numbers/rational.hpp>

#include <algorithm>
#include <concepts>
#include <format>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace wsl
{
    namespace detail::numbers
    {
        template <class T>
        concept interval_bound = std::same_as<T, float> || std::same_as<T, double> || machine_integer<T>
                              || std::same_as<T, integer> || std::same_as<T, rational>;

        template <class T>
        constexpr bool is_finite_bound(T x) noexcept
        {
            return x == x && x != std::numeric_limits<T>::infinity() && x != -std::numeric_limits<T>::infinity();
        }
    }

    template <class T>
    class interval
    {
        static_assert(detail::numbers::interval_bound<T>,
                      "wsl::interval<T> : T est float, double, un entier machine, wsl::integer ou wsl::rational");
        static constexpr bool floating = std::floating_point<T>;

    public:
        using value_type = T;

        // Le point [0, 0], comme tout nombre initialisé par défaut (éléments d'un mdarray…).
        constexpr interval() : lower_(0), upper_(0) {}
        // [a, b] ; a > b, NaN, ou un point infini : std::domain_error (décision 69).
        constexpr interval(T a, T b) : lower_(std::move(a)), upper_(std::move(b))
        {
            if constexpr (floating)
            {
                if (!(lower_ <= upper_) || lower_ == std::numeric_limits<T>::infinity()
                    || upper_ == -std::numeric_limits<T>::infinity())
                    throw std::domain_error("wsl::interval : bornes inversées, NaN, ou intervalle réduit à un infini");
                // Une borne nulle est +0 (−0 et +0 sont le même réel ; affichage net).
                if (lower_ == 0)
                    lower_ = T(0);
                if (upper_ == 0)
                    upper_ = T(0);
            }
            else if (upper_ < lower_)
                throw std::domain_error("wsl::interval : bornes inversées");
        }
        // Le point [x, x].
        constexpr explicit interval(T x) : interval(x, x) {}
        template <detail::numbers::machine_integer I>
            requires(!std::same_as<I, T>)
        constexpr interval(I x) : interval(static_cast<T>(x))
        {
        }
        // L'encadrement le plus serré d'un rationnel (T flottant), le point (T entier, q entier).
        constexpr explicit interval(rational const& q)
            requires floating
            : interval(T(0))
        {
            T const r = static_cast<T>(q);
            if (!detail::numbers::is_finite_bound(r))
            {
                lower_ = r > 0 ? std::numeric_limits<T>::max() : -std::numeric_limits<T>::infinity();
                upper_ = r > 0 ? std::numeric_limits<T>::infinity() : -std::numeric_limits<T>::max();
                return;
            }
            auto const c = rational(r) <=> q;                   // r au-dessus ou au-dessous de q
            lower_ = c > 0 ? floating_point_arithmetic::predecessor(r) : r;
            upper_ = c < 0 ? floating_point_arithmetic::successor(r) : r;
        }

        static constexpr interval empty()
        {
            interval i(T(0));
            i.empty_ = true;
            return i;
        }
        static constexpr interval entire()
            requires floating
        {
            return interval(-std::numeric_limits<T>::infinity(), std::numeric_limits<T>::infinity());
        }

        constexpr bool is_empty() const noexcept { return empty_; }
        constexpr bool is_entire() const noexcept
        {
            if constexpr (floating)
                return !empty_ && lower_ == -std::numeric_limits<T>::infinity() && upper_ == std::numeric_limits<T>::infinity();
            else
                return false;
        }

        // Bornes : inf ∅ = +∞, sup ∅ = −∞ pour les flottants ; std::domain_error pour les entiers.
        constexpr T lower() const
        {
            if (empty_)
            {
                if constexpr (floating)
                    return std::numeric_limits<T>::infinity();
                else
                    throw std::domain_error("wsl::interval : borne de l'intervalle vide");
            }
            return lower_;
        }
        constexpr T upper() const
        {
            if (empty_)
            {
                if constexpr (floating)
                    return -std::numeric_limits<T>::infinity();
                else
                    throw std::domain_error("wsl::interval : borne de l'intervalle vide");
            }
            return upper_;
        }

        // Milieu (un point de l'intervalle ; 0 pour ℝ entier, ±plus grand fini pour une demi-droite),
        // rayon et largeur (majorés : l'intervalle [m − r, m + r] contient I) ; vide : std::domain_error.
        constexpr T midpoint() const
            requires floating
        {
            check_nonempty();
            constexpr T inf = std::numeric_limits<T>::infinity(), big = std::numeric_limits<T>::max();
            if (lower_ == -inf && upper_ == inf)
                return T(0);
            if (lower_ == -inf)
                return -big;
            if (upper_ == inf)
                return big;
            T const m = lower_ / 2 + upper_ / 2;                // sans débordement ; dans [a, b]
            return m < lower_ ? lower_ : m > upper_ ? upper_ : m;
        }
        constexpr T radius() const
            requires floating
        {
            T const m = midpoint();
            return std::max(floating_point_arithmetic::subtract(m, lower_, floating_point_arithmetic::toward_positive),
                            floating_point_arithmetic::subtract(upper_, m, floating_point_arithmetic::toward_positive));
        }
        constexpr T width() const
        {
            check_nonempty();
            if constexpr (floating)
                return floating_point_arithmetic::subtract(upper_, lower_, floating_point_arithmetic::toward_positive);
            else
                return upper_ - lower_;
        }
        // Plus grande et plus petite valeur absolue d'un point de I.
        constexpr T magnitude() const
        {
            check_nonempty();
            return std::max(absolute(lower_), absolute(upper_));
        }
        constexpr T mignitude() const
        {
            check_nonempty();
            if (lower_ <= T(0) && T(0) <= upper_)
                return T(0);
            return std::min(absolute(lower_), absolute(upper_));
        }

        constexpr bool contains(T const& x) const { return !empty_ && lower_ <= x && x <= upper_; }
        constexpr bool subset_of(interval const& J) const
        {
            return empty_ || (!J.empty_ && J.lower_ <= lower_ && upper_ <= J.upper_);
        }

        friend constexpr interval intersection(interval const& I, interval const& J)
        {
            if (I.empty_ || J.empty_)
                return empty();
            T const a = std::max(I.lower_, J.lower_), b = std::min(I.upper_, J.upper_);
            if (b < a)
                return empty();
            return interval(a, b);
        }
        friend constexpr interval convex_hull(interval const& I, interval const& J)
        {
            if (I.empty_)
                return J;
            if (J.empty_)
                return I;
            return interval(std::min(I.lower_, J.lower_), std::max(I.upper_, J.upper_));
        }

        // --- Arithmétique ----------------------------------------------------------------------

        constexpr interval operator+() const { return *this; }
        constexpr interval operator-() const
        {
            if (empty_)
                return *this;
            return interval(-upper_, -lower_);
        }

        friend constexpr interval operator+(interval const& I, interval const& J)
        {
            if (I.empty_ || J.empty_)
                return empty();
            return interval(down_add(I.lower_, J.lower_), up_add(I.upper_, J.upper_));
        }
        friend constexpr interval operator-(interval const& I, interval const& J) { return I + (-J); }
        friend constexpr interval operator*(interval const& I, interval const& J)
        {
            if (I.empty_ || J.empty_)
                return empty();
            T const p[4] = {down_mul(I.lower_, J.lower_), down_mul(I.lower_, J.upper_), down_mul(I.upper_, J.lower_),
                            down_mul(I.upper_, J.upper_)};
            T const q[4] = {up_mul(I.lower_, J.lower_), up_mul(I.lower_, J.upper_), up_mul(I.upper_, J.lower_),
                            up_mul(I.upper_, J.upper_)};
            return interval(std::min({p[0], p[1], p[2], p[3]}), std::max({q[0], q[1], q[2], q[3]}));
        }
        // I / J (flottants) : l'enveloppe convexe de {x / y : x ∈ I, y ∈ J, y ≠ 0} (IEEE 1788) ; J = [0, 0] : ∅.
        friend constexpr interval operator/(interval const& I, interval const& J)
            requires floating
        {
            namespace fpa = floating_point_arithmetic;
            constexpr T inf = std::numeric_limits<T>::infinity();
            if (I.empty_ || J.empty_ || (J.lower_ == 0 && J.upper_ == 0))
                return empty();
            T const a = I.lower_, b = I.upper_, c = J.lower_, d = J.upper_;
            if (c > 0 || d < 0)
            {
                T const lo[4] = {fpa::divide(a, c, fpa::toward_negative), fpa::divide(a, d, fpa::toward_negative),
                                 fpa::divide(b, c, fpa::toward_negative), fpa::divide(b, d, fpa::toward_negative)};
                T const hi[4] = {fpa::divide(a, c, fpa::toward_positive), fpa::divide(a, d, fpa::toward_positive),
                                 fpa::divide(b, c, fpa::toward_positive), fpa::divide(b, d, fpa::toward_positive)};
                return interval(clean(std::min({lo[0], lo[1], lo[2], lo[3]})), clean(std::max({hi[0], hi[1], hi[2], hi[3]})));
            }
            // 0 ∈ J.
            if (a <= 0 && 0 <= b)
                return entire();
            if (c < 0 && 0 < d)
                return entire();                                // deux demi-droites : leur enveloppe
            if (c == 0)                                         // J = [0, d], d > 0
                return a > 0 ? interval(fpa::divide(a, d, fpa::toward_negative), inf)
                             : interval(-inf, fpa::divide(b, d, fpa::toward_positive));
            // J = [c, 0], c < 0
            return a > 0 ? interval(-inf, fpa::divide(a, c, fpa::toward_positive))
                         : interval(fpa::divide(b, c, fpa::toward_negative), inf);
        }
        // √I ∩ [0, +∞) (IEEE 1788) : I ⊂ (−∞, 0) donne ∅.
        friend constexpr interval sqrt(interval const& I)
            requires floating
        {
            namespace fpa = floating_point_arithmetic;
            if (I.empty_ || I.upper_ < 0)
                return empty();
            T const a = I.lower_ < 0 ? T(0) : I.lower_;
            return interval(fpa::sqrt(a, fpa::toward_negative), fpa::sqrt(I.upper_, fpa::toward_positive));
        }

        constexpr interval& operator+=(interval const& J) { return *this = *this + J; }
        constexpr interval& operator-=(interval const& J) { return *this = *this - J; }
        constexpr interval& operator*=(interval const& J) { return *this = *this * J; }
        constexpr interval& operator/=(interval const& J)
            requires floating
        {
            return *this = *this / J;
        }

        // --- Comparaisons (décision 64) : certainement vrai, certainement faux, ou indécis ------

        friend constexpr tribool operator<(interval const& I, interval const& J)
        {
            check_comparable(I, J);
            if (I.upper_ < J.lower_)
                return true;
            if (J.upper_ <= I.lower_)
                return false;
            return undecided;
        }
        friend constexpr tribool operator>(interval const& I, interval const& J) { return J < I; }
        friend constexpr tribool operator<=(interval const& I, interval const& J) { return !(J < I); }
        friend constexpr tribool operator>=(interval const& I, interval const& J) { return !(I < J); }
        // Égalité des valeurs représentées : vraie pour deux points égaux, fausse pour deux disjoints.
        friend constexpr tribool operator==(interval const& I, interval const& J)
        {
            check_comparable(I, J);
            if (I.upper_ < J.lower_ || J.upper_ < I.lower_)
                return false;
            if (I.lower_ == I.upper_ && J.lower_ == J.upper_)
                return true;
            return undecided;
        }
        friend constexpr tribool operator!=(interval const& I, interval const& J) { return !(I == J); }

        // Les mêmes ensembles (identité, pas comparaison de valeurs).
        constexpr bool identical(interval const& J) const
        {
            return empty_ == J.empty_ && (empty_ || (lower_ == J.lower_ && upper_ == J.upper_));
        }

        friend std::string to_string(interval const& I)
        {
            if (I.empty_)
                return "∅";
            if constexpr (std::same_as<T, integer> || std::same_as<T, rational>)
                return "[" + to_string(I.lower_) + ", " + to_string(I.upper_) + "]";
            else
                return std::format("[{}, {}]", I.lower_, I.upper_);
        }
        friend std::ostream& operator<<(std::ostream& os, interval const& I) { return os << to_string(I); }

        // Un flottant mêlé à un intervalle est refusé (décision 60) : wsl::interval(x) pour le point x.
#define WSL_INTERVAL_REFUSE(op)                                                                                        \
        template <std::floating_point F>                                                                               \
        friend constexpr interval operator op(interval const&, F)                                                      \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<F>();                                                                 \
            return empty();                                                                                            \
        }                                                                                                              \
        template <std::floating_point F>                                                                               \
        friend constexpr interval operator op(F, interval const&)                                                      \
        {                                                                                                              \
            detail::numbers::refuse_floating_mix<F>();                                                                 \
            return empty();                                                                                            \
        }
        WSL_INTERVAL_REFUSE(+)
        WSL_INTERVAL_REFUSE(-)
        WSL_INTERVAL_REFUSE(*)
        WSL_INTERVAL_REFUSE(/)
#undef WSL_INTERVAL_REFUSE

    private:
        constexpr void check_nonempty() const
        {
            if (empty_)
                throw std::domain_error("wsl::interval : opération sur l'intervalle vide");
        }
        static constexpr void check_comparable(interval const& I, interval const& J)
        {
            if (I.empty_ || J.empty_)
                throw std::domain_error("wsl::interval : comparaison avec l'intervalle vide");
        }
        static constexpr T absolute(T const& x)
        {
            if constexpr (std::same_as<T, integer> || std::same_as<T, rational>)
                return abs(x);
            else
                return x < T(0) ? T(-x) : x;
        }
        // −0 comme borne inférieure de [−0, …] et +0 comme borne supérieure : bornes nettes.
        static constexpr T clean(T x) { return x == 0 ? T(0) : x; }

        // Bornes arrondies vers l'extérieur ; produits avec 0 × ∞ = 0 (un produit de bornes ne vaut
        // jamais ∞ × 0 : la borne infinie n'est pas atteinte).
        static constexpr T down_add(T const& a, T const& b)
        {
            if constexpr (floating)
                return floating_point_arithmetic::add(a, b, floating_point_arithmetic::toward_negative);
            else
                return a + b;
        }
        static constexpr T up_add(T const& a, T const& b)
        {
            if constexpr (floating)
                return floating_point_arithmetic::add(a, b, floating_point_arithmetic::toward_positive);
            else
                return a + b;
        }
        static constexpr T down_mul(T const& a, T const& b)
        {
            if constexpr (floating)
                return a == 0 || b == 0 ? T(0) : floating_point_arithmetic::multiply(a, b, floating_point_arithmetic::toward_negative);
            else
                return a * b;
        }
        static constexpr T up_mul(T const& a, T const& b)
        {
            if constexpr (floating)
                return a == 0 || b == 0 ? T(0) : floating_point_arithmetic::multiply(a, b, floating_point_arithmetic::toward_positive);
            else
                return a * b;
        }

        T lower_, upper_;
        bool empty_ = false;
    };

    // Constructions : interval(a, b) déduit T.
    template <class T>
    interval(T, T) -> interval<T>;
    template <class T>
    interval(T) -> interval<T>;

    // Enveloppe convexe avec un point.
    template <class T>
    constexpr interval<T> convex_hull(interval<T> const& I, T const& x)
    {
        return convex_hull(I, interval<T>(x));
    }

    namespace detail::numbers
    {
        // Une constante nommée (π, e…) dans un intervalle de flottants : l'encadrement le plus serré.
        template <class Tag, class F>
            requires std::floating_point<F>
        struct named_value<Tag, interval<F>>
        {
            static constexpr interval<F> value()
            {
                F const r = std::same_as<F, double> ? static_cast<F>(Tag::as_double) : static_cast<F>(Tag::as_float);
                bool const below = std::same_as<F, double> ? Tag::double_below : Tag::float_below;
                return below ? interval<F>(r, floating_point_arithmetic::successor(r))
                             : interval<F>(floating_point_arithmetic::predecessor(r), r);
            }
        };
    }
}

template <class T>
struct std::formatter<wsl::interval<T>> : std::formatter<std::string_view>
{
    auto format(wsl::interval<T> const& I, std::format_context& context) const
    {
        return std::formatter<std::string_view>::format(to_string(I), context);
    }
};
