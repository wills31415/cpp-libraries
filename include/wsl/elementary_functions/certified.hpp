#pragma once

// Les fonctions élémentaires sur wsl::certified (design/interfaces.md, décisions 61, 65, 74 et 76 ;
// #107, #128) : ef::exp(x) encadre exp du nombre que x encadre. Chaque borne vient de l'arrondi
// correct de la fonction (wsl::exact, prouvé) : la valeur exacte est entre le prédécesseur et le
// successeur de cet arrondi, d'où des bornes à un ou deux ulps de l'encadrement le plus serré.
// Domaines (décision 76) : un encadrement entièrement hors du domaine, std::domain_error ; à cheval
// sur son bord, wsl::undecidable (log de [−1, 2], tan autour de π/2).
//
//   wsl::certified<double> x(2);
//   ef::exp(x);  ef::log(x);  ef::sin(x);  ef::pow(x, y);  ef::hypot(x, y);
//
// Écrites contre l'interface publique de wsl::certified, sans l'inclure : elles ne coûtent rien à
// qui ne s'en sert pas (décision 74). atan2 : #125.

#include <wsl/elementary_functions/algebraic.hpp>
#include <wsl/elementary_functions/exponential.hpp>
#include <wsl/elementary_functions/trigonometric.hpp>
#include <wsl/floating_point_arithmetic/rounding.hpp>
#include <wsl/number.hpp>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace wsl::elementary_functions
{
    namespace detail::certified_functions
    {
        template <class C>
        concept certified_number = wsl::detail::numbers::is_certified<std::remove_cvref_t<C>>;

        // L'encadrement [a, b] calculé.
        template <class C, class F>
        constexpr C bounded(F a, F b)
        {
            return C(wsl::detail::numbers::from_bounds, a, b);
        }

        // f(x) ∈ [prédécesseur, successeur] de son arrondi correct r.
        template <class F>
        constexpr F below(F r) noexcept
        {
            return floating_point_arithmetic::predecessor(r);
        }
        template <class F>
        constexpr F above(F r) noexcept
        {
            return floating_point_arithmetic::successor(r);
        }

        template <class F>
        constexpr bool finite(F x) noexcept
        {
            return x == x && x != std::numeric_limits<F>::infinity() && x != -std::numeric_limits<F>::infinity();
        }

        // Image d'une fonction croissante et correctement arrondie sur [a, b] (bornes infinies
        // comprises : f(±∞) est sa limite).
        template <class C, class Fn>
        constexpr C increasing(C const& x, Fn f)
        {
            return bounded<C>(below(f(x.lower())), above(f(x.upper())));
        }

        // Le quart de période qui contient x : l'entier k tel que k π/2 ≤ x < (k + 1) π/2, encadré
        // (π/2 étant lui-même encadré) ; false si x est trop grand pour le repérer.
        struct quadrant_range
        {
            std::int64_t low, high;
        };
        constexpr bool quadrants(double x, quadrant_range& q) noexcept
        {
            namespace fpa = floating_point_arithmetic;
            constexpr double half_pi_down = 0x1.921fb54442d18p0, half_pi_up = 0x1.921fb54442d19p0;
            if (!finite(x) || x > 0x1p50 || x < -0x1p50)
                return false;
            double const t1 = fpa::divide(x, half_pi_down, fpa::toward_negative), t2 = fpa::divide(x, half_pi_up, fpa::toward_negative);
            double const t3 = fpa::divide(x, half_pi_down, fpa::toward_positive), t4 = fpa::divide(x, half_pi_up, fpa::toward_positive);
            double const lo = t1 < t2 ? t1 : t2, hi = t3 > t4 ? t3 : t4;
            auto floor_of = [](double t) {
                auto k = static_cast<std::int64_t>(t);
                return static_cast<double>(k) > t ? k - 1 : k;
            };
            q = {floor_of(lo), floor_of(hi)};
            return true;
        }

        // sin (shift = 0) ou cos (shift = 1) sur [a, b] : les extrémités, et ±1 si un sommet est dedans.
        // Les sommets de sin sont en j π/2, j ≡ 1 (max) ou 3 (min) modulo 4 ; ceux de cos, j ≡ 0 ou 2.
        template <class C, class Fn>
        constexpr C periodic(C const& x, Fn f, int shift)
        {
            using F = typename C::value_type;
            quadrant_range qa{}, qb{};
            if (!quadrants(static_cast<double>(x.lower()), qa) || !quadrants(static_cast<double>(x.upper()), qb)
                || qb.high - qa.low >= 4)
                return bounded<C>(F(-1), F(1));
            F lo = std::min(below(f(x.lower())), below(f(x.upper())));
            F hi = std::max(above(f(x.lower())), above(f(x.upper())));
            for (std::int64_t j = qa.low + 1; j <= qb.high; ++j)
            {
                auto const r = ((j + shift) % 4 + 4) % 4;
                if (r == 1)
                    hi = F(1);
                else if (r == 3)
                    lo = F(-1);
            }
            return bounded<C>(std::max(lo, F(-1)), std::min(hi, F(1)));
        }
    }

#define WSL_EF_CERTIFIED_INCREASING(name)                                                                               \
    template <detail::certified_functions::certified_number C>                                                                  \
    constexpr C name(C const& x)                                                                  \
    {                                                                                                                  \
        return detail::certified_functions::increasing(x, [](auto v) { return name(v, wsl::exact); });                          \
    }
    WSL_EF_CERTIFIED_INCREASING(exp)
    WSL_EF_CERTIFIED_INCREASING(exp2)
    WSL_EF_CERTIFIED_INCREASING(expm1)
    WSL_EF_CERTIFIED_INCREASING(cbrt)
    WSL_EF_CERTIFIED_INCREASING(atan)
#undef WSL_EF_CERTIFIED_INCREASING

    // Logarithmes : domaine (edge, +∞), edge = 0 ou −1 (log1p).
#define WSL_EF_CERTIFIED_LOG(name, edge)                                                                               \
    template <detail::certified_functions::certified_number C>                                                         \
    constexpr C name(C const& x)                                                                                       \
    {                                                                                                                  \
        using F = typename C::value_type;                                                                              \
        if (x.upper() <= F(edge))                                                                                      \
            throw std::domain_error("wsl::elementary_functions::" #name " : hors du domaine");                       \
        if (x.lower() <= F(edge))                                                                                      \
            throw wsl::undecidable();                                                                                  \
        return detail::certified_functions::bounded<C>(detail::certified_functions::below(name(x.lower(), wsl::exact)), \
                                                       detail::certified_functions::above(name(x.upper(), wsl::exact))); \
    }
    WSL_EF_CERTIFIED_LOG(log, 0)
    WSL_EF_CERTIFIED_LOG(log2, 0)
    WSL_EF_CERTIFIED_LOG(log10, 0)
    WSL_EF_CERTIFIED_LOG(log1p, -1)
#undef WSL_EF_CERTIFIED_LOG

    // √x : celle de wsl::certified (domaine : x ≥ 0).
    template <detail::certified_functions::certified_number C>
    constexpr C sqrt(C const& x)
    {
        return sqrt(x);                                         // l'amie de certified (non générique : préférée)
    }

    template <detail::certified_functions::certified_number C>
    constexpr C sin(C const& x)
    {
        return detail::certified_functions::periodic(x, [](auto v) { return sin(v, wsl::exact); }, 0);
    }
    template <detail::certified_functions::certified_number C>
    constexpr C cos(C const& x)
    {
        return detail::certified_functions::periodic(x, [](auto v) { return cos(v, wsl::exact); }, 1);
    }
    // tan : croissante entre deux pôles (π/2 + kπ) ; un pôle peut-être atteint : wsl::undecidable
    // (le nombre encadré peut valoir π/2 exactement).
    template <detail::certified_functions::certified_number C>
    constexpr C tan(C const& x)
    {
        detail::certified_functions::quadrant_range qa{}, qb{};
        if (!detail::certified_functions::quadrants(static_cast<double>(x.lower()), qa)
            || !detail::certified_functions::quadrants(static_cast<double>(x.upper()), qb))
            throw wsl::undecidable();
        for (std::int64_t j = qa.low + 1; j <= qb.high; ++j)
            if ((j % 2 + 2) % 2 == 1)
                throw wsl::undecidable();
        return detail::certified_functions::increasing(x, [](auto v) { return tan(v, wsl::exact); });
    }

    // hypot : croissante en |x| et en |y|.
    template <detail::certified_functions::certified_number C>
    constexpr C hypot(C const& x, C const& y)
    {
        C const ax = abs(x), ay = abs(y);
        return detail::certified_functions::bounded<C>(
            detail::certified_functions::below(hypot(ax.lower(), ay.lower(), wsl::exact)),
            detail::certified_functions::above(hypot(ax.upper(), ay.upper(), wsl::exact)));
    }

    // pow(x, y) = exp(y log x) : domaine x > 0, ou x = 0 et y > 0 (comme wsl::real et IEEE 1788).
    // Monotone en chaque variable : ses extremums sont aux coins.
    template <detail::certified_functions::certified_number C>
    constexpr C pow(C const& x, C const& y)
    {
        using F = typename C::value_type;
        constexpr F inf = std::numeric_limits<F>::infinity();
        if (x.upper() < 0 || (x.upper() == 0 && y.upper() <= 0))
            throw std::domain_error("wsl::elementary_functions::pow : hors du domaine");
        if (x.lower() < 0 || (x.lower() == 0 && y.lower() <= 0))
            throw wsl::undecidable();
        F const xl = x.lower(), xu = x.upper();
        if (!detail::certified_functions::finite(xu) || !detail::certified_functions::finite(y.lower())
            || !detail::certified_functions::finite(y.upper()))
            return detail::certified_functions::bounded<C>(F(0), inf);
        F const xs[2] = {xl, xu}, ys[2] = {y.lower(), y.upper()};
        F lo = inf, hi = -inf;
        for (F a : xs)
            for (F b : ys)
            {
                F const r = pow(a, b, wsl::exact);
                lo = std::min(lo, detail::certified_functions::below(r));
                hi = std::max(hi, detail::certified_functions::above(r));
            }
        if (xl == 0)
            lo = F(0);                                          // x → 0⁺, y > 0
        return detail::certified_functions::bounded<C>(std::max(lo, F(0)), hi);
    }

    // atan2(y, x) : l'angle de (x, y) dans ]−π, π] (#125). Sur une boîte qui ne contient pas
    // l'origine et ne coupe pas la demi-droite y = 0, x < 0, l'angle est continu et ses extremums
    // sont aux coins ; sinon wsl::undecidable (l'origine exacte : std::domain_error).
    template <detail::certified_functions::certified_number C>
    constexpr C atan2(C const& y, C const& x)
    {
        using F = typename C::value_type;
        bool const x_zero = x.lower() <= 0 && 0 <= x.upper(), y_zero = y.lower() <= 0 && 0 <= y.upper();
        if (x_zero && y_zero)
        {
            if (x.lower() == x.upper() && y.lower() == y.upper())
                throw std::domain_error("wsl::elementary_functions::atan2 : atan2(0, 0) n'est pas défini");
            throw wsl::undecidable();
        }
        if (x.lower() < 0 && y.lower() < 0 && y.upper() >= 0)
            throw wsl::undecidable();                           // la coupure
        F const xs[2] = {x.lower(), x.upper()}, ys[2] = {y.lower(), y.upper()};
        F lo = std::numeric_limits<F>::infinity(), hi = -lo;
        for (F b : ys)
            for (F a : xs)
            {
                F const r = atan2(b, a, wsl::exact);
                lo = std::min(lo, detail::certified_functions::below(r));
                hi = std::max(hi, detail::certified_functions::above(r));
            }
        return detail::certified_functions::bounded<C>(lo, hi);
    }
}
