#pragma once

// Les fonctions élémentaires sur les intervalles (design/interfaces.md, décisions 61, 65 et 74 ;
// #107) : ef::exp(I) contient exp(x) pour tout x de I. Chaque borne vient de l'arrondi correct de
// la fonction (wsl::exact, prouvé) : la valeur exacte est entre le prédécesseur et le successeur
// de cet arrondi, d'où des bornes à un ou deux ulps de l'encadrement le plus serré. Domaines comme
// IEEE 1788 : l'image de I ∩ domaine (log([−1, 2]) = [−∞, log 2], log([−2, −1]) = ∅).
//
//   wsl::interval<double> I(1, 2);
//   ef::exp(I);  ef::log(I);  ef::sin(I);  ef::pow(I, J);  ef::hypot(I, J);
//
// Écrites contre l'interface publique de wsl::interval, sans l'inclure : elles ne coûtent rien à
// qui n'utilise pas d'intervalles (décision 74). Pas encore : atan2, et les fonctions spéciales
// (leurs bornes d'erreur sont mesurées, non prouvées : #108).

#include <wsl/elementary_functions/algebraic.hpp>
#include <wsl/elementary_functions/exponential.hpp>
#include <wsl/elementary_functions/trigonometric.hpp>
#include <wsl/floating_point_arithmetic/rounding.hpp>
#include <wsl/number.hpp>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace wsl::elementary_functions
{
    namespace detail::intervals
    {
        template <class I>
        concept floating_interval = wsl::detail::numbers::is_interval<std::remove_cvref_t<I>>
                                 && std::is_floating_point_v<typename std::remove_cvref_t<I>::value_type>;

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
        template <class I, class Fn>
        constexpr I increasing(I const& x, Fn f)
        {
            if (x.is_empty())
                return I::empty();
            return I(below(f(x.lower())), above(f(x.upper())));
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
        template <class I, class Fn>
        constexpr I periodic(I const& x, Fn f, int shift)
        {
            using F = typename I::value_type;
            if (x.is_empty())
                return I::empty();
            quadrant_range qa{}, qb{};
            if (!quadrants(static_cast<double>(x.lower()), qa) || !quadrants(static_cast<double>(x.upper()), qb)
                || qb.high - qa.low >= 4)
                return I(F(-1), F(1));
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
            return I(std::max(lo, F(-1)), std::min(hi, F(1)));
        }
    }

#define WSL_EF_INTERVAL_INCREASING(name)                                                                               \
    template <detail::intervals::floating_interval I>                                                                  \
    constexpr std::remove_cvref_t<I> name(I const& x)                                                                  \
    {                                                                                                                  \
        return detail::intervals::increasing(x, [](auto v) { return name(v, wsl::exact); });                          \
    }
    WSL_EF_INTERVAL_INCREASING(exp)
    WSL_EF_INTERVAL_INCREASING(exp2)
    WSL_EF_INTERVAL_INCREASING(expm1)
    WSL_EF_INTERVAL_INCREASING(cbrt)
    WSL_EF_INTERVAL_INCREASING(atan)
#undef WSL_EF_INTERVAL_INCREASING

    // Logarithmes : domaine (lower, +∞), lower = 0 ou −1 (log1p) ; une borne au bord du domaine
    // donne −∞.
#define WSL_EF_INTERVAL_LOG(name, edge)                                                                                \
    template <detail::intervals::floating_interval I>                                                                  \
    constexpr std::remove_cvref_t<I> name(I const& x)                                                                  \
    {                                                                                                                  \
        using J = std::remove_cvref_t<I>;                                                                              \
        using F = typename J::value_type;                                                                              \
        if (x.is_empty() || x.upper() <= F(edge))                                                                      \
            return J::empty();                                                                                         \
        F const lo = x.lower() <= F(edge) ? -std::numeric_limits<F>::infinity()                                        \
                                          : detail::intervals::below(name(x.lower(), wsl::exact));                     \
        return J(lo, detail::intervals::above(name(x.upper(), wsl::exact)));                                           \
    }
    WSL_EF_INTERVAL_LOG(log, 0)
    WSL_EF_INTERVAL_LOG(log2, 0)
    WSL_EF_INTERVAL_LOG(log10, 0)
    WSL_EF_INTERVAL_LOG(log1p, -1)
#undef WSL_EF_INTERVAL_LOG

    // √(I ∩ [0, +∞)) : l'encadrement le plus serré (arrondis dirigés de fpa).
    template <detail::intervals::floating_interval I>
    constexpr std::remove_cvref_t<I> sqrt(I const& x)
    {
        namespace fpa = floating_point_arithmetic;
        using J = std::remove_cvref_t<I>;
        using F = typename J::value_type;
        if (x.is_empty() || x.upper() < 0)
            return J::empty();
        F const a = x.lower() < 0 ? F(0) : x.lower();
        return J(fpa::sqrt(a, fpa::toward_negative), fpa::sqrt(x.upper(), fpa::toward_positive));
    }

    template <detail::intervals::floating_interval I>
    constexpr std::remove_cvref_t<I> sin(I const& x)
    {
        return detail::intervals::periodic(x, [](auto v) { return sin(v, wsl::exact); }, 0);
    }
    template <detail::intervals::floating_interval I>
    constexpr std::remove_cvref_t<I> cos(I const& x)
    {
        return detail::intervals::periodic(x, [](auto v) { return cos(v, wsl::exact); }, 1);
    }
    // tan : croissante entre deux pôles (π/2 + kπ) ; un pôle dans I donne tout ℝ.
    template <detail::intervals::floating_interval I>
    constexpr std::remove_cvref_t<I> tan(I const& x)
    {
        using J = std::remove_cvref_t<I>;
        if (x.is_empty())
            return J::empty();
        detail::intervals::quadrant_range qa{}, qb{};
        if (!detail::intervals::quadrants(static_cast<double>(x.lower()), qa)
            || !detail::intervals::quadrants(static_cast<double>(x.upper()), qb))
            return J::entire();
        for (std::int64_t j = qa.low + 1; j <= qb.high; ++j)
            if ((j % 2 + 2) % 2 == 1)
                return J::entire();
        return detail::intervals::increasing(x, [](auto v) { return tan(v, wsl::exact); });
    }

    // hypot : croissante en |x| et en |y|.
    template <detail::intervals::floating_interval I>
    constexpr std::remove_cvref_t<I> hypot(I const& x, I const& y)
    {
        using J = std::remove_cvref_t<I>;
        if (x.is_empty() || y.is_empty())
            return J::empty();
        return J(detail::intervals::below(hypot(x.mignitude(), y.mignitude(), wsl::exact)),
                 detail::intervals::above(hypot(x.magnitude(), y.magnitude(), wsl::exact)));
    }

    // pow sur (I ∩ [0, +∞)) × J, domaine d'IEEE 1788 (x > 0, ou x = 0 et y > 0) : monotone en
    // chaque variable, ses extremums sont aux coins ; un intervalle non borné donne [0, +∞].
    template <detail::intervals::floating_interval I>
    constexpr std::remove_cvref_t<I> pow(I const& x, I const& y)
    {
        using J = std::remove_cvref_t<I>;
        using F = typename J::value_type;
        constexpr F inf = std::numeric_limits<F>::infinity();
        if (x.is_empty() || y.is_empty() || x.upper() < 0 || (x.upper() == 0 && y.upper() <= 0))
            return J::empty();
        F const xl = x.lower() < 0 ? F(0) : x.lower(), xu = x.upper();
        if (!detail::intervals::finite(xu) || !detail::intervals::finite(y.lower()) || !detail::intervals::finite(y.upper()))
            return J(F(0), inf);
        F const xs[2] = {xl, xu}, ys[2] = {y.lower(), y.upper()};
        F lo = inf, hi = -inf;
        for (F a : xs)
            for (F b : ys)
            {
                if (a == 0 && b <= 0)
                    continue;                                   // hors du domaine
                F const r = pow(a, b, wsl::exact);
                lo = std::min(lo, detail::intervals::below(r));
                hi = std::max(hi, detail::intervals::above(r));
            }
        if (xl == 0 && y.lower() < 0)
            hi = inf;                                           // x → 0⁺, y < 0
        if (xl == 0 && y.upper() > 0)
            lo = F(0);
        return J(std::max(lo, F(0)), hi);
    }
}
