#pragma once

// Fonctions élément par élément (design/mdarray.md, I11 ; design/interfaces.md, décisions 51
// et 52), une seule liste pour les deux mondes (tableaux entiers, axes) : X(nom). Chacune prend
// le mode de l'algorithme M (approché sans étiquette : exp(x) ; exp(x, wsl::exact)).
// Celles que wsl calcule viennent de wsl::elementary_functions et wsl::special_functions
// (constexpr, indépendantes de la libm), qui refusent wsl::exact quand elles n'ont pas de
// version exacte ; celles de <cmath> (asin, acos, fonctions hyperboliques : #57) sont
// approchées, donc refusent wsl::exact ; les fonctions exactes par nature (abs, floor, fmin…)
// l'acceptent toujours.

#include <wsl/elementary_functions.hpp>
#include <wsl/modes.hpp>
#include <wsl/special_functions.hpp>

#include <cmath>
#include <type_traits>

#define WSL_MDARRAY_UNARY_FUNCTIONS(X)                                                                                 \
    X(abs) X(sqrt) X(cbrt) X(exp) X(exp2) X(expm1) X(log) X(log2) X(log10) X(log1p) X(sin) X(cos) X(tan) X(asin)      \
    X(acos) X(atan) X(sinh) X(cosh) X(tanh) X(asinh) X(acosh) X(atanh) X(erf) X(erfc) X(tgamma) X(lgamma) X(floor)    \
    X(ceil) X(trunc) X(round) X(isnan) X(isinf) X(isfinite)

#define WSL_MDARRAY_BINARY_FUNCTIONS(X) X(pow) X(atan2) X(hypot) X(fmod) X(fmin) X(fmax) X(copysign)

namespace wsl::detail::mdarray::element_functions
{
    template <class T>
    constexpr auto as_floating(T const& x) noexcept
    {
        if constexpr (std::is_integral_v<T>)
            return static_cast<double>(x);
        else
            return x;
    }

    template <class X, class Y>
    using common_floating = std::common_type_t<decltype(as_floating(std::declval<X>())), decltype(as_floating(std::declval<Y>()))>;

// ef et sf refusent wsl::exact par contrainte (décision 57) : le message est redit ici.
#define WSL_MDARRAY_WSL_UNARY(domain, name)                                                                            \
    template <class M, class T>                                                                                        \
        requires requires(T const& x) { domain::name(as_floating(x)); }                                   \
    constexpr auto name(T const& x) noexcept                                                                           \
    {                                                                                                                  \
        if constexpr (std::is_same_v<M, exact_t>)                                                                      \
        {                                                                                                              \
            static_assert(requires { domain::name(as_floating(x), exact); },                                           \
                          "wsl::mdarray : " #name " : pas de version exacte (design/interfaces.md, décision 63)");      \
            return domain::name(as_floating(x), exact);                                                                \
        }                                                                                                              \
        else                                                                                                           \
            return domain::name(as_floating(x));                                                                       \
    }
#define WSL_MDARRAY_WSL_BINARY(domain, name)                                                                           \
    template <class M, class T, class U, class C = common_floating<T, U>>                                              \
        requires requires(T const& x, U const& y) { domain::name(static_cast<C>(x), static_cast<C>(y)); } \
    constexpr auto name(T const& x, U const& y) noexcept                                                               \
    {                                                                                                                  \
        if constexpr (std::is_same_v<M, exact_t>)                                                                      \
        {                                                                                                              \
            static_assert(requires { domain::name(static_cast<C>(x), static_cast<C>(y), exact); },                     \
                          "wsl::mdarray : " #name " : pas de version exacte (design/interfaces.md, décision 63)");      \
            return domain::name(static_cast<C>(x), static_cast<C>(y), exact);                                          \
        }                                                                                                              \
        else                                                                                                           \
            return domain::name(static_cast<C>(x), static_cast<C>(y));                                                 \
    }
// <cmath>, approchée (sans borne documentée) : wsl::exact refusé.
#define WSL_MDARRAY_CMATH_APPROXIMATE(name)                                                                            \
    template <class M, class T>                                                                                        \
    constexpr auto name(T const& x) noexcept -> decltype(std::name(x))                                                 \
    {                                                                                                                  \
        static_assert(!std::is_same_v<M, exact_t>, "wsl::mdarray : " #name " vient de <cmath> et n'a pas de version "  \
                                                   "exacte (design/interfaces.md, décision 63 ; "  \
                                                   "ticket #57)");                                                      \
        return std::name(x);                                                                                           \
    }
// Exactes par nature (résultat représentable, ou arrondi correct imposé par IEEE 754).
#define WSL_MDARRAY_CMATH_EXACT_UNARY(name)                                                                            \
    template <class M, class T>                                                                                        \
    constexpr auto name(T const& x) noexcept -> decltype(std::name(x))                                                 \
    {                                                                                                                  \
        return std::name(x);                                                                                           \
    }
#define WSL_MDARRAY_CMATH_EXACT_BINARY(name)                                                                           \
    template <class M, class T, class U>                                                                               \
    constexpr auto name(T const& x, U const& y) noexcept -> decltype(std::name(x, y))                                  \
    {                                                                                                                  \
        return std::name(x, y);                                                                                        \
    }
    WSL_MDARRAY_WSL_UNARY(elementary_functions, sqrt)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, cbrt)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, exp)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, exp2)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, expm1)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, log)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, log2)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, log10)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, log1p)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, sin)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, cos)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, tan)
    WSL_MDARRAY_WSL_UNARY(elementary_functions, atan)
    WSL_MDARRAY_WSL_UNARY(special_functions, erf)
    WSL_MDARRAY_WSL_UNARY(special_functions, erfc)
    WSL_MDARRAY_WSL_UNARY(special_functions, tgamma)
    WSL_MDARRAY_WSL_UNARY(special_functions, lgamma)
    WSL_MDARRAY_WSL_BINARY(elementary_functions, pow)
    WSL_MDARRAY_WSL_BINARY(elementary_functions, atan2)
    WSL_MDARRAY_WSL_BINARY(elementary_functions, hypot)
    WSL_MDARRAY_CMATH_APPROXIMATE(asin)
    WSL_MDARRAY_CMATH_APPROXIMATE(acos)
    WSL_MDARRAY_CMATH_APPROXIMATE(sinh)
    WSL_MDARRAY_CMATH_APPROXIMATE(cosh)
    WSL_MDARRAY_CMATH_APPROXIMATE(tanh)
    WSL_MDARRAY_CMATH_APPROXIMATE(asinh)
    WSL_MDARRAY_CMATH_APPROXIMATE(acosh)
    WSL_MDARRAY_CMATH_APPROXIMATE(atanh)
    WSL_MDARRAY_CMATH_EXACT_UNARY(abs)
    WSL_MDARRAY_CMATH_EXACT_UNARY(floor)
    WSL_MDARRAY_CMATH_EXACT_UNARY(ceil)
    WSL_MDARRAY_CMATH_EXACT_UNARY(trunc)
    WSL_MDARRAY_CMATH_EXACT_UNARY(round)
    WSL_MDARRAY_CMATH_EXACT_UNARY(isnan)
    WSL_MDARRAY_CMATH_EXACT_UNARY(isinf)
    WSL_MDARRAY_CMATH_EXACT_UNARY(isfinite)
    WSL_MDARRAY_CMATH_EXACT_BINARY(fmod)
    WSL_MDARRAY_CMATH_EXACT_BINARY(fmin)
    WSL_MDARRAY_CMATH_EXACT_BINARY(fmax)
    WSL_MDARRAY_CMATH_EXACT_BINARY(copysign)
#undef WSL_MDARRAY_WSL_UNARY
#undef WSL_MDARRAY_WSL_BINARY
#undef WSL_MDARRAY_CMATH_APPROXIMATE
#undef WSL_MDARRAY_CMATH_EXACT_UNARY
#undef WSL_MDARRAY_CMATH_EXACT_BINARY
}
