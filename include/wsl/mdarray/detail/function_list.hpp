#pragma once

// Fonctions élément par élément (design/mdarray.md, I11 ; design/interfaces.md, décision 51), une
// seule liste pour les deux mondes (tableaux entiers, axes) : X(nom). Celles que wsl calcule
// viennent de wsl::elementary_functions et wsl::special_functions, figées en mode approché
// (erreur < 0,51 ulp, constexpr, mêmes bits à build égal quelle que soit la libm) ; les autres,
// de <cmath> (asin, acos, fonctions hyperboliques : #57), et les fonctions exactes par nature
// (abs, floor, fmin…).

#include <wsl/special_functions/detail/pinned_approximate.hpp>

#include <cmath>
#include <type_traits>

#define WSL_MDARRAY_UNARY_FUNCTIONS(X)                                                                                 \
    X(abs) X(sqrt) X(cbrt) X(exp) X(exp2) X(expm1) X(log) X(log2) X(log10) X(log1p) X(sin) X(cos) X(tan) X(asin)      \
    X(acos) X(atan) X(sinh) X(cosh) X(tanh) X(asinh) X(acosh) X(atanh) X(erf) X(erfc) X(tgamma) X(lgamma) X(floor)    \
    X(ceil) X(trunc) X(round) X(isnan) X(isinf) X(isfinite)

#define WSL_MDARRAY_BINARY_FUNCTIONS(X) X(pow) X(atan2) X(hypot) X(fmod) X(fmin) X(fmax) X(copysign)

namespace wsl::inline WSL_DEFAULTS::detail::mdarray::element_functions
{
    template <class T>
    constexpr auto as_floating(T const& x) noexcept
    {
        if constexpr (std::is_integral_v<T>)
            return static_cast<double>(x);
        else
            return x;
    }

    namespace pinned = special_functions::detail::pinned_approximate;

#define WSL_MDARRAY_WSL_UNARY(name)                                                                                    \
    template <class T>                                                                                                 \
    constexpr auto name(T const& x) noexcept -> decltype(pinned::name(as_floating(x)))                                 \
    {                                                                                                                  \
        return pinned::name(as_floating(x));                                                                           \
    }
#define WSL_MDARRAY_WSL_BINARY(name)                                                                                   \
    template <class T, class U, class C = std::common_type_t<decltype(as_floating(std::declval<T>())),                 \
                                                             decltype(as_floating(std::declval<U>()))>>                \
    constexpr auto name(T const& x, U const& y) noexcept -> decltype(pinned::name(static_cast<C>(x), static_cast<C>(y))) \
    {                                                                                                                  \
        return pinned::name(static_cast<C>(x), static_cast<C>(y));                                                     \
    }
    WSL_MDARRAY_WSL_UNARY(sqrt)
    WSL_MDARRAY_WSL_UNARY(cbrt)
    WSL_MDARRAY_WSL_UNARY(exp)
    WSL_MDARRAY_WSL_UNARY(exp2)
    WSL_MDARRAY_WSL_UNARY(expm1)
    WSL_MDARRAY_WSL_UNARY(log)
    WSL_MDARRAY_WSL_UNARY(log2)
    WSL_MDARRAY_WSL_UNARY(log10)
    WSL_MDARRAY_WSL_UNARY(log1p)
    WSL_MDARRAY_WSL_UNARY(sin)
    WSL_MDARRAY_WSL_UNARY(cos)
    WSL_MDARRAY_WSL_UNARY(tan)
    WSL_MDARRAY_WSL_UNARY(atan)
    WSL_MDARRAY_WSL_UNARY(erf)
    WSL_MDARRAY_WSL_UNARY(erfc)
    WSL_MDARRAY_WSL_UNARY(tgamma)
    WSL_MDARRAY_WSL_UNARY(lgamma)
    WSL_MDARRAY_WSL_BINARY(pow)
    WSL_MDARRAY_WSL_BINARY(atan2)
    WSL_MDARRAY_WSL_BINARY(hypot)
#undef WSL_MDARRAY_WSL_UNARY
#undef WSL_MDARRAY_WSL_BINARY

    using std::abs;
    using std::acos;
    using std::acosh;
    using std::asin;
    using std::asinh;
    using std::atanh;
    using std::ceil;
    using std::copysign;
    using std::cosh;
    using std::floor;
    using std::fmax;
    using std::fmin;
    using std::fmod;
    using std::isfinite;
    using std::isinf;
    using std::isnan;
    using std::round;
    using std::sinh;
    using std::tanh;
    using std::trunc;
}
