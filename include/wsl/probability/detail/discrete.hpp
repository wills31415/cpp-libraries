#pragma once

#include <wsl/modes.hpp>
#include <wsl/probability/detail/base.hpp>

// Quantiles des lois discrètes : plus petit k tel que F(k) >= p, F connue par sa
// plus petite part (F ou 1 − F, en double-double à exposant séparé, à 2^-64 près),
// comparée à p exactement — le quantile est celui de la vraie loi, sauf si F(k)
// tombe à 2^-60 près (relativement) de p.

#include <wsl/random/detail/arithmetic.hpp>
#include <wsl/random/detail/float_math.hpp>

#include <limits>

namespace wsl::inline WSL_DEFAULTS::probability::detail
{
    // signe de v − d, v >= 0 à l'échelle, d >= 0 en double-double.
    constexpr int compare(scaled const& v, sd::double_double d) noexcept
    {
        if (d.hi == 0)
            return v.hi == 0 ? 0 : 1;
        if (v.hi == 0)
            return -1;
        scaled const r = v / normalized(d.hi, d.lo);                        // v/d = (hi + lo) 2^e
        if (r.e != 0)
            return r.e < 0 ? -1 : 1;
        if (r.hi != 1.0)
            return r.hi < 1.0 ? -1 : 1;
        return r.lo < 0 ? -1 : r.lo > 0 ? 1 : 0;
    }

    // F >= p, value = F si is_f, sinon value = 1 − F.
    constexpr bool at_least(scaled const& value, bool is_f, double p) noexcept
    {
        if (is_f)
            return compare(value, {p, 0.0}) >= 0;
        auto const [q_hi, q_lo] = sd::two_sum(1.0, -p);                     // 1 − p, exact
        return compare(value, {q_hi, q_lo}) <= 0;                           // 1 − F <= 1 − p
    }

    // at_least et at_most en double-double, smallest_true : dans random::detail (partagés avec
    // measure_theory).
    using random::detail::at_least;

    // Φ⁻¹(p), p dans (0, 1), approché (point de départ des recherches).
    constexpr double normal_quantile_guess(double p) noexcept
    {
        return -sd::unfused_mul(sqrt2_hi, wsl::random::detail::pm::erfc_inv(2.0 * p));
    }
}
