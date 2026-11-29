#pragma once

// Les fonctions spéciales figées en mode approché (leur seule version), pour le code qui ne
// doit pas basculer sous WSL_EXACT : les lois de probability (#50) et mdarray.

#include <wsl/elementary_functions/detail/pinned_approximate.hpp>
#include <wsl/modes.hpp>
#include <wsl/special_functions.hpp>

namespace wsl::inline WSL_DEFAULTS::special_functions::detail::pinned_approximate
{
    using namespace elementary_functions::detail::pinned_approximate;

#define WSL_SF_PINNED(name)                                                                                    \
    template <class... A>                                                                                      \
    constexpr auto name(A... a) noexcept -> decltype(special_functions::name(a..., wsl::approximate))            \
    {                                                                                                          \
        return special_functions::name(a..., wsl::approximate);                                                   \
    }
    WSL_SF_PINNED(erf)
    WSL_SF_PINNED(erfc)
    WSL_SF_PINNED(erf_inv)
    WSL_SF_PINNED(erfc_inv)
    WSL_SF_PINNED(lgamma)
    WSL_SF_PINNED(tgamma)
    WSL_SF_PINNED(digamma)
    WSL_SF_PINNED(beta)
    WSL_SF_PINNED(lbeta)
    WSL_SF_PINNED(gamma_p)
    WSL_SF_PINNED(gamma_q)
    WSL_SF_PINNED(gamma_p_inv)
    WSL_SF_PINNED(gamma_q_inv)
    WSL_SF_PINNED(ibeta)
    WSL_SF_PINNED(ibetac)
    WSL_SF_PINNED(ibeta_inv)
    WSL_SF_PINNED(ibetac_inv)
    WSL_SF_PINNED(cyl_bessel_i)
#undef WSL_SF_PINNED

}
