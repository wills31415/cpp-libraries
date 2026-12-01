#pragma once

// Les fonctions élémentaires approchées, sous un nom court pour le code interne (les lois de
// probability, mdarray). Historique : elles empêchaient la bascule en exact sous WSL_EXACT,
// retiré (décision 63) ; ce sont désormais les appels sans étiquette.

#include <wsl/elementary_functions/algebraic.hpp>
#include <wsl/elementary_functions/exponential.hpp>
#include <wsl/elementary_functions/trigonometric.hpp>
#include <wsl/modes.hpp>

namespace wsl::elementary_functions::detail::pinned_approximate
{
#define WSL_EF_PINNED(name)                                                                                    \
    template <class... A>                                                                                      \
    constexpr auto name(A... a) noexcept -> decltype(elementary_functions::name(a...))         \
    {                                                                                                          \
        return elementary_functions::name(a...);                                                \
    }
    WSL_EF_PINNED(exp)
    WSL_EF_PINNED(exp2)
    WSL_EF_PINNED(expm1)
    WSL_EF_PINNED(log)
    WSL_EF_PINNED(log2)
    WSL_EF_PINNED(log10)
    WSL_EF_PINNED(log1p)
    WSL_EF_PINNED(pow)
    WSL_EF_PINNED(sqrt)
    WSL_EF_PINNED(cbrt)
    WSL_EF_PINNED(hypot)
    WSL_EF_PINNED(sin)
    WSL_EF_PINNED(cos)
    WSL_EF_PINNED(tan)
    WSL_EF_PINNED(atan)
    WSL_EF_PINNED(atan2)
#undef WSL_EF_PINNED

}
