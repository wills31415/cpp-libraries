#pragma once

#include <wsl/modes.hpp>

// Grands entiers des tirages exacts : ceux de wsl::integer (design/interfaces.md, décision 74),
// sous leurs anciens noms.

#include <wsl/numbers/integer/detail/magnitude.hpp>
#include <wsl/random/engines.hpp>

namespace wsl::random::detail
{
    using wsl::detail::integers::big;
    using wsl::detail::integers::big_by_word;
    using wsl::detail::integers::big_division;
    using wsl::detail::integers::divide;
    using wsl::detail::integers::signed_big;
}
