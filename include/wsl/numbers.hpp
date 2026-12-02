#pragma once

// Les nombres de la bibliothèque (design/interfaces.md, décision 74) : la collection, dans
// l'espace wsl::. Le concept et les traits sont dans <wsl/number>, que chaque type inclut.
//
//   <wsl/numbers/integer>     wsl::integer : ℤ, sans borne
//   <wsl/numbers/rational>    wsl::rational : ℚ
//   <wsl/numbers/constants>   wsl::numbers::pi, e… (comme std::numbers)

#include <wsl/number.hpp>
#include <wsl/numbers/integer.hpp>
#include <wsl/numbers/rational.hpp>
#include <wsl/numbers/constants.hpp>
