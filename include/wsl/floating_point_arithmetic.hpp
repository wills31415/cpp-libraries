#pragma once

// wsl::floating_point_arithmetic (alias conseillé : namespace fpa = wsl::floating_point_arithmetic;)
// — la théorie des nombres flottants binaires (design/interfaces.md, décision 66 ; Muller et al.,
// Handbook of Floating-Point Arithmetic, 2018), pour float (binary32) et double (binary64) :
//
//   représentation           exponent, ulp, successor, predecessor
//   transformations exactes  two_sum, fast_two_sum, two_product, unfused_mul
//   arrondis dirigés         add, subtract, multiply, divide, sqrt, round<T>, dans la direction
//                            to_nearest, toward_zero, toward_positive ou toward_negative, sans
//                            toucher au mode d'arrondi du processeur
//   sommes                   sum : correctement arrondie, dans une direction
//
// Restent internes (detail) : la virgule fixe multiprécision de Ziv, la représentation des
// accumulateurs longs, les barrières (opaque). Conditions de la reproductibilité, vérifiées à la
// compilation : design/special.md, §2.3.

#include <wsl/floating_point_arithmetic/detail/primitives.hpp>
#include <wsl/floating_point_arithmetic/error_free.hpp>
#include <wsl/floating_point_arithmetic/representation.hpp>
#include <wsl/floating_point_arithmetic/rounding.hpp>
#include <wsl/floating_point_arithmetic/sum.hpp>
