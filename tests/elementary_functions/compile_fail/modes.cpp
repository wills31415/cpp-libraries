// Modes des fonctions élémentaires : refus à la compilation (design/interfaces.md, décision 63).
// Toutes acceptent wsl::exact (correctement arrondies) ; restent refusés deux étiquettes et un
// argument qui n'est pas une étiquette.
#include <wsl/elementary_functions.hpp>

// ERREUR 1 : no matching function
// ERREUR 2 : no matching function

namespace ef = wsl::elementary_functions;

double f(double x)
{
#if CASE == 1
    return ef::exp(x, wsl::exact, wsl::exact);   // deux étiquettes
#elif CASE == 2
    return ef::pow(x, 2.0, 3);                              // 3 n'est pas une étiquette
#else
    return ef::sqrt(x, wsl::exact) + ef::sin(x, wsl::exact) + ef::cbrt(x, wsl::exact)    // exactes
         + ef::hypot(x, x, wsl::exact) + ef::pow(x, 2.5, wsl::exact) + ef::exp(x);
#endif
}
