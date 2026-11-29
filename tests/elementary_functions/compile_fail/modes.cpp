// Modes des fonctions élémentaires : refus à la compilation (design/interfaces.md, décision 25).
// Toutes acceptent wsl::exact (correctement arrondies) ; restent refusées deux étiquettes d'un
// même axe et un argument qui n'est pas une étiquette.
#include <wsl/elementary_functions.hpp>

// ERREUR 1 : no matching function
// ERREUR 2 : no matching function

namespace ef = wsl::elementary_functions;

double f(double x)
{
#if CASE == 1
    return ef::exp(x, wsl::portable, wsl::deterministic);   // deux étiquettes de l'axe de la reproductibilité
#elif CASE == 2
    return ef::pow(x, 2.0, 3);                              // 3 n'est pas une étiquette
#else
    return ef::sqrt(x, wsl::exact) + ef::sin(x, wsl::exact) + ef::cbrt(x, wsl::exact)    // exactes
         + ef::hypot(x, x, wsl::portable, wsl::exact) + ef::pow(x, 2.5, wsl::exact) + ef::exp(x, wsl::approximate);
#endif
}
