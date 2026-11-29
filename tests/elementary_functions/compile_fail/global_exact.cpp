// WSL_EXACT, mode strict (design/interfaces.md, décisions 41 et 50) : le défaut du projet est
// exact, et une fonction sans version exacte est refusée, même appelée sans étiquette.
#define WSL_EXACT 1
#include <wsl/elementary_functions.hpp>
#include <wsl/special_functions.hpp>

// ERREUR 1 : pas de version exacte
// ERREUR 2 : pas de version exacte
// ERREUR 3 : pas de version exacte

double f(double x)
{
#if CASE == 1
    return wsl::elementary_functions::pow(x, 2.0);            // le défaut est exact
#elif CASE == 2
    return wsl::special_functions::erf(x);
#elif CASE == 3
    return wsl::elementary_functions::pow(x, 2.0, wsl::portable);   // l'étiquette de l'autre axe n'y change rien
#else
    return wsl::elementary_functions::sqrt(x) + wsl::elementary_functions::exp(x)    // exactes
         + wsl::elementary_functions::log(x) + wsl::elementary_functions::atan2(x, 1.0) + wsl::elementary_functions::cbrt(x)
         + wsl::elementary_functions::hypot(x, 1.0) + wsl::elementary_functions::pow(x, 2.0, wsl::approximate);
#endif
}
