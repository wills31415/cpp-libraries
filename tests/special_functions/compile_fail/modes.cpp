// Modes des fonctions spéciales : wsl::exact refusé à la compilation, aucune n'étant encore
// correctement arrondie (design/interfaces.md, décision 25).
#include <wsl/special_functions.hpp>

// ERREUR 1 : pas de version exacte
// ERREUR 2 : pas de version exacte

namespace sf = wsl::special_functions;

double f(double x)
{
#if CASE == 1
    return sf::erf(x, wsl::exact);
#elif CASE == 2
    return sf::lgamma(x, wsl::portable, wsl::exact);       // l'étiquette de l'autre axe n'y change rien
#else
    return sf::erf(x, wsl::approximate) + sf::lgamma(x, wsl::portable);
#endif
}
