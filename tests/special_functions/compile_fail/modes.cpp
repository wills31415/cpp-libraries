// Modes des fonctions spéciales : wsl::exact refusé à la compilation, aucune n'étant encore
// correctement arrondie (design/interfaces.md, décision 25).
#include <wsl/special_functions.hpp>

// ERREUR 1 : approximate_allowed
// ERREUR 2 : approximate_allowed

namespace sf = wsl::special_functions;

double f(double x)
{
#if CASE == 1
    return sf::erf(x, wsl::exact);
#elif CASE == 2
    return sf::lgamma(1.0 + x, wsl::exact);
#else
    return sf::erf(x, wsl::approximate) + sf::lgamma(x);
#endif
}
