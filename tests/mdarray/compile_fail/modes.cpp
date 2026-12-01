// Délai : 180
// Modes des fonctions de mdarray (design/interfaces.md, décisions 52 et 63) : wsl::exact refusé
// à la compilation pour une fonction sans version exacte.
#include <wsl/mdarray.hpp>

// ERREUR 1 : pas de version exacte
// ERREUR 2 : n'a pas de version exacte
// ERREUR 3 : prod n'a pas de version exacte

using V = wsl::mdarray<double, wsl::dims<1>>;

double f()
{
    V x(wsl::dims<1>(4)), y(wsl::dims<1>(4));
    for (int i = 0; i < 4; ++i)
        x[i] = 0.25 * i;
#if CASE == 1
    y = erf(x, wsl::exact);                       // sf::erf : pas de version exacte
#elif CASE == 2
    y = asin(x, wsl::exact);                      // <cmath>
#elif CASE == 3
    return prod(x, wsl::exact);
#else
    auto [i, j] = wsl::axis<2>();
    wsl::mdarray<double, wsl::dims<2>> A(4, 4);
    y[i] = sum(j, wsl::exact)(A[i, j] * x[j]) + sum(j)(A[i, j]);
    y[i] += prod(j)(A[i, j]) + prod(x) + sum(x, wsl::exact);
    y = exp(x, wsl::exact) + erf(x) + asin(x) + abs(x, wsl::exact) + lgamma(x + 1) + tanh(x);
#endif
    return y[1];
}
