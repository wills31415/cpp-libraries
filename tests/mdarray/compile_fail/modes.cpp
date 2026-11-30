// Modes des fonctions de mdarray (design/interfaces.md, décision 52) : wsl::exact refusé à la
// compilation pour une fonction sans version exacte ; sous WSL_EXACT, le défaut est exact.
#if CASE == 3 || CASE == 4 || CASE == 5 || CASE == 6
#    define WSL_EXACT 1
#endif
#include <wsl/mdarray.hpp>

// ERREUR 1 : pas de version exacte
// ERREUR 2 : n'a pas de version exacte
// ERREUR 3 : pas de version exacte
// ERREUR 4 : n'a pas de version exacte
// ERREUR 5 : contraction implicite
// ERREUR 6 : prod n'a pas de version exacte
// ERREUR 7 : prod n'a pas de version exacte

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
    y = lgamma(x + 1);                            // WSL_EXACT : le défaut est exact
#elif CASE == 4
    y = tanh(x);                                  // WSL_EXACT, <cmath>
#elif CASE == 5
    auto [i, j] = wsl::axis<2>();
    wsl::mdarray<double, wsl::dims<2>> A(4, 4);
    y[i] = A[i, j] * x[j];                        // WSL_EXACT : contraction implicite
#elif CASE == 6
    return prod(x);                               // WSL_EXACT : prod approché
#elif CASE == 7
    return prod(x, wsl::exact);
#else
    auto [i, j] = wsl::axis<2>();
    wsl::mdarray<double, wsl::dims<2>> A(4, 4);
    y[i] = sum(j, wsl::exact)(A[i, j] * x[j]) + sum(j, wsl::approximate)(A[i, j]);
    y[i] += prod(j, wsl::approximate)(A[i, j]) + prod(x, wsl::approximate) + sum(x, wsl::exact);
    y = exp(x, wsl::exact) + erf(x, wsl::approximate) + asin(x, wsl::approximate) + abs(x, wsl::exact);
#endif
    return y[1];
}
