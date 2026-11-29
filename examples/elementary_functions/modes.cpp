// Fonctions élémentaires : les deux modes de l'algorithme (design/interfaces.md, décisions 24 à
// 27, 51). Par défaut, approché : erreur < 0,51 ulp, mêmes bits à build égal (le compilateur
// peut fusionner des produits en fma). wsl::exact : l'arrondi correct, donc mêmes bits sur toute
// plateforme, à la compilation comme à l'exécution.

#include <wsl/elementary_functions>

#include <cstdio>

namespace ef = wsl::elementary_functions;

int main()
{
    double const x = 0.75;
    double const fast = ef::exp(x);                    // approché (le défaut)
    double const same = ef::exp(x, wsl::exact);        // arrondi correct : mêmes bits partout
    std::printf("exp(%g) = %.17g (approché), %.17g (exact)\n", x, fast, same);

    // Calcul à la compilation : en exact, le même résultat qu'à l'exécution.
    constexpr double c = ef::log(2.0, wsl::exact);
    std::printf("log(2) = %.17g, constexpr\n", c);
    return c == ef::log(2.0, wsl::exact) ? 0 : 1;
}
