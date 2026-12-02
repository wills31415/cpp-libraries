// Délai : 180
// Modes des tirages : refus à la compilation (design/interfaces.md, décisions 41, 63 et 72 : seules
// les variables se tirent).
#include <wsl/probability.hpp>
#include <wsl/random.hpp>

// ERREUR 1 : n'a pas de tirage exact
// ERREUR 2 : n'a pas de tirage exact

namespace proba = wsl::probability;

double f()
{
    wsl::random::engines::pcg64 g(1);
    proba::variable const G{proba::laws::gamma({.rate = 1.0, .shape = 2.5})};   // tirage approché seulement
    proba::variable const E{proba::laws::exponential({.rate = 2.0})};            // tirage exact
#if CASE == 1
    return G(g, wsl::exact);
#elif CASE == 2
    return proba::detail::sample(G.law(), g, wsl::exact);
#else
    return E(g) + E(g, wsl::exact) + G(g) + G(g);
#endif
}
