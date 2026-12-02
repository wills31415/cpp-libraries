# `wsl::probability::stochastic_processes` (`stochproc`)

`#include <wsl/probability/stochastic_processes>` — processus stochastiques
(`stochproc::processes`) et leurs trajectoires, paresseuses et exactes : on n'engendre que les
instants observés, et la valeur en un instant ne dépend pas de la grille demandée.

- **Temps discret** : `markov_chain`, `random_walk`, `polya_urn`, `chinese_restaurant`.
- **Temps continu** : `brownian_motion`, `brownian_bridge`, `ornstein_uhlenbeck`,
  `poisson_process`, `compound_poisson`, `continuous_markov_chain`.

```cpp
namespace stochproc = wsl::probability::stochastic_processes;
auto W = stochproc::processes::brownian_motion({.drift = 0.0, .volatility = 1.0}).on_grid({0.25, 0.5, 1.0});
wsl::probability::variable B{W};   // une loi ne se tire pas : une variable de loi W
auto w = B(g);      // les valeurs aux trois instants
```

Les processus à marcheur sont des variables (décision 81), en convention càdlàg :

```cpp
wsl::probability::variable N{processes::poisson_process({.rate = 3.0})};
auto const path = N(w);            // la trajectoire de l'issue : path[k] le k-ième saut
path.count(2.0);                   // N(2) = #{k : T_k <= 2}, le saut en 2 compris
```

Le mouvement brownien est lui-même une variable (décisions 73 et 80) :

```cpp
wsl::probability::variable B{processes::brownian_motion({.drift = 0.0, .volatility = 1.0})};
auto const w = wsl::probability::outcome(g);
auto const path = B(w);            // la trajectoire de l'issue : path(0.3), path(5.5), dans tout ordre
path.exact(0.75);                  // wsl::real exact (tout instant double est dyadique)
auto const X = B.at(1.0) - B.at(0.5);   // une variable réelle ; Var(X) = σ² · 0,5 par la structure
X(w, wsl::exact);                  // l'arrondi correct du réel exact
```

Exemple : [`examples/probability/stochastic_processes/brownian.cpp`](../../../examples/probability/stochastic_processes/brownian.cpp).
