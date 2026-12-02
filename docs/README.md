# Documentation

Une bibliothèque scientifique C++23 en en-têtes seuls, sous l'espace de noms `wsl` (nom
provisoire, remplacé avant la première version stable). Cette documentation suit l'arbre des
espaces de noms : un dossier par domaine, un `README.md` par dossier. Les exemples cités sont
dans [`examples/`](../examples), compilés et exécutés par la CI ; la conception de chaque
domaine (choix, algorithmes, mesures) est dans [`design/`](../design).

| Domaine | Alias conseillé | En-tête | Cible CMake | Contenu |
|---|---|---|---|---|
| [`wsl::integer`, `wsl::rational`, `wsl::real`, `wsl::certified`](numbers/README.md) | — | `<wsl/numbers>`, `<wsl/number>` | `wsl::numbers`, `wsl::integer`, `wsl::rational`, `wsl::real`, `wsl::certified`, `wsl::number` | les nombres exacts, réels et certifiés, le concept `wsl::number` |
| [`wsl::sets`](sets/README.md) | `sets` | `<wsl/sets>` | `wsl::sets` | intervalles (supports, domaines) |
| [`wsl::floating_point_arithmetic`](floating_point_arithmetic/README.md) | `fpa` | `<wsl/floating_point_arithmetic>` | `wsl::floating_point_arithmetic` | théorie des flottants : représentation, transformations exactes, arrondis dirigés, sommes |
| [`wsl::elementary_functions`](elementary_functions/README.md) | `ef` | `<wsl/elementary_functions>` | `wsl::elementary_functions` | `exp`, `log`, `pow`, `sin`, `sqrt`… reproductibles |
| [`wsl::special_functions`](special_functions/README.md) | `sf` | `<wsl/special_functions>` | `wsl::special_functions` | gamma, erreur, bêta et gamma incomplètes, Bessel |
| [`wsl::random`](random/README.md) | `rnd` | `<wsl/random>` | `wsl::random` | moteurs, tirages uniformes exacts, mélange |
| [`wsl::probability`](probability/README.md) | `proba` | `<wsl/probability>` | `wsl::probability` | lois, algèbre des lois, variables aléatoires |
| [`wsl::probability::stochastic_processes`](probability/stochastic_processes/README.md) | `stochproc` | `<wsl/probability/stochastic_processes>` | `wsl::probability::stochastic_processes` | processus et trajectoires |
| [`wsl::measure_theory`](measure_theory/README.md) | `meas` | `<wsl/measure_theory>` | `wsl::measure_theory` | mesures de référence |
| [`wsl::mdarray`](mdarray/README.md) | — | `<wsl/mdarray>` | `wsl::mdarray` | tableaux multidimensionnels, calcul par les axes |
| `wsl::permutation` (ci-dessous) | — | `<wsl/permutation>` | `wsl::permutation` | permutations de {0, …, n − 1} |

`wsl::wsl` lie tout. Un alias est défini chez l'utilisateur
(`namespace ef = wsl::elementary_functions;`), jamais par la bibliothèque.

## Conventions communes

- **En-têtes sans extension** : `#include <wsl/elementary_functions>` (le chemin est l'espace
  de noms) ; `<wsl/elementary_functions.hpp>` reste valable. Un dossier a son en-tête
  parapluie, un fichier par notion en dessous (`<wsl/special_functions/gamma>`).
- **Paramètres nommés** des objets mathématiques : `normal({.mean = 0.0, .stddev = 1.0})`.
- **`constexpr`** partout où le standard le permet ; `noexcept` quand rien ne peut échouer.
- **C++23**, transmis au projet qui lie une cible.

## Modes de calcul

Une seule étiquette, la même dans toutes les bibliothèques (`<wsl/modes>`, décisions 51 et 63
de [design/interfaces.md](../design/interfaces.md)). Sans étiquette : la voie la plus rapide,
d'erreur bornée et documentée ; `wsl::exact` exige l'arrondi correct de l'opération prise
isolément (tirage exact, pour un tirage). À terme, la garantie d'une composition entière sera
portée par le type des nombres (`certified`, `real`, `rational` : décisions 58 et 76, ticket #102).

```cpp
double y = ef::exp(x);                             // approché (erreur < 0,51 ulp)
double z = ef::exp(x, wsl::exact);                 // arrondi correct
double u = wsl::probability::variable{N}(g, wsl::exact);   // tirage exact (d'une variable de loi N)
```

- **Reproductibilité** (décision 51), sans étiquette : à build égal, mêmes bits ; d'une
  plateforme à l'autre, même résultat à la borne d'erreur près (le compilateur peut fusionner
  des produits en fma) ; en `wsl::exact`, mêmes bits partout, tirages compris.
- **Critère de reproductibilité** (décision 77) : un résultat ne dépend que des valeurs passées,
  des graines, et de **l'ordre des appels qui consomment du hasard ou créent des identités**
  (tirage sur un générateur, création d'une variable, `X()`). Ordre déterministe : résultat
  reproductible (au sens ci-dessus). Ce qui rend cet ordre non déterministe sort de la garantie,
  le résultat restant juste en loi : créer des variables dans plusieurs fils en même temps,
  partager un générateur entre fils, `X()` avec la graine globale dans un programme à plusieurs
  fils, un ordre qui dépend de l'ordonnanceur ou de l'itération d'un conteneur non ordonné. Lire
  en parallèle reste reproductible (`Z(proba::outcome(g[i]))`, un générateur par fil) : créer les
  variables avant de lancer les fils.
- `wsl::exact`, qu'une fonction ne sait pas honorer, est **refusé à la compilation**, par une
  contrainte détectable (`X(g, wsl::exact)` pour une variable dont la loi n'a pas de tirage exact ;
  `requires { sf::erf(x, wsl::exact); }` est faux).

## Permutations

`wsl::permutation` représente une permutation de {0, …, n − 1} : composition `s * t`,
`inverse()`, puissances, `cycles()`, `cycle_count()`, `sign()`, `inversions()` en
O(n log n), rang lexicographique, tout `constexpr`. Exemple :
[`examples/permutation/cycles.cpp`](../examples/permutation/cycles.cpp).
