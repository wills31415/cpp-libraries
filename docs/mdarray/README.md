# `wsl::mdarray`

`#include <wsl/mdarray>` — tableaux multidimensionnels et calcul **par les axes**, écrit
comme au tableau : le membre de gauche décide des axes libres, un axe répété à droite
seulement est sommé.

```cpp
auto [i, j, k] = wsl::axis<3>();
c[i, k] = a[i, j] * b[j, k];                  // produit matriciel
y[i] = tanh(W[i, j] * x[j] + b[i]);
r[i] = sum(j)(a[i, j]);
A[i, i] = 1;
```

- **Conteneur** `mdarray` (P1684 : sémantique de valeur, sans allocation pour des étendues
  fixes, littéral `{{1, 2}, {3, 4}}`) ; `extents`, `dextents`, `dims`, `layout_right`,
  `layout_left`, `layout_stride`, `mdspan` (noms et sémantique de `<mdspan>`).
- **Calcul sur tableaux entiers** : `y = x * x`, `hypot(x, y)`, fonctions de `ef` et `sf`
  (`<cmath>` pour `asin`, `acos` et les fonctions hyperboliques),
  `vectorize`, masques et `where`, réductions `sum`, `prod`, `min`, `max`, `argmin`,
  `argmax`, `all`, `any`, `count`.
- **Positions** `mdposition` et déplacements `mddisplacement` ; `div_euclid`, `rem_euclid`.
- **Garde-fous à la compilation** : axes incompatibles, axe libre absent à gauche…
- **Reproductibilité** (décision 51) : à build égal, mêmes bits (ordre des sommes fixé) ; la
  fusion en fma est permise ; une fonction de l'utilisateur s'écrit sans signature.
- **Modes** (décision 52) : `exp(x)` suit le défaut du projet, `exp(x, wsl::exact)` exige l'arrondi
  correct élément par élément, `erf(x, wsl::approximate)` l'approché ; une fonction sans version
  exacte refuse `wsl::exact` à la compilation, et sous `WSL_EXACT` exige `wsl::approximate` écrit.
- **Sommes exactes** (décision 52) : `sum(x, wsl::exact)`, `sum(j, wsl::exact)(A[i, j] * x[j])` rendent
  l'arrondi correct de la somme exacte (produits de deux facteurs sans erreur, accumulateur long),
  indépendant de l'ordre des termes. Sous `WSL_EXACT`, toutes les sommes de flottants sont exactes,
  contractions implicites comprises (`y[i] = A[i, j] * x[j]`, par le chemin général, sans la
  vectorisation du chemin à pas fixe) ; `sum(j, wsl::approximate)(…)` garde l'approché. `prod` est approché
  (`prod(x, wsl::approximate)` sous `WSL_EXACT`). Coût mesuré (Intel, `-O3 -march=native`) : de 13 à
  35 fois une somme approchée sur quelques milliers de termes, de 5 à 8 fois au-delà (grand
  superaccumulateur) ; produit scalaire : de 20 à 45 fois, 8 fois au-delà ; à réduire (#71).

Feuille de route (vues, algèbre linéaire, tenseurs) : [design/mdarray.md](../../design/mdarray.md)
et [design/algebra.md](../../design/algebra.md). Exemple :
[`examples/mdarray/axes.cpp`](../../examples/mdarray/axes.cpp).
