# `wsl::elementary_functions` (`ef`)

`#include <wsl/elementary_functions>` — les fonctions élémentaires de `<cmath>`, en `float`
et `double`, **reproductibles** et `constexpr`, sans aucun appel à la libm du système.

| En-tête | Fonctions |
|---|---|
| `<wsl/elementary_functions/exponential>` | `exp`, `exp2`, `expm1`, `log`, `log2`, `log10`, `log1p`, `pow` |
| `<wsl/elementary_functions/trigonometric>` | `sin`, `cos`, `tan`, `atan`, `atan2` |
| `<wsl/elementary_functions/algebraic>` | `sqrt`, `cbrt`, `hypot` |

```cpp
namespace ef = wsl::elementary_functions;
double a = ef::exp(x);                    // approché (défaut) : erreur < 0,51 ulp
double b = ef::exp(x, wsl::exact);        // arrondi correct : mêmes bits sur toute plateforme
constexpr double c = ef::log(2.0);
```

- **Reproductibilité** ([modes](../README.md#modes-de-calcul), décision 51) : à build égal,
  mêmes bits ; le compilateur peut fusionner des produits en fma, ce qui change au plus un
  arrondi d'une plateforme à l'autre (dans la borne d'erreur). En `wsl::exact`, mêmes bits
  partout, à la compilation comme à l'exécution.
- **Précision** : erreur mesurée de 0,50 ulp environ (arrondi fidèle, moins de 1 ulp
  garanti) ; table : [design/special.md](../../design/special.md), §6.
- **Arrondi correct** (`wsl::exact`, décision 41) : **toutes les fonctions** du domaine rendent
  l'arrondi correct sur `wsl::exact` (`ef::exp(x, wsl::exact)`), le même sur toute plateforme ;
  voie rapide en double-double, voie précise multiprécision dans les rares cas indécis (méthode
  de Ziv) ; de 1,1 à 5 fois environ le coût de la version approchée. `cbrt` et `hypot`, algébriques,
  tranchent les cas indécis par une comparaison exacte aux milieux (m³ contre x, m² contre
  x² + y²). Les milieux exacts (`hypot` : triplets de Pythagore ; `pow` : (2²⁷ − 1)², 3⁵ 2⁻¹⁰⁷⁵…)
  s'arrondissent au pair.
- Valeurs particulières, signe des zéros, infinis et NaN : ceux de l'annexe F du standard C.

**Sur les intervalles** (`wsl::interval<float>`, `wsl::interval<double>` ; #107) : `exp`, `exp2`,
`expm1`, `log`, `log2`, `log10`, `log1p`, `sqrt`, `cbrt`, `atan`, `sin`, `cos`, `tan`, `hypot`,
`pow` rendent un intervalle qui contient f(x) pour tout x de l'argument. Les bornes viennent de
l'arrondi correct (la valeur exacte est entre son prédécesseur et son successeur) : à un ulp au plus
de l'enveloppe des arrondis corrects (`sqrt` : l'encadrement le plus serré). Domaines comme IEEE
1788 (`log([−1, 2])` = [−∞, log 2], `log([−2, −1])` = ∅) ; `sin` et `cos` repèrent leurs sommets
k π/2 avec π/2 encadré ; un pôle de `tan` dans l'argument donne tout ℝ ; `pow` sur x ≥ 0. Pas encore :
`atan2`, et les fonctions spéciales (bornes d'erreur mesurées, non prouvées).

```cpp
wsl::interval<double> I(1, 2);
ef::exp(I);       // [e, e²], à un ulp près
ef::sin(wsl::interval(0.0, 3.2));   // [sin 3,2, 1] : le sommet π/2 est dedans
```

**Sur les réels calculables** (`wsl::real` ; #108) : `ef::exp(x)`… rendent le réel f(x), calculé en
précision arbitraire à la lecture (voir [`docs/numbers`](../numbers/README.md)).

Exemple : [`examples/elementary_functions/modes.cpp`](../../examples/elementary_functions/modes.cpp).
