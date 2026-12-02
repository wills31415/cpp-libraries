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

**Sur les encadrements** (`wsl::certified<float>`, `wsl::certified<double>` ; #107, #128) : `exp`,
`exp2`, `expm1`, `log`, `log2`, `log10`, `log1p`, `sqrt`, `cbrt`, `atan`, `sin`, `cos`, `tan`,
`hypot`, `pow` encadrent f du nombre encadré. Les bornes viennent de l'arrondi correct (la valeur
exacte est entre son prédécesseur et son successeur) : à un ulp au plus de l'enveloppe des arrondis
corrects (`sqrt` : l'encadrement le plus serré). Domaines (décision 76) : entièrement dehors,
`std::domain_error` ; à cheval sur le bord, `wsl::undecidable` (`log` de [−1, 2], un pôle de `tan`
peut-être atteint) ; `sin` et `cos` repèrent leurs sommets k π/2 avec π/2 encadré ; `pow` : x > 0,
ou x = 0 et y > 0 ; `atan2` (#125) : extremums aux coins, la coupure (y = 0, x < 0) ou l'origine
peut-être atteintes, `wsl::undecidable`.

```cpp
wsl::certified<double> x(1);
ef::exp(x);       // [e⁻, e⁺], à un ulp près
ef::sin(x * 3);   // encadre sin 3
```

**Sur les réels calculables** (`wsl::real` ; #108) : `ef::exp(x)`… rendent le réel f(x), calculé en
précision arbitraire à la lecture (voir [`docs/numbers`](../numbers/README.md)).

Exemple : [`examples/elementary_functions/modes.cpp`](../../examples/elementary_functions/modes.cpp).
