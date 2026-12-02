# Les nombres : `<wsl/number>`, `<wsl/numbers>`

La garantie d'un calcul est portée par le **type** de ses nombres (décision 58 de
[design/interfaces.md](../../design/interfaces.md)) : `double` est rapide et approché, les types
exacts rendent la vraie valeur. Chaque type représente un ensemble (ℤ, ℚ, ℝ) avec une garantie, et
le type d'un résultat vient de la **clôture** de l'ensemble par l'opération (décision 59).

| Type | En-tête | Ensemble | Garantie |
|---|---|---|---|
| `float`, `double` | — | ℝ | approchée |
| entiers machine | — | ℤ (sauf débordement) | exacte |
| `wsl::integer` | `<wsl/numbers/integer>` | ℤ, sans borne | exacte |
| `wsl::rational` | `<wsl/numbers/rational>` | ℚ | exacte |

À venir (#102) : `wsl::interval<T>` (encadrements certifiés), `wsl::real` (réels calculables),
les constantes `wsl::numbers::pi`… et le littéral exact `0.1_q`.

```cpp
#include <wsl/numbers>                         // toute la collection

wsl::integer n = wsl::integer(2).pow(200);     // 2²⁰⁰ exactement
wsl::rational q(1, 3);
q + wsl::rational(1, 6);                       // 1/2
wsl::integer(7) / 2;                           // 7/2 : ℤ n'est pas clos par la division
div_euclid(wsl::integer(-7), wsl::integer(2)); // −4 (et rem_euclid : 1)
static_cast<double>(q);                        // arrondi correct
```

**Le concept** `wsl::number` (`<wsl/number>`, léger : les domaines n'incluent que lui) et ses traits
`wsl::number_set_v<T>` et `wsl::guarantee_v<T>`. La liste des types est fermée (décision 65) :
`float`, `double`, les entiers machine, les types de la collection ; `long double` est refusé (sa
précision dépend de la plateforme).

**Mélanges** (décision 60). Un entier machine se mêle à tout (`q * 3 + 1`). Un flottant mêlé à un
type exact **ne compile pas** : `0.1` n'est pas 1/10, mais le double le plus proche,
0,1000000000000000055511151231257827… Une donnée flottante entre par une conversion écrite,
vérifiée (décision 69) : `wsl::rational(x)` prend la valeur exacte d'un flottant fini et refuse ±∞
et NaN ; `wsl::integer(x)` refuse aussi un flottant non entier (`std::domain_error`). La conversion
vers un flottant s'écrit `static_cast<double>(q)` : c'est l'arrondi correct.

**Lecture et écriture** : `to_string(n)`, `std::format("{}", q)` (`-3/2`), `operator<<` ;
`wsl::integer("123456789012345678901234567890")`.
