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
| `wsl::certified<float>`, `wsl::certified<double>` | `<wsl/numbers/certified>` | ℝ | certifiée |
| `wsl::real` | `<wsl/numbers/real>` | ℝ, réels calculables | exacte (lecture : arrondi correct) |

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

## Constantes exactes et littéral `_q`

Une **constante** garde sa valeur exacte et s'évalue dans le type qu'elle rencontre : celui de
l'autre opérande, ou de la variable qui la reçoit (décisions 70 et 75). Un littéral décimal
suffixé `_q` est une constante : `0.1_q` vaut 1/10. Les constantes de `<numbers>` sont dans
`wsl::numbers` (`<wsl/numbers/constants>`), sous les mêmes noms.

```cpp
using namespace wsl::literals;                 // ou using namespace wsl;
using wsl::numbers::pi;

double a = 2 * x + 0.1_q;                      // x double : le double le plus proche de 1/10
wsl::rational q = 0.1_q;                       // 1/10 exactement
float f = pi;                                  // l'arrondi correct de π dans float
constexpr double tau = 2 * pi;                 // une expression de constantes, évaluée en double
template <wsl::number T> T g(T x) { return 2 * x + 0.1_q; }   // un code pour tous les types
wsl::numbers::pi_v<double>;                    // le type nommé, comme std::numbers::pi_v
```

- **Arrondi correct** : en `float` et en `double`, un littéral `_q` vaut l'arrondi correct de sa
  valeur décimale (le même que le compilateur pour le littéral sans suffixe), calculé à la
  compilation.
- **Opération par opération** : en `double`, `2 * pi / 3` est évalué comme avec `std::numbers`,
  ce n'est pas l'arrondi correct de 2π/3 ; `inv_pi`, `sqrt2`… sont les arrondis corrects de 1/π,
  √2…
- **Refus à la compilation** : une constante irrationnelle n'a pas de valeur dans `rational`
  (`pi_v<wsl::rational>`) ; un littéral non entier, pas de valeur dans un type entier
  (`wsl::integer(2) * 0.5_q` : écrire `wsl::rational(n) * 0.5_q`) ; `_q` n'accepte que l'écriture
  décimale.
- **`auto`** : `auto t = 2 * pi;` est une expression de constantes, pas encore un nombre ; elle
  s'affiche (`std::format`) en `double`. Une fonction de l'utilisateur surchargée pour `float` et
  `double` est ambiguë avec une constante : écrire `f(double(pi))`.

## Encadrements : `wsl::certified<F>`

Un réel connu par un encadrement [a, b] de flottants `F` (`float`, `double` ; décision 76). Ce
n'est pas un objet mathématique, c'est un **procédé de calcul** : garder la garantie plus vite
qu'avec `wsl::real`. Chaque opération rend l'encadrement le plus serré de son résultat exact, par
les arrondis dirigés de [`fpa`](../floating_point_arithmetic/README.md), sans toucher au mode du
processeur : mêmes bits partout. Les intervalles, eux, sont des ensembles :
[`wsl::sets::interval`](../sets/README.md).

```cpp
wsl::certified<double> x(2), y = wsl::numbers::pi;
auto z = sqrt(x) * y + 0.1_q;        // 0.1_q : son encadrement le plus serré
z.lower(); z.upper();                // le nombre est entre les deux
z.midpoint(); z.radius();            // une valeur approchée, et l'écart au plus
double(z);                           // l'arrondi correct, ou wsl::undecidable
float(z);                            // souvent décidé : l'encadrement tient dans un seul float
wsl::certified<double>(wsl::real(2) / 3);   // un réel : l'encadrement le plus serré (un ulp)
```

- **Naissance** : d'une valeur exacte (entier, `wsl::integer`, `wsl::rational`, `wsl::real`,
  constante, `wsl::certified<double>(x)` pour la valeur exacte d'un double) ou d'un calcul (`+ − × ÷`,
  `sqrt`, `abs`, `min`, `max`, fonctions de `ef`) ; jamais de bornes données.
- **Domaines** : un encadrement entièrement hors du domaine, `std::domain_error` ; à cheval sur son
  bord, `wsl::undecidable` (`1 / x` avec x ∈ [−1, 1], `sqrt` de [−1, 4]). Une hypothèse s'écrit :
  `sqrt(max(x, 0))`.
- **Comparaisons à trois valeurs** (décision 64) : `x < y` rend un `wsl::tribool`, vrai si x est
  entièrement sous y, faux si y est sous x, `wsl::undecided` s'ils se chevauchent ; `if (x < y)`
  lève `wsl::undecidable` sur l'indécis. Connecteurs de Kleene : `&&`, `||`, `!`.
- **Mélanges** (décision 59) : un entier, un `rational`, une constante (`0.1_q`, `pi`), un `real`
  donnent un `certified` ; `certified<float>` et `certified<double>`, un `certified<double>` ; un
  `double` est refusé (décision 60).
- **La dépendance n'est pas suivie** : x − x contient 0 sans valoir 0 ; `wsl::real` n'a pas cette
  limite.

## Écriture décimale

`wsl::to_string(x)` et `wsl::to_string(x, n)` (n chiffres significatifs) pour **tous** les nombres,
`int` et `double` compris (décision 76) ; `std::format` accepte la syntaxe d'un `double` : `{:.50}`,
`{:.50f}`, `{:.20e}`, `{:.{}}`. Chaque chiffre affiché est l'**arrondi correct** (au pair) du nombre.

```cpp
wsl::to_string(wsl::rational(1, 3));           // "1/3" : l'écriture exacte
wsl::to_string(wsl::rational(1, 3), 5);        // "0.33333"
std::format("{:.50}", wsl::real::pi());        // 50 chiffres, tous corrects
std::format("{}", wsl::real::pi());            // ne compile pas : préciser le nombre de chiffres
wsl::to_string(wsl::certified<double>(1) / 3); // "0.333333333333333" : tous les chiffres garantis
std::format("{:.20f}", wsl::certified<double>(1) / 3);   // "0.333333333333333…"
```

- **Sans précision** : `integer`, `rational`, l'écriture exacte ; `certified`, tous les chiffres que
  l'encadrement garantit ; `double`, l'écriture la plus courte ; **`real` exige la précision** (un
  réel n'a pas de nombre de chiffres naturel) ; un flux (`<<`) donne la sienne (`std::setprecision`).
- **Chiffre indécidable** (un réel exactement au milieu de deux décimales sans que ce soit
  prouvable, un encadrement trop large) : les chiffres garantis seulement, suivis de « … ».

## Réels calculables : `wsl::real`

Un `wsl::real` garde le **graphe** de son calcul et le réévalue à précision croissante, à la
demande (décision 61) : aucune opération n'arrondit. Sa lecture en `double` est l'**arrondi correct
de l'expression entière** — un seul arrondi, à la fin —, obtenu en évaluant tout le graphe en
arithmétique de boules (centre à précision arbitraire, rayon majoré) jusqu'à ce que l'encadrement
tienne dans un seul intervalle d'arrondi.

```cpp
wsl::real two = 2;
wsl::real s = sqrt(two);
static_cast<double>(s);              // l'arrondi correct de √2
wsl::real e = (wsl::real(x) + y) * wsl::rational(1, 3) - wsl::real(x) / 7;
static_cast<double>(e);              // l'arrondi correct de toute l'expression
wsl::certified<double>(s);           // l'encadrement le plus serré, pour calculer vite ensuite
s < 1.5_q;                           // wsl::tribool : vrai
s * s == 2;                          // wsl::undecided : l'égalité de deux réels n'est pas décidable
```

- **Indécidables** (théorème de Richardson) : une lecture dont la valeur exacte est le milieu de
  deux `double` (sauf si le graphe est exact : somme ou produit de flottants), une division par un
  réel exactement nul, l'égalité de deux réels égaux. Au plafond de précision (16 384 bits), la
  lecture lève `wsl::undecidable`, la comparaison rend `wsl::undecided`. Une valeur exactement
  nulle se lit +0.
- **Opérations** : `+ − × ÷`, `-x`, `abs`, `sqrt` (un réel négatif : `std::domain_error` à la
  lecture) ; `wsl::less(x, y, bits)` compare à la précision absolue 2⁻ᵇⁱᵗˢ au plus.
- **Fonctions élémentaires** en précision arbitraire : `exp`, `exp2`, `expm1`, `log`, `log2`,
  `log10`, `log1p`, `sin`, `cos`, `tan`, `atan`, `cbrt`, `pow` (x > 0), `hypot` (par ADL, ou
  `ef::exp(x)`), `atan2` ; fonctions spéciales `erf`, `erfc`, `lgamma`, `tgamma` (#125) ;
  constantes `wsl::numbers::pi_v<wsl::real>`, `e`, `ln2`, `sqrt2`, `phi`, `egamma` (γ d'Euler, par
  Brent et McMillan ; `wsl::real::egamma()`). Arithmétique de boules (π par Machin, ln 2 par atanh 1/3, exp par réduction et
  Taylor, log par racines et atanh, sin et cos par réduction par π/2, atan par divisions de
  l'argument) : la lecture d'une fonction d'un double est son arrondi correct, la même que
  `ef::exp(x, wsl::exact)`, et `exp(log(7))` se lit exactement 7.
- **Mélanges** : entiers, `wsl::integer`, `wsl::rational` et constantes (`0.1_q`) se convertissent
  sans perte ; un flottant est refusé (décision 60) : `wsl::real(x)` prend sa valeur exacte.
- **Entre fils** (décision 70) : sûr comme la bibliothèque standard ; nœuds partagés (comptage
  atomique), un cache par niveau de précision sous verrou ; un résultat ne dépend que du graphe et
  du niveau, jamais de l'ordre des lectures.
- **Coût** : un nœud et une allocation par opération, la multiprécision à la lecture. Le type des
  calculs rigoureux, à côté du `double` rapide.

