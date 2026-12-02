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
| `wsl::interval<float>`, `wsl::interval<double>` | `<wsl/numbers/interval>` | ℝ | certifiée |
| `wsl::interval<entier>` | `<wsl/numbers/interval>` | ℤ | exacte |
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

## Intervalles : `wsl::interval<T>`

L'intervalle de l'ensemble ordonné représenté par `T` (décision 74) : [a, b] ⊂ ℝ pour `float`
et `double`, bornes éventuellement infinies, arithmétique **certifiée** (IEEE 1788) ; ⟦a, b⟧ ⊂ ℤ
pour un type entier, arithmétique exacte. Une opération sur des intervalles de flottants rend
l'encadrement le plus serré de tous ses résultats exacts, par les arrondis dirigés de
[`fpa`](../floating_point_arithmetic/README.md), sans toucher au mode du processeur : mêmes bits
partout.

```cpp
wsl::interval<double> I(1, 3), J(2, 5);
I + J;  I * J;  I / J;  sqrt(I);             // [3, 8], [2, 15], [0.2, 1.5], [1, 1.7320508075688774]
wsl::intersection(I, J);                     // [2, 3]
wsl::convex_hull(I, J);                      // [1, 5]
I.lower(); I.upper(); I.midpoint(); I.radius(); I.width(); I.magnitude(); I.mignitude();
I.contains(2.5); I.subset_of(J); I.is_empty(); I.is_entire();
wsl::interval<double>::empty(); wsl::interval<double>::entire();
wsl::numbers::pi_v<wsl::interval<double>>;   // [3.141592653589793, 3.1415926535897936]
wsl::interval<double> T = 0.1_q;             // l'encadrement le plus serré de 1/10
```

- **Comparaisons à trois valeurs** (décision 64) : `I < J` rend un `wsl::tribool`, vrai si
  I est entièrement sous J, faux si J est sous I, `wsl::undecided` s'ils se chevauchent ;
  `if (I < J)` lève `wsl::undecidable` sur l'indécis. Connecteurs de Kleene : `&&`, `||`, `!`.
- **Division par un intervalle qui contient 0** (IEEE 1788) : l'enveloppe convexe des quotients
  ([1, 2] / [0, 4] = [0,25, +∞) ; [1, 2] / [−1, 1] = ℝ ; [1, 2] / [0, 0] = ∅). `sqrt` coupe au
  domaine : √[−1, 4] = [0, 2].
- **L'intervalle vide** est un intervalle (l'intersection de deux disjoints) ; construire
  `wsl::interval(3, 1)` est une erreur (`std::domain_error`), comme un point infini.
- **Mélanges** : un entier, une constante (`0.1_q`, `pi`) se mêlent à un intervalle ; un `double`
  est refusé (décision 60) : `wsl::interval(x)` pour le point x.
- **La dépendance n'est pas suivie** : I − I vaut [−2, 2] pour I = [1, 3], et non 0 ; `wsl::real`
  (à venir) n'aura pas cette limite.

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
s.enclosure(200);                    // wsl::interval<wsl::rational> de largeur ≤ 2⁻²⁰⁰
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
  `ef::exp(x)`) ; constantes `wsl::numbers::pi_v<wsl::real>`, `e`, `ln2`, `sqrt2`, `phi`… (pas encore
  γ d'Euler). Arithmétique de boules (π par Machin, ln 2 par atanh 1/3, exp par réduction et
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

