# wsl::mdarray : tableaux multidimensionnels

Chantier ouvert le 2026-11-24, préalable aux objets mathématiques (design/algebra.md), qui
s'en serviront pour stocker des composantes. La bibliothèque est une infrastructure
générale, indépendante de ces objets : elle sert aussi bien des images, des grilles ou des
plateaux de jeu. `array2d` en deviendra un alias de rang 2.

Livraison par lots (en-têtes séparés, une seule cible), ordonnés selon le but : une syntaxe
simple et lisible, et des opérations vectorisées (réordonnés le 2026-11-24) :

1. étendues (I2), tableau et vue, axes (§5), expressions (Einstein, diffusion, scalaires),
   calcul en boucles vectorisables : `c[i, k] = a[i, j] * b[j, k]`, `y[i] = 2 * x[i] + 1` ;
   positions et déplacements (§4) ;
2. vues de découpage et de décalage, parcours (I3) ;
3. exécution parallèle et GPU (I8).

État des décisions : ✅ validée ; ◻︎ proposée, en attente de validation.

## 1. Objet

| Objet | En mathématiques | Type |
|---|---|---|
| indice entier | une position i ∈ {0, …, n − 1} d'une dimension | `std::size_t` (le type d'indice des étendues) |
| position | un point p ∈ ℕᴺ de l'espace affine ℤᴺ | `wsl::mdposition<N>` |
| déplacement | un vecteur d ∈ ℤᴺ (ℤ-module), différence de deux positions | `wsl::mddisplacement<N>` |
| ensemble d'indices | I = [0, n₁) × ⋯ × [0, n_N), décrit par ses étendues | `wsl::extents`, `wsl::dextents` (I2) |
| axe | un nom pour toutes les positions d'une dimension | `wsl::mdaxis` |
| vue, conteneur | un tableau de composantes indexé par I | `wsl::mdspan`, `wsl::mdarray` |

Hors du périmètre :

- **multi-indices de l'analyse** (∂^α, x^α, Taylor, |α|, α!, binomiaux) : objet différent,
  le monoïde (ℕᴺ, +), dans une bibliothèque à part, `wsl::mdindex` (pan 3 de
  design/algebra.md), avec le devenir de `graded` ;
- **structures algébriques** (`wsl::algebraic`, design/algebra.md) : voir V6 ;
- **variance** des emplacements d'un tenseur (bibliothèque des tenseurs : un tenseur de
  type (1, 1) est un élément de V ⊗ V* ; les axes restent neutres).

## 2. Décisions validées

| # | Décision |
|---|---|
| ✅ V1 | **Modèle affine**, celui de `std::chrono` : `mdposition<N>` est une **position** dans un tableau (un point, comme `time_point`), `mddisplacement<N>` un **déplacement** (un vecteur de ℤᴺ, comme `duration`). Position − position = déplacement ; position ± déplacement = position. On n'ajoute, ne multiplie ni ne divise des positions, comme on ne le fait pas de dates. `mdposition` ne sert **qu'aux positions** : les multi-indices de l'analyse sont un autre type (`wsl::mdindex`, plus tard). |
| ✅ V2 | **Un axe désigne toutes les positions d'une dimension** (et non une variable qui les parcourt). Dans des crochets, il étiquette une dimension ; comme valeur, il vaut ses positions (`1.0 / (i + j + 1)`, L12). Aucune arithmétique ne produit un axe : `u[i + 1]` est refusé (`i + 1` est une valeur) ; décalages et découpages se font sur les tableaux (vues, §6). Précisé le 2026-11-25. |
| ✅ V3 | **Sommes : le membre de gauche décide** (convention du mode explicite de `numpy.einsum`, choisie le 2026-11-25 après comparaison avec Einstein, voir §5bis). Un axe présent à gauche n'est jamais sommé : c'est un axe de la boucle, élément par élément à travers toutes les opérations, quel que soit le nombre de ses occurrences. Un axe absent à gauche est sommé sur la plus petite sous-expression qui contient toutes ses occurrences. Un scalaire a un membre de gauche sans axe (`double s = …`, `if (…)`, `f(…)`). Raison décisive : les calculs par point d'un champ (`n2[p] = g[p, i, j] * v[p, i] * v[p, j]`), impossibles avec Einstein. |
| ✅ V4 | **Diffusion** : un axe de gauche absent à droite se diffuse (`y[i] = 1`, `c[i, j] = a[i]`, `m[i, 0] = 0`, `c[i, j] = a[i] + b[j]` ; un tableau n'a pas de base) ; un axe répété à gauche désigne la diagonale (`A[i, i] = 1`). Refusée dans la future bibliothèque des tenseurs, qui aura sa propre règle (variances). Garde-fous : (1) un axe absent à gauche apparaît au moins deux fois à droite (chaque position d'un crochet compte, `position` et `kronecker` aussi), sinon `sum(j)(…)` : rattrape l'oubli d'axe (`c[i] = a[i, j]`) et l'ambiguïté de `exp(a[i, j])` ; (2) un axe sommé n'a pas à la fois au moins deux occurrences dans un argument de fonction et d'autres ailleurs (`sqrt(x[j] * x[j]) + y[j] * y[j]` refusé ; `exp(a[i, j]) * b[j]` et `huber(p[i], t[i])` acceptés : Σ) ; (3) un axe lié par `sum(j)(…)` n'apparaît ni à gauche ni hors de cette somme. |
| ✅ V5 | **Nommage par préfixe**, comme la norme : `wsl::mdposition`, `wsl::mddisplacement`, `wsl::mdaxis`, `wsl::mdspan`, `wsl::mdarray` ; sans préfixe ce que la norme ne préfixe pas (`wsl::extents`, `wsl::layout_right`…). **Types préfixés, fonctions surchargées** : `wsl::sum`, `wsl::kronecker`, `wsl::position`… Le nom `mdindex` est réservé aux multi-indices de l'analyse. Noms des positions et déplacements : `mdposition` et `mddisplacement` (2026-11-25, d'abord `mdsize` et `mddiff` : une forme est une taille, pas une position ; mots entiers comme `time_point` et `duration`). **Espaces de noms** (2026-11-25) : tout dans `wsl` ; toute fonction publique est contrainte à nos types (pas de modèle non contraint dans `wsl`), et se trouve par ADL (`wrap(p, d, E)`, `sum(j)(…)`) ; les fonctions sur des entiers ordinaires (`div_euclid`, `rem_euclid`) sont de l'arithmétique générale, dans `wsl` ; internes dans `wsl::detail::mdarray` ; axes prédéfinis dans `wsl::axes`. |
| ✅ V6 | **Indépendance de `wsl::algebraic`** : mdarray ne dépend d'aucune bibliothèque mathématique ; ses exigences sur les éléments sont syntaxiques, comme dans la norme (`+`, `*`…). La déclaration des structures (`mddisplacement` est un ℤ-module, `mdposition` un espace affine) viendra plus tard dans un en-tête de liaison, cible qui dépend des deux ; ni l'une ni l'autre ne dépend de l'autre. |
| ✅ V7 | **`array2d` devient un alias** de tableau de rang 2. |
| ✅ V8 | **Deux mondes**. Tableaux entiers : `a + b`, `a * b`, `exp(a)`, `hypot(x, y)`, `2 * a + 1` terme à terme, opérandes de même forme (erreur de compilation entre étendues fixes, précondition sinon), scalaires diffusés, aucune autre diffusion ; paresseux et temporaires seulement (L2) ; indexables (`hypot(x, y)[i]` est un facteur ordinaire) et constructibles (`mdarray c = a * b + 1;`). Axes : V3, V4. |
| ✅ V9 | **Affectations** : `=` parcourt les axes de gauche ; `*=`, `/=`, `+=`, `−=` sont de vrais raccourcis de la forme développée (`y[i, j] *= w[i]` vaut `y[i, j] = y[i, j] * w[i]` : i est à gauche, jamais sommé). **Scalaires** : une expression dont les sommes implicites dépendent du membre de gauche se range dans un type explicite (`double s = x[i] * x[i];`) ou passe par `wsl::value(…)` ; raison : l'expression est construite avant que C++ ne voie la cible, et seule la conversion en nombre dit « membre de gauche sans axe » (`auto` garderait l'expression, refusée par L2). Les réductions explicites entièrement liées (`sum(i)(…)`, `count(i)(…)`, `all(i)(…)`, `any(i)(…)`) et les réductions de tableaux entiers sont calculées immédiatement (`auto` permis), sans détection de la réutilisation de leur axe dans l'instruction (`y[i] = count(i)(…) * x[i]` passe : déconseillé, documenté). Précisé le 2026-11-25. |

## 3. Principes

| # | Principe | État |
|---|---|---|
| P1 | Des opérateurs seulement pour les opérations du modèle (V1) : `p − q`, `p ± d` ; sur les déplacements `d ± e`, `−d`, et `*`, `/`, `%` par un entier, avec la sémantique des entiers de C++ (troncature vers zéro, comme `chrono::duration`) ; `==` et `<=>`. Le reste prend une fonction nommée | ✅ |
| P2 | Ce qui est absurde est refusé à la compilation (rangs différents, déplacement pris pour une position, garde-fous de V4, étendues fixes incompatibles). Le rang est toujours connu à la compilation, comme dans `std::mdspan`. Un refus est l'absence de l'opération, avec un `static_assert` explicite là où le message du compilateur serait obscur | ✅ |
| P3 | Ce qui est valide sous condition est une précondition : aucune vérification en Release, une assertion (arrêt avec message) quand `NDEBUG` n'est pas défini, forçable par `WSL_ASSERTIONS` (`0` ou `1`) ; toujours vérifiée en évaluation constante (erreur de compilation). Seuls `at()` (`std::out_of_range`, décision 3c de design/interfaces.md) et `contains()` vérifient toujours. Complète 3c : celle-ci couvre les erreurs toujours détectées (construction, `at()`), P3 les conditions des opérations rapides | ✅ |
| P4 | Dans mdarray, la norme d'abord : ses noms, ses ordres, ses types, ses conventions (indices à partir de 0, intervalles [a, b), `rank()` comme `mdspan`, `layout_right` par défaut) ; puis C++26 et les propositions autour de `mdspan` (`submdspan`, P1673, P1684) ; puis une pratique établie, citée dans la décision qui l'emprunte. Les conventions mathématiques appartiennent aux bibliothèques mathématiques (design/algebra.md, A1) | ✅ |
| P5 | Un axe n'a pas de valeur, seulement une identité (son type) : le compilateur connaît toute la structure d'une expression | ✅ (V2) |
| P6 | Le domaine d'un calcul est l'axe entier ; pour une partie, on découpe les tableaux | ✅ (V2) |

## 4. Positions et déplacements

Toutes les décisions sont validées (2026-11-25). Écrits au lot 1 (petits, autonomes) ; leur maintien est réexaminé avant la première version
publiée qui les contient (les retirer ensuite serait une rupture).

Exemples : `wsl::mdposition<2> p{2, 1}, q{1, 3};`, `wsl::mddisplacement<2> d{0, 1}, e{-3, 0};`, un
ensemble d'indices E de forme (4, 5).

**Types et construction**

| # | Cas | Décision | État |
|---|---|---|---|
| D1 | type des composantes | `mdposition<N, IndexType = std::size_t>` (tout entier, comme `std::extents` ; signé : composantes ≥ 0 en précondition), `mddisplacement<N, DiffType = std::ptrdiff_t>` (signé) ; `p - q` donne `mddisplacement<N, make_signed_t<IndexType>>`. Rang d'abord : il est toujours donné, le type rarement. Alias `mdposition_for<E>` pour des étendues E (I2) | ✅ |
| D2 | nombre de composantes | exactement N (`mdposition<2>{2}` refusé) ; `mdposition<N>{}` est l'origine, `mddisplacement<N>{}` le déplacement nul ; pas d'agrégat : constructeurs, comme `std::extents` | ✅ |
| D3 | `mdposition<2>{-1, 0}` | constructeurs acceptant tout type entier, comme `std::extents` ; précondition : composante d'un `mdposition` positive et représentable dans `IndexType`, d'un `mddisplacement` représentable dans `DiffType` (P3) | ✅ |
| D4 | construction, décomposition, accès | déduction (`mdposition{2, 1}` → `mdposition<2>` en `size_t`, `mddisplacement{0, -1}` → `mddisplacement<2>` en `ptrdiff_t`), rang 0, depuis `std::array<I, N>` et `std::span<I, N>` (implicites), depuis `std::span<I>` (explicite, précondition `size() == N`) ; décomposition par le protocole des tuples ; composantes en lecture seule (`p[k]`), `rank()` statique ; `to_array()` vers `std::array<IndexType, N>` | ✅ |
| D5 | rangs différents | refusés à la compilation dans toutes les opérations et conversions (P2) ; étendue dynamique de taille différente : précondition (D4) ; assemblage par `concat` (D24) | ✅ |
| D6 | position ↔ déplacement | aucune conversion : `p - mdposition<2>{}` (déplacement depuis l'origine, comme `time_since_epoch()`), `mdposition<2>{} + d` (précondition : composantes ≥ 0) | ✅ (V1) |

**Opérations**

| # | Cas | Résultat | Décision | État |
|---|---|---|---|---|
| D7 | `p - q` | `mddisplacement` | ✓ toujours défini | ✅ (P1) |
| D8 | `p ± d`, `d + p`, `+=`, `-=` | `mdposition` | ✓ précondition : résultat ≥ 0 | ✅ (P1) |
| D9 | `d ± e`, `-d`, `+=`, `-=` | `mddisplacement` | ✓ | ✅ (P1) |
| D10 | `k * d`, `d * k`, `d / k`, `d % k`, `*=`, `/=`, `%=` | `mddisplacement` | ✓ troncature vers zéro ; k ≠ 0 : précondition | ✅ (P1) |
| D11 | `p + q`, `-p`, `k * p`, `p / k`, `p % k` | — | ✗ | ✅ (V1) |
| D12 | `p + 1`, `d + 1`, `d * e` | — | refusés (P1) ; `mddisplacement<N>::filled(k)`, `mdposition<N>::filled(k)` : toutes les composantes à k (`p + mddisplacement<2>::filled(1)`) ; nom du vocabulaire de la norme (`fill`) | ✅ |
| D13 | `++p`, `--p`, `++d` | — | refusés : la position suivante dépend d'un ensemble d'indices ; parcours (I3), où une éventuelle `next(p, E)` sera décidée | ✅ |
| D14 | dépassement du type des composantes (`p + d`, `p - q`, `d + e`, `k * d`) | — | précondition (P3) ; variantes saturées éventuelles en fonctions nommées (I6) | ✅ |
| D15 | division euclidienne | `mddisplacement` | `div_euclid(d, k)`, `rem_euclid(d, k)` (noms de Rust), composante par composante, reste dans {0, …, k − 1}, précondition k > 0 ; aussi pour les entiers (`wrap`) | ✅ |

**Comparaisons**

| # | Cas | Décision | État |
|---|---|---|---|
| D16 | `==`, `!=` | ✓ entre positions, entre déplacements ; ✗ entre une position et un déplacement | ✅ (V1) |
| D17 | `<`, `<=`, `<=>` | ordre lexicographique total (`std::strong_ordering`), comme `std::array` : ordre du parcours en ligne majeure, algorithmes et conteneurs ordonnés standard ; appartenance au tableau : `E.contains(p)`, pas `p < shape` | ✅ |
| D18 | q ≤ p composante par composante | `all_less(q, p)`, `all_less_equal(q, p)` (ordre partiel), `mdposition` et `mddisplacement` de même rang ; boîte [lo, hi) : I2 | ✅ |

**Ensembles d'indices et bords**

| # | Cas | Décision | État |
|---|---|---|---|
| D19 | `E.contains(p)` | `E.contains(p)`, `E.contains(i, j, …)` (un entier négatif est hors de E), `E.contains(p, d)` (p + d ∈ E sans former p + d) ; toujours vérifié ; aussi `m.contains(…)` sur les tableaux et les vues | ✅ |
| D20 | `m[p]` hors de E | précondition (P3) ; `m.at(p)`, `m.at(i, j)` : toujours vérifié, `std::out_of_range` (3c), message en français ; mêmes formes de positions que `m[…]`, sans axes | ✅ |
| D21 | `m[d]` | ✗ | ✅ (V1) |
| D22 | `wrap(p, d, E)`, `wrap(p, E)` | ✓ position ramenée dans E par `rem_euclid` composante par composante (bord périodique, tore) ; précondition : étendues non nulles ; nom du mode de bord de NumPy ; périodicité sur certaines dimensions : lot 2, avec les vues | ✅ |
| D23 | `clamp(p, d, E)`, `clamp(p, E)` | ✓ position ramenée au bord le plus proche, composantes bornées à [0, nₖ − 1] (bord recopié) ; précondition : étendues non nulles ; pas de conflit avec `std::clamp` ; autres modes (miroir…) : lot 2, avec les vues | ✅ |

**Divers**

| # | Cas | Décision | État |
|---|---|---|---|
| D24 | `concat(p, q, …)` | ✓ `mdposition<N + M + …>`, de même pour `mddisplacement` ; position et déplacement mêlés : refusés ; inverse : `p.first<K>()`, `p.last<K>()`, comme `std::span` | ✅ |
| D25 | `mddisplacement<N>::unit(k)` | ✓ vecteur de base eₖ ; précondition k < N ; pas de `mdposition::unit` ; voisinages (von Neumann, Moore) : lot 2 | ✅ |
| D26 | normes | ✓ `norm1(d)`, `norm_inf(d)`, `norm2_squared(d)`, de type `DiffType` (dépassement : précondition) ; pas de norme d'une position (`norm1(p - q)`) | ✅ |
| D27 | `std::hash`, `std::format`, `<<` | ✓ affichage `(2, 1)`, options appliquées à chaque composante, `<<` par `std::format`, pour `mdposition` et `mddisplacement` ; pas de lecture pour l'instant | ✅ |
| D28 | types de composantes différents | `p ± d` garde le type de p ; `p - q`, `d ± e` : type commun (signé pour `mddisplacement`) ; comparaisons sur les valeurs mathématiques ; conversions implicites sans perte, explicites sinon (précondition), comme `std::extents` | ✅ |

**Implémentation (étape 1, 2026-11-25)** : `include/wsl/mdarray/position.hpp`,
`integer.hpp`, `detail/precondition.hpp` ; test `tests/test_mdarray_position.cpp`. Choix
d'implémentation, publics, à revoir : constructeur à N composantes `explicit` en rang 1
(sinon `mdposition<1>` se convertirait d'un entier, et `p + 1` passerait, contre D12) ;
alias `index_type`, `difference_type`, `value_type`, `displacement_type` ; `get<K>` pour la
décomposition. Dépassements détectés par `__builtin_*_overflow` (GCC, Clang, comme
wsl::special). Le contexte des préconditions passe par
`wsl::detail::mdarray::precondition` (message en français, `std::abort`) ; les tests en
évaluation constante utilisent un concept `constant<F>`, faux quand `F()` viole une
précondition.

## 5. Axes

| # | Écriture | Décision |
|---|---|---|
| L1 | `auto i = wsl::axis();`, `auto mu = wsl::axis<"mu">();`, `auto [mu, nu] = wsl::axis<"mu", "nu">();`, `auto [i, j] = wsl::axis<2>();` | ✅ Un axe est un objet de type `wsl::mdaxis<Id>`, non copiable, dont l'identité est le type ; chaque appel de `wsl::axis` crée des axes distincts (lambda en argument par défaut d'un modèle de fonction). Refusés : étiquettes en double, groupe vide, mélange nombre et étiquettes, déclaration groupée (`auto i = axis(), j = axis();`, règle de `auto`), copie (`auto j = i;`). `wsl::axes` fournit des axes prédéfinis étiquetés (`i, j, k…`). Au niveau d'un espace de noms dans un en-tête : étiquette de type explicite (`inline constexpr wsl::mdaxis<tag> i;`), le lambda n'y étant fiable sur aucun compilateur. Les opérations prennent les axes par référence. Avec Clang 18, une décomposition non `static` ne sert pas directement dans un `static_assert` (P2280). Mesures (2026-11-24, Apple Clang, GCC 14, Clang 18) : `source_location` en argument de modèle donne la ligne du modèle ; `mdaxis i;` par guide de déduction échoue dans les modèles avec Clang ; `mdaxis<> a, b;` fusionne les axes ; réflexion absente (GCC 16 seulement, sans auto-nommage) |
| L2 | `m[1, 2]` contre `m[i, j]` | ✅ entiers : l'élément (référence, comme `mdspan`) ; axes : une expression paresseuse, **utilisable seulement comme temporaire** (opérations sur `Expr&&`) : calculée à l'affectation (`c[i, k] = …`) en une boucle fusionnée ; une expression nommée (`auto e = …; y[i] = e;`) est refusée, avec un message clair ; `std::move` reste une échappatoire explicite ; on nomme une sous-expression par un lambda ou une fonction. Un résultat scalaire se range dans un type explicite (V9). Raisons : pas de référence pendante (les temporaires vivent jusqu'à la fin de l'instruction), pas de surprise si un tableau change entre création et calcul, pas de calcul caché répété. Vérifié sur Apple Clang, GCC 14, Clang 18 (2026-11-24) |
| L3 | `m[1, j]`, `m[i, k]` (k entier, constant ou variable) | ✅ une ligne, une colonne, et en rang N toute section par des positions fixées ; une expression au sens de L2 (temporaire seulement), en lecture comme en affectation (`m[1, j] = v[j]`). Entiers : ceux qu'accepte `mdspan` ; hors du tableau : précondition (P3). Une section qu'on garde est une vue (lot 2) |
| L4 | `m[p]` | ✅ p : `mdposition`, `std::array` ou `std::span` de rang `m.rank()` (comme `mdspan` : compatibilité, positions venues d'ailleurs) : l'élément, comme `m[1, 2]` ; nécessaire au code générique en rang. Position partielle mêlée d'axes (`m[q, j]`) et rang différent : refusés (ajout possible plus tard) |
| L5 | longueur d'un axe | ✅ celle de chaque dimension qu'il étiquette dans l'instruction, membre de gauche compris ; toutes coïncident (axes sommés compris : `a[i, j] * b[j, k]` exige `a.extent(1) == b.extent(0)`) : erreur de compilation entre étendues fixes, précondition (vérifiée une fois par instruction) sinon ; une étendue fixe donne la longueur à une dynamique. Un axe qui n'étiquette aucune dimension d'un tableau est refusé (`double s = i * i;` : longueur inconnue) |
| L6 | `u[i + 1]`, `u[2 * i]`, `b[k - j]`… | ✗ ✅ aucune arithmétique sur un axe (V2) |
| L7 | axe absent à gauche | ✅ sommé sur la plus petite sous-expression qui contient ses occurrences (V3) |
| L8 | `wsl::sum(j)(a[i, j])` | ✅ somme explicite, nécessaire quand l'axe n'apparaît qu'une fois (`r[i] = sum(j)(a[i, j])`, `exp(x[i]) / sum(j)(exp(x[j]))`) ; forme des réductions le long d'axes (I6) |
| L9 | diagonale, produit de Hadamard | ✅ `d[i] = A[i, i]`, `A[i, i] = 1` (V3, V4) ; Hadamard : `a * b` (V8) |
| L10 | `c[i, j] = a[i] + b[j]` | ✅ diffusion (V4) |
| L11 | axe multiple (`r[I] = a[I, j]`) | ✅ reporté jusqu'à un besoin réel (précédent : l'ellipse `...` d'`einsum`) ; le calcul élément par élément de tout rang est couvert par V8 ; ajout possible sans rupture |
| L12 | `h[i, j] = 1.0 / (i + j + 1)`, `x[i] = x0 + h * i`, `double m = i * p[i]` | ✅ un axe comme valeur : ses positions 0, …, n − 1, de type signé (`make_signed_t<index_type>`, pour que `i - j` soit juste) ; `wsl::position<T>(i)` pour un autre type ; une occurrence au sens de V4 ; longueur donnée par les tableaux (L5) ; `-i` permis, `+i` refusé. Comparaisons d'axes (masques, `where(i >= j, a[i, j], 0)`) : I10 |
| L13 | `wsl::kronecker(i, j)` | ✅ δᵢⱼ, valeurs 0 ou 1 de type `int` (`kronecker<T>(i, j)` pour un autre type) ; une occurrence de i et de j au sens de V4 ; équivalent lisible de `(i == j)` ; nom sans équivoque (`delta` : Dirac, différences finies) |
| L14 | `2 * m[i, j]`, `m[i, j] + 1` | ✅ un scalaire se diffuse |

## 5bis. Convention des sommes : exemples et comparaison

| Calcul | Écriture |
|---|---|
| produit matriciel, application affine | `c[i, k] = a[i, j] * b[j, k];` `y[i] = A[i, j] * x[j] + b[i];` |
| norme, trace, forme bilinéaire | `double n = sqrt(x[i] * x[i]);` `double t = A[i, i];` `double s = x[p] * A[p, q] * y[q];` |
| diagonale, lignes multipliées, normes de lignes | `d[i] = A[i, i];` `y[i, j] = d[i] * A[i, j];` `n[i] = sqrt(A[i, j] * A[i, j]);` |
| champ, en chaque point p | `n2[p] = g[p, i, j] * v[p, i] * v[p, j];` `a[p, i] = u[p, j] * du[p, i, j];` |
| matrice de masse, Hooke | `M[i, j] = w[q] * phi[i, q] * phi[j, q];` `s[i, j] = lambda * e[k, k] * kronecker(i, j) + 2 * mu * e[i, j];` |
| softmax, distances, perte | `y[i] = exp(x[i]) / sum(j)(exp(x[j]));` `D[i, j] = hypot(x[i] - x[j], y[i] - y[j]);` `double L = huber(p[i], t[i]);` |
| élément par élément | `y = x * x;` `r = hypot(x, y);` `y = x / sqrt(x * x);` |

Conventions écartées (2026-11-24 et 25) : Einstein (un axe répété est sommé ; étendue aux
quotients et fonctions, avec axes ponctuels, `keep`, marques `+i`, axes libres et muets
déclarés) : sens local et fidélité aux livres, mais calculs par point d'un champ impossibles
avec des axes ; membre de gauche décide sans garde-fou : oubli d'axe sommé en silence,
ambiguïté de `exp(a[i, j])` ; sommes toujours explicites (Halide) : lourd. Coût accepté : le
sens d'une sous-expression dépend du membre de gauche de son instruction ; `+i`, `-i` restent
réservés aux tenseurs (variances).

## 6. Stockage, vues, calcul (à concevoir : stockage et calcul au lot 1, vues au lot 2)

- **Infrastructure** (✅ A5, validée le 2026-11-25) : `wsl::extents`, `wsl::dextents`,
  `layout_right`, `layout_left`, `layout_stride`, `wsl::mdspan`, aux noms et à la sémantique
  de `<mdspan>`, dont ils ne s'écartent que par des **ajouts** (axes, `mdposition`, `contains`,
  `at`, `concat`… ; ajouts de C++26 repris sous leur nom) : tout code valide avec
  `std::mdspan` garde le même sens. Conversions avec `std::mdspan` là où il existe
  (`__cpp_lib_mdspan`). Raisons : `std::mdspan` manque à GCC 14 et à Clang 18 avec
  libstdc++ ; surtout, `m[i, j]` avec des axes exige notre propre vue (on n'ajoute pas de
  surcharge à un type de la norme) ; pas de dépendance externe (Kokkos).
- **Implémentation (étape 2, 2026-11-25)** : `include/wsl/mdarray/extents.hpp`,
  `layout.hpp`, `mdspan.hpp` ; test `tests/test_mdarray_mdspan.cpp`, qui compare à
  `std::mdspan` (libc++) les traits de constructibilité et de conversion, et les places en
  mémoire, tailles, pas et exhaustivité des trois dispositions. Choix publics, à revoir :
  `wsl::dynamic_extent` est `std::dynamic_extent` ; conversions implicites dans les deux
  sens avec `std::mdspan` (même disposition, ou vers `std::layout_stride`), accesseur par
  défaut seulement ; `at` et `contains` acceptent entiers, `std::array`, `std::span` et
  `mdposition` ; `contains` est aussi membre de `mdspan`.
- **Implémentation (étape 3, 2026-11-25)** : `include/wsl/mdarray/container.hpp`,
  `detail/iterate.hpp` ; test `tests/test_mdarray_container.cpp`. Choix publics, à revoir :
  littéral imbriqué en rang ≥ 2 seulement (en rang 1, `{3}` serait ambigu : une étendue ou
  un élément, le piège de `std::vector{3}`) ; copie depuis une vue implicite quand les
  étendues le permettent (P1684) ; `operator==` n'est pas encore défini (il sera élément par
  élément, avec les expressions, étape 5) ; `all`, `any`, `count` viendront aussi avec les
  masques. Les tests `tests/test_mdarray_*.cpp` sont trouvés par CMake sans le modifier.
- **Implémentation (étape 4, 2026-11-25)** : `include/wsl/mdarray/axis.hpp` ; tests
  `tests/test_mdarray_axis.cpp` et, pour les refus à la compilation,
  `tests/compile_fail/mdarray/axis.cpp` : chaque cas `#if CASE == n` doit échouer avec le
  texte de sa ligne `// ERREUR n : …` (`cmake/check_compile_fails.cmake`, test
  `compile_fail_mdarray_axis` ; le fichier sans CASE doit compiler). Choix publics, à
  revoir : `mdaxis<Id>::name()` et `name_of(axe)` rendent l'étiquette (vide sans étiquette) ;
  un axe n'est ni copiable ni déplaçable ; étiquettes prédéfinies dans `wsl::axes::tags`.
  Le message du mélange nombre et étiquettes reste celui du compilateur (« no matching
  function »).
- **Implémentation (étape 5a, 2026-11-25)** : `include/wsl/mdarray/expression.hpp`,
  `detail/expression_base.hpp`, `detail/reduce.hpp` ; tests
  `tests/test_mdarray_expression_array.cpp` et `tests/compile_fail/mdarray/expression_array.cpp`.
  Choix, à revoir : **un `mdspan` ne reçoit pas `v = expr`** (dans la norme, `v = w`
  réassocie la vue : la même écriture aurait deux sens ; une vue s'écrit par les axes,
  `v[i, j] = …`, étape 5b) ; `mdarray` reçoit `y = expr` et `y += x` ; rangs ou étendues
  fixes différents : erreur de compilation avec message (et non absence de l'opérateur) ;
  les fonctions de `<cmath>` ne sont pas `constexpr` en C++23 (C++26 seulement) : pas de
  calcul à la compilation avec elles en mode rapide (le mode reproductible, étape 6, passera
  par `wsl::special`, `constexpr`) ; aliasing en évaluation constante : toujours un
  temporaire (pas d'ordre entre pointeurs) ; `argmin`/`argmax` : un NaN l'emporte (comme
  NumPy). Performance à reprendre : les réductions recalculent la position de chaque
  élément (division), et l'évaluation ne vectorise pas encore explicitement.
- **Implémentation (étape 5b, 2026-11-25)** : `include/wsl/mdarray/indexed.hpp`,
  `detail/typelist.hpp`, `detail/function_list.hpp` ; tests
  `tests/test_mdarray_expression_axes.cpp` (chaque exemple du §5bis comparé à une boucle) et
  `tests/compile_fail/mdarray/axes.cpp` (14 refus). Mécanique : chaque nœud porte la liste
  de ses occurrences d'axes ; à l'affectation, le contexte connaît les axes de gauche, les
  axes sommés et le foyer de chaque somme (nœud qui contient toutes les occurrences, sans
  qu'aucun enfant les contienne toutes) ; les garde-fous sont des `static_assert`, le (3)
  avant le (1) (message le plus précis). Choix, à revoir : un axe comme valeur est un
  `std::ptrdiff_t` (l'axe ne connaît pas encore le type d'indice des tableaux ;
  `position<T>(i)` pour un autre type) ; une valeur écrite prend le type des éléments de la
  cible ; `min`, `max`, `argmin`, `argmax` le long d'un seul axe, `argmax(j)(…)` rend un
  `std::ptrdiff_t` ; une cible `m[i, j]` nommée est refusée ; `mdarray<bool>` utilise un
  tampon contigu (`std::vector<bool>` n'a pas de pointeur sur ses éléments). Performance à
  reprendre : l'évaluation passe par un environnement de positions (pas de boucles
  emboîtées ni de vectorisation explicite) ; l'ordre des boucles suit la première apparition
  des axes à gauche, pas encore le stockage.
- **Implémentation (étape 6, 2026-11-25)** : `include/wsl/mdarray/mode.hpp` ; tests
  `tests/test_mdarray_modes.cpp` (empreinte 0xf33b15d552bca1bc du mode reproductible,
  mesurée identique avec Apple Clang, GCC 14 et Clang 18, de -O0 à -O3, avec ou sans
  `-march=x86-64-v3 -ffp-contract=fast` ; seul `-ffast-math`, qui autorise la
  réassociation, la change, comme pour wsl::special), `tests/test_mdarray_modes_default.cpp`
  (mode par défaut reproductible), `tests/compile_fail/mdarray/modes.cpp`. Mécanique :
  `wsl::portable(e)` réécrit l'arbre, chaque opération devient `moded_op<mode, op>` ; en
  mode reproductible, le produit passe par `wsl::special::detail::fmul` et les fonctions par
  `wsl::special` ; une opération déjà dans un mode le garde (`wsl::deterministic` dans une
  instruction reproductible) ; le mode par défaut s'applique aux affectations, conversions en
  scalaire et réductions. Choix, à revoir : les opérations exactes (abs, floor, fmod, fmin,
  copysign…) et les fonctions de l'utilisateur gardent leur forme ; l'accès à un élément
  d'une expression, `(a + b)[1, 2]`, ne prend pas le mode par défaut. La barrière est
  scalaire (l'évaluation n'est pas encore vectorisée : à reprendre avec la performance, par
  des barrières sur des vecteurs, I9).
- **Performance (2026-11-25)** : `tools/mdarray/benchmark.sh` (un programme par noyau),
  rapport au temps d'une boucle écrite à la main, Apple Clang -O3 -march=native :

  | Noyau | Avant | 1ʳᵉ passe | Pas fixe |
  |---|---|---|---|
  | A∘B + 1 (tableaux entiers) | 1,0 | 1,0 | 1,0 |
  | somme d'un tableau | 3,5 | 0,4 (somme par paires vectorisée) | 0,3 |
  | produit scalaire (axes) | 2,5 | 1,0 | 0,4 |
  | matrice × vecteur (axes) | 2,8 | 1,0 | 0,4 |
  | axpy (axes) | 4,6 | 1,4 | 1,0 (itérations indépendantes, voir plus bas) |
  | axpy (tableaux entiers) | 1,4 | 1,6 | 1,0 (idem) |
  | produit matriciel (axes) | 3,2 | 1,9 | 0,2 (voies, voir plus bas) |
  | champ gₚᵢⱼ vₚᵢ vₚⱼ (axes) | 3,1 | 2,3 | 0,8 (composantes de longueur 3 statique ; boucle scalaire, voir plus bas) |

  Les boucles à la main somment dans l'ordre (une addition attend la précédente) ; nos 8
  accumulateurs (I9) n'attendent pas, d'où des rapports sous 1.

  Moyens : accès direct au stockage (k-ième valeur lexicographique = k-ième du stockage, en
  ligne majeure) ; compteur à roues pour les positions des axes (incrément, division
  seulement aux sauts de la somme par paires) ; `+`, `−`, `×` propres, marqués
  `#pragma clang fp contract(fast)` en mode rapide (sans effet mesurable ici). Cause de
  l'écart d'axpy (`y = a * x + y`) : la boucle est vectorisée (fma), mais le compilateur ne
  sait pas que l'opérande `y` et la destination sont le même pointeur ; il insère un test de
  chevauchement, qui échoue : une boucle écrite à la main dont on cache cette égalité tombe
  à la même vitesse (0,84 contre 0,88 ns/élément, 0,62 sinon). Le calcul par tranches dans
  un tampon local n'y change rien (essayé, retiré). Reste : voir « Grandes matrices ».
- **Accès à pas fixe (monde des axes, 2026-11-25)** : à chaque terme d'une somme, la position
  de l'axe était écrite dans l'environnement puis relue par chaque feuille, ce qui empêchait
  la vectorisation. Une instruction dont le membre de droite ne lit que des vues à pas
  (layout_right, layout_left, layout_stride ; accesseur par défaut), des scalaires, des axes
  et des δ est désormais compilée en un plan, construit une fois par instruction : chaque
  feuille garde son pointeur, son décalage et ses pas le long des axes de l'instruction, et
  lit p[o + Σ posᵣ · pasᵣ]. Une somme imbriquée (foyer intérieur, V3) décale à son entrée
  les feuilles de son corps de la contribution des axes extérieurs, puis le parcourt. Hors
  de ces cas (expression indicée `(a + b)[i]`, réduction explicite dans le membre de droite,
  accesseur particulier), l'évaluation générale reste, et le plan s'applique encore aux
  sommes qu'elle contient quand leur sous-arbre s'y prête. Mêmes éléments, mêmes
  opérations, même ordre : mêmes bits (empreinte du mode reproductible inchangée ; les
  tests comparent les deux voies bit à bit). Choix d'implémentation : le pas de la dimension
  contiguë (dernière en layout_right, première en layout_left, si l'axe n'y paraît qu'une
  fois) est connu égal à 1 à la compilation, et les longueurs statiques des feuilles fixent
  celles des sommes, pour que le compilateur vectorise et déroule (le champ à composantes
  de longueur 3 dynamique reste à 2,0) ; les positions d'une somme sont neuves à chaque
  terme (un tableau partagé s'échappe dans la moitié récursive de la somme par paires, et le
  compilateur ne voit plus ses zéros) ; la somme par paires (`detail/reduce.hpp`) est
  intégrée de force (`[[gnu::always_inline]]`), sa moitié récursive tenue hors ligne
  (`[[gnu::noinline]]`) pour que le compilateur ne la refonde pas en une fonction récursive.
- **Boucle d'instruction scalaire (2026-11-25)** : sur le champ gₚᵢⱼ vₚᵢ vₚⱼ, le mode rapide
  prenait 19 ns par point, le mode reproductible 5. Cause : Clang (Apple Clang, Clang 18)
  vectorise la boucle de l'instruction le long de p par des lectures dispersées (gather
  d'AVX2, pas de 9 et de 3), bien plus lentes que la boucle scalaire (3,4 ns sur un
  i7-9750H) ; la même boucle écrite à la main en souffre aussi (18 ns) ; GCC 14 ne vectorise
  pas ainsi (5,4 ns) ; en mode reproductible, `fmul` empêchait la vectorisation. Choix
  d'implémentation : avec Clang sur une cible AVX2, la boucle d'une instruction à pas fixe
  n'est pas vectorisée (`#pragma clang loop vectorize(disable)`) quand une feuille lit à pas
  non unité le long de l'axe le plus intérieur du membre de gauche ; les sommes, vectorisées
  par leurs 8 accumulateurs (SLP), n'en dépendent pas. Ailleurs (ARM64 : pas de gather,
  lectures entrelacées `ld3` efficaces ; GCC), rien ne change. La boucle à la main du banc
  d'essai est tenue scalaire de même.
- **Itérations indépendantes (2026-11-25)** : la boucle d'affectation ne s'exécute en place
  que si aucune opérande ne lit la destination ailleurs qu'à la position écrite (I12) ; ses
  itérations sont alors indépendantes en mémoire, ce que le compilateur ne peut pas prouver
  dans `y = a * x + y` (même pointeur lu et écrit : son test de chevauchement échoue). Choix
  d'implémentation : `#pragma clang loop vectorize(assume_safety)` / `#pragma GCC ivdep`
  sur la boucle directe des tableaux entiers et sur celle des instructions à pas fixe
  contiguës (`detail/loop.hpp`) ; axpy passe de 1,5 à 1,0 fois la boucle à la main. Le
  pragma de Clang demande la vectorisation, et Clang avertit quand elle est impossible
  (mode reproductible : `fmul`) ; cet avertissement (`-Wpass-failed`) est tu dans
  `container.hpp` et `indexed.hpp`.
- **Voies (2026-11-25)** : le produit matriciel C[i, k] = A[i, j] B[j, k] somme chaque
  élément le long de j, en lisant B à pas n : rien à vectoriser dans une somme, et l'ordre
  fixé (I9) interdit de réassocier. Les éléments voisins C[i, k…k+7] sont en revanche
  indépendants : une instruction à pas fixe qui contient une somme et dont toutes les
  lectures sont contiguës le long de l'axe le plus intérieur du membre de gauche est
  évaluée par paquets de W = 8 positions consécutives de cet axe (`lanes` des plans) ;
  chaque voie fait exactement les opérations de la voie scalaire, dans le même ordre (somme
  par paires voie à voie) : mêmes bits, mais B[j, k…k+7] se lit d'un bloc et le compilateur
  vectorise. Le reste (moins de 8 positions) passe une à une. Produit matriciel 192³ :
  0,84 → 0,19 ns par terme (0,2 fois la boucle à la main). Choix d'implémentation : W = 8
  quel que soit le type (8 accumulateurs × 8 voies = 16 registres AVX2 en double) ; les
  voies ne servent qu'aux instructions avec somme (sans somme, la boucle simple se vectorise
  déjà) ; pas de découpage en blocs du cache, à mesurer sur de plus grandes matrices.
- **Barrières vectorielles du mode reproductible (2026-11-25)** : le produit reproductible
  passe par une barrière `asm` sur un registre scalaire (`wsl::special::detail::fmul`), que
  les vectoriseurs ne franchissent pas : produit matriciel 0,63 ns par terme contre 0,17 en
  mode rapide. Désormais, là où les termes viennent par paquets (voies), le produit d'un
  paquet calcule ses W produits puis pose une barrière par registre vectoriel
  (`opaque_lanes`, mode.hpp : 32 octets avec AVX, 16 sinon) : aucune fusion possible, et
  le paquet reste vectorisé. La somme par paires prend ses termes par paquets de 8 quand
  la somme suit un seul axe (`axis_terms::pack`, voies le long de l'axe sommé) : mêmes
  termes, mêmes accumulateurs, même ordre. Mode reproductible : produit scalaire
  0,66 → 0,43 ns, matrice × vecteur 0,51 → 0,34, produit matriciel 0,63 → 0,20 ; empreinte
  inchangée, voies et voie générale identiques bit à bit sous `-ffp-contract=fast`. Reste
  scalaire : les sommes de moins de 8 termes, les lectures non contiguës (champ gₚᵢⱼ vₚᵢ vₚⱼ :
  7,4 ns par point contre 3,6 en mode rapide). Monde des tableaux entiers, de même : une
  expression qui contient un produit reproductible s'évalue par paquets de 8 valeurs
  consécutives du stockage (`flat_lanes`, boucle directe et `sum`), le reste une à une ;
  mode reproductible : axpy 1,5 → 1,1 fois la boucle à la main, A ∘ B + 1 1,2 → 0,9 ; le test
  compare bit à bit à la voie scalaire (tableaux layout_left, sans accès direct).
- **Grandes matrices (2026-11-25)** : produit 1024³, 0,60 ns par terme (0,17 en 192³) : pour
  chaque ligne i, le paquet de colonnes B[·, k…k+7] (1024 × 64 octets) était relu depuis le
  cache L3. Les voies parcourent désormais les paquets de colonnes à l'extérieur, les lignes
  à l'intérieur (le paquet reste en L2 ; chaque élément est indépendant, les bits ne
  changent pas) : 0,37 ns par terme en 1024³ (0,2 fois la boucle à la main), 0,25 en 1000³ ;
  l'écart restant entre 1000 et 1024 vient des conflits de cache des lignes espacées de
  8 Ko (puissance de 2), la boucle à la main en souffre aussi. Découpage le long de l'axe
  sommé : la somme par paires de plus de 128 termes se décompose en tranches d'au plus 128
  termes consécutifs (`pairwise_leaves`) combinées selon un arbre fixe (`pairwise_combine`) ;
  pour un paquet de colonnes et un bloc de 32 positions extérieures, chaque tranche est
  calculée pour tout le bloc (la tranche de B tient dans le cache L1), puis les résultats
  partiels de chaque élément sont combinés selon l'arbre : mêmes bits. Produit 1000³ :
  0,25 → 0,19 ns par terme ; en 1024³, 128 lignes espacées de 8 Ko tombaient dans le même
  ensemble du cache L1 (8 voies). Recopie (comme les BLAS) : une feuille du corps qui ne
  dépend que de l'axe sommé et de l'axe intérieur (B[j, k], ou w[j]) a les mêmes valeurs
  pour tout le bloc de lignes ; pour chaque tranche et chaque paquet de colonnes, ses
  valeurs sont recopiées dans un tampon contigu, et une copie du plan lit ce tampon (même
  valeur, mêmes opérations : mêmes bits). Produit : 1024³ 0,37 → 0,18 ns par terme,
  1000³ 0,19, 2000³ 0,20 (boucle à la main : 2,5, 2,1, 4,9), au niveau du calcul dans le
  cache (192³ : 0,17).
  Portée : une somme à la racine du membre de droite, avec voies, de rang quelconque
  (H[p, i, k] = X[p, i, j] B[j, k]), le long d'un ou de plusieurs axes : une somme sur
  (i, j) suit l'indice aplati t = i n_j + j, que la somme par paires découpe de même ; une
  feuille recopiée doit lire tous les axes sommés (l'indice du tampon, (t − début) ×
  largeur + voie, reste linéaire en i et j : décalage et pas changés), et reste lue en place
  si une dimension contiguë (pas 1 fixé à la compilation) s'y oppose. Positions des axes
  sommés : compteur à roues (la somme par paires visite les termes d'une tranche dans
  l'ordre ; une division seulement aux sauts). Somme aplatie : quand chaque accès qui lit
  un axe sommé les lit tous avec des pas cohérents (pas_i = n_j × pas_j : g[p, i, j],
  t[i, j, k] en ligne majeure) et que le corps ne lit ni valeur d'axe ni δ, les pas des
  premiers axes sont mis à 0 et l'indice aplati porté par le dernier (`flatten`, à la
  construction du plan, pour toute somme) : une seule contribution par feuille et par terme.
  Contraction c[p, k] = g[p, i, j] t[i, j, k] (256 × 32 × 32 × 256, noyau 10) : 0,91 → 0,28 ns
  par terme (0,2 fois la boucle à la main). Choix
  d'implémentation : blocs de 64 positions, tampons (résultats partiels, recopies) alloués
  par instruction ; recopie des seuls éléments trivialement copiables. Autre piste non retenue : plusieurs lignes à la fois (impossible sans
  déborder les 16 registres : l'ordre fixé I9 demande 8 accumulateurs par élément). Ordre
  de grandeur : une bibliothèque BLAS optimisée approche 0,03 ns par terme sur ce processeur
  (sans ordre de somme fixé).
- **Voies sans somme, mode reproductible (2026-11-26)** : une instruction du monde des axes
  sans somme qui contient un produit reproductible (`y[i] = a * x[i] + y[i]`) passe aussi par
  les voies (une barrière par registre vectoriel) : axpy 1,4 → 1,1 fois la boucle à la main.
- **Pistes d'amélioration (à reprendre plus tard, 2026-11-26)** : état mesuré au point
  complet du 2026-11-26 (i7-9750H, Apple Clang -O3 -march=native).
  - Champ gₚᵢⱼ vₚᵢ vₚⱼ en mode reproductible (6,6 ns par point contre 3,8 en mode rapide) :
    sommes de 3 termes (moins de 8 : pas de paquets) et lectures non contiguës le long de
    p (pas de voies) ; barrières scalaires. Piste : paquets de positions non contiguës
    (lectures une à une, produits et barrière en vecteur).
  - Lectures non contiguës le long de l'axe intérieur (matrice × vecteur transposée,
    A[j, i] x[j]) : pas de voies ; avec Clang sur AVX2, boucle scalaire. Piste : voies le
    long d'un autre axe du membre de gauche, ou recopie transposée.
  - Longueurs dynamiques de petites sommes (champ à composantes de longueur 3 dynamique,
    environ 2 fois la boucle à la main) : déroulement impossible. Piste : versions
    spécialisées pour les petites longueurs (2, 3, 4) choisies à l'exécution.
  - Produit matriciel : 25 à 35 % du maximum de la machine (une bibliothèque BLAS : 80 à
    90 %, sans ordre de somme fixé) ; l'ordre fixé (8 accumulateurs par élément) occupe
    tous les registres. Piste : W = 4 voies et 2 lignes à la fois, à mesurer.
  - Découpage du cache et recopie : seulement pour une somme à la racine du membre de
    droite (pas `A[i, j] B[j, k] + C[i, k]`) et avec voies. Piste : découper aussi les
    sommes intérieures.
  - Réductions explicites (`sum(j)(…)`) dans un membre de droite : évaluation générale (pas
    de plan à pas fixe pour l'instruction). Piste : plans pour indexed_reduction.
  - Coût de compilation : tests/test_mdarray_expression_axes.cpp demande 1,2 Go et 39 s à
    GCC 14 -O2. Piste : scinder le fichier, réduire les instanciations des voies.
  - Mesures sur ARM64 (Apple Silicon) : jamais faites (la CI n'y vérifie que l'exactitude).
- **Écart assumé avec le texte de la norme** (2026-11-25) : `layout_stride::is_exhaustive()`
  suit la définition de l'exhaustivité ([mdspan.layout.reqmts] : toute place atteinte),
  soit `required_span_size()` == taille de l'ensemble pour une correspondance injective ; la
  formulation par permutation ([mdspan.layout.stride.obs] 6.2) répond faux pour une
  longueur 1 de pas quelconque, où rien ne manque. libc++ fait de même pour un ensemble non
  vide ; pour un ensemble vide, nous rendons vrai (6.1), libc++ une heuristique.
- **Ensembles d'indices** (✅ I2, 2026-11-25) : `wsl::extents`, `wsl::dextents` de la norme ;
  un `extents` est l'ensemble d'indices E (ajouts : `contains`, parcours, `wrap`, `clamp`) ;
  pas de conversion vers `mdposition` (une forme est une taille, pas une position) ;
  `wsl::dims<N>` (C++26, P2389) ; étendues nulles et rang 0 permis ; boîtes [lo, hi) : I3 et
  lot 2.
- **Conteneur** (✅ I13, 2026-11-25) : `wsl::mdarray<T, Extents, Layout = layout_right,
  Container>` (P1684), possédant, sémantique de valeur (copie profonde). Conteneur par défaut :
  `std::array<T, n₁ ⋯ n_N>` si toutes les étendues sont fixes (aucune allocation, `constexpr`
  complet : tenseurs 3 × 3, 4 × 4), `std::vector<T>` sinon (écart assumé avec P1684).
  Construction : `(extents)`, `(n₁, n₂…)` (valeurs initialisées), `(extents, valeur)`, depuis
  un `mdspan` (copie), depuis une expression de tableaux entiers (V8) ; littérale pour des
  étendues fixes (`{{1, 2}, {3, 4}}`, ajout). Affectation d'une expression : formes égales
  (précondition), pas de redimensionnement implicite. `m.fill(v)` ; `to_mdspan()` et
  conversion implicite en `wsl::mdspan` (P1684), en `std::mdspan` là où il existe ; accès de
  `mdspan` plus `data()`, `container()`, `extract_container()`, `size()`, `extents()`,
  `mapping()` ; parcours à plat `begin()`/`end()` sur le stockage (ajout) ; `constexpr`
  partout. **Comparaisons des tableaux entiers** (`==`, `!=`, `<`, `<=`, `>`, `>=`) :
  élément par élément, des masques (cohérent avec V8 ; précédent : `std::valarray`) ;
  `equal(a, b)` rend un `bool` (nom de `std::ranges::equal`) ; `all(m)`, `any(m)` réduisent
  un masque ; `if (masque)` refusé avec un message. Coût accepté : le tableau n'est pas
  `std::equality_comparable`. `array2d` (V7) : décidé à la fin du lot 2, quand les vues de
  lignes et de colonnes existeront ; inchangé d'ici là.
- **Algèbre des expressions** (✅ I5, 2026-11-25) : toutes les vérifications à la compilation
  (garde-fous de V4, longueurs fixes, mélanges interdits), messages en français nommant la
  règle ; seules les longueurs dynamiques sont vérifiées à l'exécution, une fois par
  instruction. Une boucle fusionnée par instruction, sans tableau intermédiaire caché ; ordre
  des boucles de gauche choisi par la bibliothèque (ordre du stockage du tableau de gauche),
  sans effet sur le résultat ; axes sommés parcourus dans l'ordre de l'écriture (première
  apparition), indépendamment des dispositions ; sommes imbriquées calculées à leur niveau ;
  représentation interne libre.
- **Calcul flottant** (✅ I9 et fusion, 2026-11-25 ; **révisé par la décision 51**, 2026-11-30 : un seul mode, fusion permise, fonctions de `ef` et `sf` figées en approché, `<cmath>` pour asin, acos et les hyperboliques ; plus d'étiquettes ni de `assume_portable` ; ce qui suit sur les deux modes est historique) : ordre des sommes et réductions fixé par
  la bibliothèque, par paires avec des feuilles en K accumulateurs (K fixé, comme NumPy) :
  reproductible, vectorisable, erreur en O(log n ε). Deux modes : **rapide** (fusion en `fma`
  permise, fonctions de `<cmath>` ; mêmes résultats pour un même programme, une même machine,
  les mêmes options) et **reproductible** (sans fusion : barrières placées par le moteur sur
  des vecteurs, évaluation par paquets ; fonctions de `wsl::special` ; une fonction non
  couverte est une erreur de compilation ; mêmes bits partout, `constexpr` = exécution).
  Choix par instruction (`wsl::deterministic(…)`, `wsl::portable(…)`) ; mode par défaut fixé par
  une option CMake de la cible (rapide par défaut), cohérente dans tout le projet (une macro
  libre violerait la règle de définition unique). Mesure (Apple Clang, AVX2) : la barrière
  scalaire de `wsl::special` empêche la vectorisation, la barrière sur un vecteur la garde.
- **Comparaisons avec des axes** (✅ I10, 2026-11-25) : élément par élément selon la convention
  C ; une somme de booléens est refusée (message vers `any`, `all`, `count`), y compris
  `if (a[i] < b[i])` et `double s = a[i] < b[i];` ; une comparaison dans un produit numérique
  est un crochet d'Iverson (`(a[i] < b[i]) * x[i]`) ; réductions `all`, `any`, `count` sur
  les masques entiers et par les axes (`count(i)(…)`) ; `count` rend
  `make_signed_t<index_type>` (comme `std::ranges::count`) ; `&&`, `||`, `!` élément par
  élément sans court-circuit (comme `std::valarray`) ; `where(c, x, y)`.
- **Fonctions** (✅ I11, 2026-11-25) : surcharges des fonctions élément par élément de
  `<cmath>` pour nos types, dans `wsl`, contraintes, dans les deux mondes (`sqrt(a)`,
  `sqrt(a[i])`, trouvées par ADL ; `std::sqrt(x)` ne les connaît pas) ; versions de
  `wsl::special` en mode reproductible. Fonctions de l'utilisateur : `wsl::vectorize(f)` rend
  une fonction élevée, appelée élément par élément sur des nombres (corps quelconque), sur
  tableaux entiers, expressions d'axes et scalaires diffusés (`F(x, z)`, `D[i, j] = F(x[i],
  x[j])`, `F(1.0, 2.0)`), selon la convention C ; type du résultat : celui de f ; en mode
  reproductible, la garantie s'arrête au corps de f. Pas de `wsl::transform` (deux écritures
  d'un même calcul, ordre des arguments contraire à `std::views::transform`) : ajout possible
  plus tard.
- **Aliasing** (✅ I12, 2026-11-25) : cas sûr reconnu à la compilation (tableau de gauche relu
  seulement aux mêmes positions, hors somme : `x[i] = x[i] + 1`, `*=`) : calcul sur place ;
  sinon, une comparaison des plages mémoire par instruction, et, en cas de recouvrement
  (`y[i] = A[i, j] * y[j]`, `m[i, j] = m[j, i]`, vues qui se recouvrent), calcul dans un
  tableau temporaire puis copie. Toujours juste ; pas d'échappatoire (`noalias` d'Eigen) pour
  l'instant.
- **Réductions** (✅ I6, 2026-11-25) : `sum`, `prod`, `min`, `max`, `argmin`, `argmax`,
  `all`, `any`, `count`, en trois formes : tableau entier (`max(a)`) ; le long d'axes, par un
  réducteur (`sum(j)(expr)`, `sum(i, j)(expr)` ; `min`, `max`, `argmin`, `argmax` sur plusieurs
  axes par imbrication : `max(i)(max(j)(…))`) ; élément par élément pour `min` et `max`
  (`max(x, 0)`, `max(i, j)`). `max(i, j)(…)` et tout appel sur une expression sont refusés
  avec un message (aucune expression n'a d'`operator()` ; vérifié sur Apple Clang, GCC 14,
  Clang 18). Toutes les formes se trouvent sans préfixe (ADL : `sum(j)` prend un axe).
  Vide : 0, 1, précondition, vrai, faux, 0. `argmax(a)` rend un `mdposition`, première position
  en cas d'égalité (`argmax(k)(s[b, k])` : des indices). `min`/`max` propagent `NaN` ;
  `fmin`/`fmax` l'ignorent. `prod` laisse `product` aux bibliothèques mathématiques ;
  `mean` : plus tard. Écartés : `sum[j](…)` (objets, sans ADL), `j.sum(…)` (plusieurs axes
  maladroits), `sum_over(j, …)` (noms doublés), `max(j, expr)` (`max(i, j)` trompeur).
- **Vues de découpage et de décalage**, noms provisoires : `u.slice(a, b)` (positions
  [a, b), comme `submdspan` de C++26), `roll(u, k)` (décalage circulaire, `numpy.roll`),
  `shift(u, k, wsl::clamp)` ou `shift(u, k, wsl::fill(0))` ; décalages de rang N par
  `mddisplacement`. Stencil : `v.slice(1, n - 1)[i] = u.slice(2, n)[i] - 2 * u.slice(1, n - 1)[i]
  + u.slice(0, n - 2)[i]` ; périodique : `v[i] = roll(u, 1)[i] - 2 * u[i] + roll(u, -1)[i]`.
- **Calcul des expressions** : évaluation paresseuse, aliasing (`m[i, j] = m[j, i]` sur
  place).

## 7. Décisions restantes

| # | Sujet |
|---|---|
| I3 | Parcours d'un ensemble d'indices (ordre lexicographique, ordre de stockage) |
| I8 | Exécution parallèle et GPU (appel depuis le code des noyaux, absence d'exceptions, moteur d'exécution : dépendance externe à décider) ; d'ici là, types `constexpr`, trivialement copiables, sans exception hors `at()` |
