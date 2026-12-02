# cpp-libraries

Grande bibliothèque scientifique C++23 en en-têtes seuls (mathématiques, physique, calcul
scientifique, et leurs fondations : mdarray, hasard, fonctions spéciales…), espace de noms
`wsl` (**nom provisoire**, à remplacer avant la première version stable), paquet CMake
`wsl` (cibles `wsl::<espace de noms>`, `wsl::wsl` pour tout ; `v0.1.0` : `wsl_libraries`). Identité : design/interfaces.md,
décision 34 ; ce qui n'en relève pas sort du dépôt ou y devient un domaine.

## Règles

- **Claude implémente** (demande de l'utilisateur, 2026-11-16) : écrire, corriger et
  faire évoluer le code des bibliothèques et de leurs tests est attendu.
- **Objectif** : une bibliothèque cohérente, aussi optimisée, générique et proche de la
  bibliothèque standard que possible (nommage, garanties,
  `constexpr`/`noexcept`, concepts, comportement aligné sur les conteneurs et
  algorithmes standard).
- **Langue** : identifiants, noms de fichiers et de cibles en anglais ; commentaires
  et messages en français.
- Standard : **C++23 partout** (décision 2026-11-20, design/interfaces.md) ; C++20 seulement
  sur décision explicite, pour un besoin de compatibilité identifié. Le déclarer dans
  `wsl_add_library(... STANDARD ...)`.
- Interfaces : les décisions de la revue (espaces de noms, paramètres, types, erreurs…) sont
  dans `design/interfaces.md` ; tout nouveau code les suit.
- **Charte** (design/interfaces.md §6, décisions 10 à 36) : reproductibilité (10), espaces de
  noms, bibliothèques, abréviations et alias (11 à 23), modes `approximate`/`exact`, le défaut
  étant la permission (24 à 27 ; révisées par 63), registre provisoire de `wsl::`
  (28), chemins, en-têtes sans extension, cibles, organisation du dépôt, paquet (29 à 33),
  identité du dépôt et sort des anciennes bibliothèques (34 à 36), découpage, barrières,
  mesures, processus, exactitude et lois (37 à 42), niveaux de garantie (50 : critère d'`exact`,
  `WSL_EXACT` strict pour les preuves, `wsl::approximate` écrit en clair, `certified` à venir), retrait de l'axe de la reproductibilité (51 : reproductible à build égal), mode strict étendu aux lois et à mdarray, sommes exactes (52), algèbre des mesures dans `meas` (53), protocole des lois gardé dans `proba`, détecté par membres dans `meas` (54), mesures de référence (55, provisoire : à terme, coller le plus possible aux définitions mathématiques), révision de l'algèbre des mesures (56 : identités par la règle des opérateurs, domaines et contextes, Dirac, Haar, cibles `meas::haar(G)` et `proba::uniform(E)`), étiquettes de mode sur les opérations des lois (57 : refus par `requires`, moments rationnels exacts, composées exactes seulement si structurelles ou prouvées), **fondations numériques** (58 à 73, #102 : la garantie portée par le type — `double`, `interval`, `real`, `rational`, `integer` — ; ensemble × garantie, résultat par clôture ; flottant mêlé à un type rigoureux refusé, littéral exact ; `WSL_EXACT`, `approximate`, `certified` retirés, `wsl::exact` gardé par équivalence ; comparaisons à trois valeurs ; types fermés à l'utilisateur ; `fpa` public ; lois `<P, I>` ; infinis : 68, provisoire ; constantes `wsl::numbers` ; seules les variables se tirent, issues ω ; processus comme variables ; 74 : types dans `wsl::`, `<wsl/number>` léger pour les domaines, collection `<wsl/numbers/…>`, une cible par type ; 75 : noms ; 76 : `wsl::certified<F>`, encadrement, un nombre, contre `wsl::sets::interval<T>`, une partie d'un ensemble ordonné, `real::enclosure` retiré, `wsl::to_string(x, n)`, précision exigée pour `real` ; 77 : noyau de lois rigoureuses, lecture des variables rigoureuses réelles après #111, log-densité hors support en `domain_error`, identité des variables par ordre de création, critère de reproductibilité ; 78 : flux des variables en SplitMix64 à compteur ; 79 : tirage réel par l'algorithme paresseux ou l'inversion Q(U), mode exact = arrondi du réel exact (lazy_sum accélérateur), tirages de lois de random vers probability ; 80 : processus comme variables, construction de Lévy exacte aux instants dyadiques ; 81 : processus à marcheur comme variables, convention càdlàg) : décidées, mises en œuvre par étapes (décision 71), le code actuel suit encore les décisions antérieures. Tout nouveau code la suit.
- **Priorités de conception** : simple pour l'utilisateur, compatibilités vérifiées à la
  compilation, options les plus rapides, reproductibilité.
- Objets mathématiques (algèbre linéaire, tenseurs, analyse) : vision, méthode et feuille
  de route dans `design/algebra.md`. Ne citer que des ouvrages publiés, jamais de supports de
  cours (ni formation, ni école, ni enseignants).
- Aucune dépendance externe dans une bibliothèque, sauf décision explicite.

## Dépôt, versions, CI

- Dépôt **public** `github.com/wills31415/cpp-libraries`, licence MIT : rien de
  personnel dans les fichiers suivis (pas de chemin absolu `/Users/...`, pas de
  détail sur le homelab ou les projets privés au-delà de leur nom).
- Toute modification d'une bibliothèque s'accompagne d'une entrée dans la section
  `[Non publié]` de `CHANGELOG.md`, sous le nom de la bibliothèque.
- **Circuit** (design/interfaces.md, décisions 43 à 49) : jamais de push sur `main` (protégé) ;
  une branche `<alias>/<sujet-en-anglais>` et une PR par étape, titre `<nom complet> : <résumé>`
  en français, description au modèle (Quoi et pourquoi, Changements, Rupture, Vérification),
  étiquette de nature (`rupture`, `nouveauté`, `correction`, `interne`) posée à la création ;
  fusion automatique par commit de fusion (`gh pr merge --auto --merge`) quand la Synthèse est
  verte. Étapes suivantes sur des branches enchaînées, recalées par rebase sur `main` après la
  fusion de la précédente (jamais « Update branch ») ; leur fusion automatique ne s'active
  qu'après ce recalage (`.github/workflows/stacked.yml` la désactive sinon). Avant chaque push :
  `tools/check.sh` (le hook `tools/git-hooks/pre-push` l'exige ; activer par
  `git config core.hooksPath tools/git-hooks`).
- Publication : `tools/release.sh prepare X.Y.Z` (PR de version), puis, fusionnée,
  `tools/release.sh tag X.Y.Z` (la CI publie). Proposer une version à la fin d'un chantier
  dont `[Non publié]` contient une nouveauté ou une rupture, un correctif aussitôt pour un
  résultat faux ; ne publier ou taguer qu'à la demande de l'utilisateur.
- Feuille de route : un ticket par chantier, avec sous-tickets (`gh issue list`). Limite
  d'interaction « collaborateurs » à renouveler avant son échéance (voir la mémoire).
- CI (`.github/workflows/ci.yml`) : blocs Release, Sanitizers (Debug -O1, ASan + UBSan), FMA
  (`-march=x86-64-v3 -ffp-contract=fast`), chacun sur GCC 14 et Clang 18 (Ubuntu 24.04) et
  Apple Clang (`macos-26-intel`), plus Paquet CMake, précédés de Références (calcul unique,
  sous Linux, de ce qui manque au cache), puis Synthèse ; `-DWSL_WERROR=ON`.
  **Systèmes, versions et compilateurs : décision de l'utilisateur seul.**
  Reproduire la partie Linux en local : conteneur `ubuntu:24.04` avec
  `cmake ninja-build g++-14 clang-18 libclang-rt-18-dev` (Docker est installé).
  Y compiler les tests **optimisés** (`-O2`, comme les jobs release) : certains
  avertissements de GCC (`-Warray-bounds`…) n'apparaissent qu'avec l'optimisation ;
  `-fsyntax-only` ne suffit pas.
- **Incidents de CI** : tout événement anormal ou inhabituel (job bloqué ou lent, échec non
  reproductible, cache ou journal manquant, avertissement, fusion automatique qui ne part pas,
  branche rebelle…) est noté aussitôt par `tools/ci/incident.sh` (journal local, versé dans `design/ci-incidents.md` par `--fold` avant le push ; `tools/check.sh` le rappelle) (cause, action, état) :
  le but est une CI parfaite. Délais de garde (même fichier) : au moins trois fois la pire
  durée mesurée ; 120 s par test, ou `// Délai : N` en tête du fichier de test. Après fusion : `tools/clean_branches.sh` (élague, puis `-d`).
- Ce que la CI teste : PR → les tests et exemples qui incluent, transitivement, un fichier modifié
  par la PR (graphe d'inclusion, `cmake/include_graph.cmake`, #115 : `#include <wsl/…>` et
  `"…"`, directives sous `#if` comprises) ; un outil `tools/<nom>/` modifié : les tests de `<nom>`
  (`tools/ci/changed_files.sh`, `cmake/affected.cmake`, option `WSL_AFFECTED_BY`) ;
  documentation seule (`cmake/ci_ignored_paths.txt`) : rien ; infrastructure, hebdomadaire,
  manuel : tout ; fusion dans `main` : run léger ; tag : Publication seulement. Résumés et
  annotations : `tools/ci/summary.py`. Une nouvelle bibliothèque est reconnue par ses chemins
  (`include/wsl/<nom>…`, `tools/<nom>/`, `tests/<nom>…`).
- Valeurs de référence : magasin adressé par contenu (`cmake/reference_store.cmake`,
  `~/.cache/wsl/references` ou `WSL_REFERENCE_STORE`) ; mpmath figé
  (`cmake/mpmath_version.txt`, en changer est un commit qui recalcule tout).
- Les projets consomment le dépôt par FetchContent figé sur un tag ; l'outil personnel
  cpp-init (dépôt privé `wills31415/cpp-init`, `~/projets/cpp-init`) le configure par défaut.

## Commandes

- Compiler : `cmake --preset debug && cmake --build --preset debug -j`
- Tests : `ctest --preset debug` (ASan + UBSan, sans les tests étiquetés `long`) ;
  `ctest --preset release` (8 tests en parallèle, tous) ; `ctest -L precision`, `-R mdarray`…
  Noms et étiquettes : tests rangés comme les espaces de noms (`tests/mdarray/axis.cpp` →
  `mdarray.axis`), étiquettes en tête du fichier (`// Étiquettes : precision long`).
- Vérification rapide : `tools/check.sh [release|fma|debug]…` (par défaut release et fma)
  ne compile et ne teste que les bibliothèques touchées depuis `main` (même règle que la CI
  d'une PR), sur une copie figée (`build/check-src`) : on peut modifier le dépôt pendant ;
  `--all` pour tout. Presets en Ninja, ccache s'il est installé (`~/.local/bin/ccache`,
  binaire officiel, mise à jour à la main). La suite debug complète est laissée à la CI.
- Objectif : 0 avertissement avec `-Wall -Wextra -Wpedantic`, en C++23,
  sur les trois compilateurs de la CI.

## Outils

- `tools/release.sh` : publication d'une version ; `tools/check.sh` : vérification rapide.
- `tools/elementary_functions/` (tables, références, mesures), `tools/random/` (vecteurs des
  moteurs, ziggourat), `tools/probability/` (références des lois), `tools/mdarray/` (mesures).

## Fonctions : floating_point_arithmetic, elementary_functions, special_functions

- `fpa` public (décision 66, #22) : `representation.hpp` (`exponent`, `ulp`, `successor`…),
  `error_free.hpp` (`two_sum`, `two_product` : exact aussi sans fma au-delà de 2^995 ou près du plus
  grand fini), `rounding.hpp` (arrondis dirigés par le signe de l'erreur exacte, testés contre
  `fesetround`), `sum.hpp` ; aides internes dans `fpa::detail::format` (pas dans `fpa::detail`,
  que ef et sf importent par `using namespace`).

- Conception et mesures : `design/special.md` ; guides : `docs/<domaine>/README.md`.
- **Un seul mode de reproductibilité** (décision 51) : à build égal, mêmes bits ; d'une
  plateforme à l'autre, même résultat à la borne d'erreur près ; mêmes bits partout en
  `wsl::exact`. Une seule étiquette, `wsl::exact` ; sans étiquette, l'approché (`WSL_EXACT` et
  `wsl::approximate` retirés, décision 63 ; `wsl::detail::approximate_t` aiguille en interne la
  variante approchée d'un tirage). Noms courts des fonctions approchées pour le code interne :
  `detail::pinned_approximate` de ef et sf, `random::detail::pm`.
- **Règle d'écriture** : uniquement `+ − × ÷` (et `sqrt`, `fma` explicites), jamais de
  fonction transcendante de `<cmath>`. La fusion en fma est permise ; **un produit dont
  l'algorithme s'appuie sur la valeur arrondie** (argument direct d'une somme exacte, d'un
  découpage de Veltkamp, d'une astuce d'arrondi, identité exacte comme `a*a − b*b`, décision
  d'un tirage exact) **passe par `fpa::unfused_mul`** (décisions 38 et 51). Dans random et
  probability, les anciens `fmul` sont devenus `unfused_mul` sans tri (#60).
- Tables engendrées et versionnées : `uv run --no-project --with mpmath --with gmpy2 python
  tools/elementary_functions/generate.py --tables` (ne jamais modifier
  `elementary_functions/detail/*tables.hpp` ni `special_functions/detail/*tables.hpp` à la
  main). Valeurs de référence des tests : **non versionnées**, engendrées par CMake dans
  `build/<preset>/generated/` (uv, ou python3 + mpmath ; sinon le test de précision est sauté),
  **une famille par module** de `tools/elementary_functions/references/` (`function_references.py
  FAMILLE FICHIER`), chacune avec sa graine : seules les familles modifiées sont recalculées,
  toutes si un module partagé change (`common.py` : arrondis, écriture ; `exact.py` : valeurs
  exactes partagées avec les lois ; `parameters.py` : paramètres des tables que les points
  visent). Une nouvelle fonction va dans la famille de ses voisines, ou une nouvelle famille
  (déclarée dans `function_families` du CMakeLists). gmpy2 accélère mpmath sans changer un octet
  (vérifié) : il reste hors de la clé du magasin.
- `tests/special_functions/fingerprints.cpp` contient les empreintes attendues de l'approché,
  vérifiées sur les cibles sans fma seulement (`detail::hardware_fma` faux : jobs Release et
  Sanitizers) : un changement voulu d'algorithme les change (rupture, à noter au CHANGELOG) ;
  un changement sur une seule de ces configurations est un bug. L'exact est comparé au bit
  près partout par les tests de précision.
- Les entrées des tests d'empreintes passent par `unfused_mul` : elles ne dépendent pas de la
  cible.
- `opaque(x + x)` des chemins NaN : garde les mêmes bits de NaN en `-O0` et `-O1` (empreintes
  communes aux jobs Debug et Release).
- `two_product` : fma(a, b, −p) quand la cible a une fma (`detail::hardware_fma`),
  Dekker sinon et en évaluation constante ; mêmes bits **tant que Dekker est exact** :
  facteurs sous 2^995 (sinon le découpage déborde en NaN) et somme des exposants
  >= −970 (pas de produit partiel sous-normal). Vérifier ces bornes à chaque nouvel
  appel (garder sinon) ; les tests de précision de l'exact vérifient les deux voies (jobs
  FMA contre x86-64 par défaut ; en local : un build `-march=native`).
- Tests : ne jamais exiger l'égalité avec la libm du système (glibc n'est pas
  correctement arrondie partout) ; comparer à des valeurs exactes (mpmath) ou à 1 ulp.
- Générateur : toute constante qui demande plus de 256 bits (2/π de Payne–Hanek…)
  doit être calculée sous `mp.workprec(...)` ; les racines complexes de mpmath
  (`mp.cbrt` d'un négatif) ne sont pas les racines réelles.
- Mesurer les performances : `tools/elementary_functions/benchmark.sh` (un programme par fonction ;
  ne pas mesurer plusieurs fonctions dans un même programme, les chiffres s'y faussent).
- Reproduire la CI Linux, configurations FMA comprises, en local : conteneur
  `ubuntu:24.04` (voir plus haut), avec `-DCMAKE_CXX_FLAGS="-march=x86-64-v3 -ffp-contract=fast"`.

- **Sommes exactes** (décision 52) : `fpa::detail::long_accumulator` (petit superaccumulateur de
  Neal : tranches de 32 bits dans des int64, produits exacts sur les mantisses entières, un seul
  arrondi, vers double ou float). mdarray : `sum(x, wsl::exact)`, `sum(j, wsl::exact)(…)` ;
  les contractions implicites sont approchées ; `prod` refuse `wsl::exact`. Fonctions de mdarray : `name##_op<M>`, `element_functions::name<M>`
  (ef/sf avec l'étiquette ; `<cmath>` approchée refuse `exact`). Coût des sommes exactes : #71.
- **Empreintes de probability** : `check(…, exact_draws(X…))` exige l'empreinte d'un tirage exact
  dans tous les jobs (un tirage exact n'a qu'un résultat, avec ou sans fma) ; l'approché, sans fma
  seulement. Toute nouvelle empreinte de tirage natif d'une loi exacte la porte.

## number, numbers

- `<wsl/number>` (cible `wsl::number`, légère : les domaines ne dépendent que d'elle) : concept, traits,
  liste fermée (types déclarés d'avance), littéral et règles de mélange. Collection `<wsl/numbers/…>`, une
  cible par type, déclarée avec `PATH` (`wsl_add_library(integer … PATH numbers/integer …)`, décision 74).
  `wsl::integer` repose sur `wsl::detail::integers::big` (`<wsl/number/detail/magnitude.hpp>`, division
  de Knuth ; l'ancien `random::detail::big`, alias gardé). Constantes et `_q` : `<wsl/number/constant.hpp>`
  (types de constantes dans `detail::numbers`, évaluation `evaluate<T>`, valeurs à la compilation) ;
  `named_value<Tag, T>` spécialisé par `real` et `certified` pour π, e… `wsl::certified<F>`
  (`<wsl/numbers/certified>`, décision 76) : arrondis dirigés de `fpa`, `wsl::tribool` (`<wsl/number/tribool.hpp>`),
  construction par bornes réservée à la bibliothèque (`detail::numbers::from_bounds`), `real` → `certified` par
  `detail::numbers::encloser`. `wsl::sets::interval<T>` (`<wsl/sets/interval>`) : ensembles, `sets::open`,
  `wsl::infinity` (dans `<wsl/number>` ; la constante interne de `fpa::detail` s'appelle `infinity_v`), ordre par
  `sets::detail::lattice<T>` (à spécialiser pour un ordre partiel). `wsl::real`
  (`<wsl/numbers/real>`) : nœuds `detail::reals::node` (cache par niveau, `precision_of(k) = 64 << k`,
  `levels = 9`), boules `detail::reals::ball` (`numbers/real/detail/ball.hpp`) ; un test de lecture doit
  admettre l'indécidable sur un milieu exact de deux doubles.
  Un flottant mêlé à un type exact est refusé par des surcharges réservées (`refuse_floating_mix`).

## measure_theory

- Contextes (décision 56) : une mesure de `meas` qui est aussi une loi prend son domaine en paramètre
  (`dirac_measure<T, proba::domain>` = `laws::dirac<T>` ; mesures de Haar normalisées = lois uniformes
  sur O(n), U(n)) ; ses règles de `proba` sont des spécialisations de `detail::rules::leaf<S>`.
- Concept `meas::measure` (`value_type`, `reference_measure()`), objets-fonctions `meas::density`,
  `log_density`, `total_mass`, `reference_measure` (membres seuls, décision 54). Périmètre
  (décision 56) : `meas` ne connaît que la théorie de la mesure ; une construction dont les
  composantes partagent un domaine (`measure_domain`, fonction amie cachée) hérite de
  `D::extension<Self>` ; pour les lois, `proba::domain` et `<wsl/probability/constructions>`
  (règles par construction). Mesures de
  référence typées et provisoires (décision 55). Constructions : `product`, `tensor_power`,
  `pushforward` (`affine`, `increasing`, `decreasing`), `weighted_sum`, `convolution`. Les identités des familles de lois : membre
  `X.pushforward(f)` et fonction amie cachée `convolution(P, Q)` (décision 56, règle des opérateurs). `proba::normalize`, et `proba::mixture` = `normalize ∘ weighted_sum`.
- Une loi déduit sa référence par `law_interface` (`pmf` : comptage, `pdf` sur un réel :
  Lebesgue) ; une loi à densité sur un autre espace la déclare (`reference_measure()`).
- Les tests de `probability` n'importent pas `wsl::measure_theory` en bloc (`density` y serait
  ambigu) : `namespace meas = wsl::measure_theory;`.

## random, probability

- Conception : `design/random.md`. Algorithmes fixés ; tirages bit-exacts à build égal, et
  partout pour les tirages exacts (décision 51) ; le nombre de valeurs consommées sur le
  moteur fait partie du contrat. Jamais de loi de `<random>` (non reproductibles d'une bibliothèque à
  l'autre) ; les moteurs standard sont acceptés.
- Vecteurs des moteurs : `uv run --no-project --with numpy python
  tools/random/engine_vectors.py` écrit `tests/random/engine_vectors.hpp` (versionné,
  petit ; NumPy pour pcg64 et philox4x64, sauts de xoshiro vérifiés par GF(2)).
- Empreintes des suites tirées : `tests/random/uniform.cpp`, `tests/probability/laws.cpp`.
- Précision des lois : références mpmath non versionnées, engendrées par CMake, **une
  famille par module** de `tools/probability/references/` (`common.py` : outils et écriture ;
  la famille `base` vérifie aussi les constantes de `wsl/special_functions/detail/extended.hpp`).
  Seules les familles modifiées sont recalculées : une nouvelle loi a son propre module
  (déclaré dans `law_families` du CMakeLists). Mesurer le temps d'un module seul
  (`law_references.py FAMILLE FICHIER`) avant la génération complète ; éviter les
  fonctions spéciales de mpmath dans les boucles (récurrences, sommes en précision fixée) ;
  tables de la ziggourat versionnées
  (`uv run --no-project --with mpmath python tools/random/ziggurat.py`).
- Tirages exacts (`detail/lazy.hpp`) : toute voie rapide ne doit rendre un résultat que
  s'il est certain, pour que résultat et nombre de mots tirés soient ceux de la voie
  exacte ; ses décisions dépendent de flottants : produits par `unfused_mul` là aussi.
- Tirage par défaut **approché** (`X(g)` : variante approchée si la loi en a une) ;
  `X(g, wsl::exact)` refusé sans tirage exact (`L::sampling`). **Tout tirage interne d'une loi
  ou d'une variable** passe par `detail::native_sample(X, g)` (le tirage natif), sinon un
  tirage exact tire ses composantes en approché sans bruit. Les tests relèvent les empreintes
  sur le tirage natif (`wr::native`).

## Structure

- `include/wsl/<chemin>.hpp` : le chemin est l'espace de noms (décision 29) ; une
  bibliothèque par espace de noms de domaine, `wsl_add_library(<nom avec ::> … DEPENDS …)`.
- `tests/<chemin>.cpp` : test « chemin.avec.points », en C++23 (décision 32).
- `docs/<chemin>/README.md` : guide de chaque domaine (en français, langue à décider) ;
  `docs/README.md` : index, conventions, modes.
- `examples/<domaine>/<tâche>.cpp` : un exécutable chacun, lié à `wsl::wsl`, lancé comme
  test `example.<domaine>.<tâche>` (étiquette `example`) ; cité par la documentation.
- Compilateur imposé : `/usr/bin/clang++` (miniconda est en tête du PATH).

## Provenance

Les anciennes bibliothèques sont dans `legacy/` (figées, décision 36) ; `dlist` a été rendue à
`~/projets/cpp-container-distance-list/from-cpp-libraries/` (2026-11-28).
Les originaux sont restés en place, non modifiés : `~/projets/cpp-array2d`,
`~/projets/cpp-container-distance-list`, `cpp-sudoku/src/exact_random.hpp` (retirée
d'ici depuis, remplacée par `wsl::random`),
`cpp-traversal/src/util/{array2d,progress}.hpp`, `cpp-traversal/src/agents/elo.hpp`.
cpp-traversal utilise encore sa propre copie d'`array2d.hpp`.

Les autres dépôts de l'utilisateur sont des projets qui peuvent consommer la bibliothèque.
Les noms s'y choisissent librement : le paquet `wsl` de `~/projets/cpp-tensors` (même espace, même
dossier d'en-têtes) est un premier essai, qui s'adaptera en étant refondu sur les objets
mathématiques d'ici (design/algebra.md). Aucun projet ne combine aujourd'hui les deux.

## Refonte (faite, 2026-11-28) et feuille de route

La refonte décidée par la charte est exécutée : rangement (`legacy/`, `design/`, cpp-init à
part), infrastructure (paquet `wsl`, cibles nommées par l'espace de noms, relais sans
extension, tests rangés et étiquetés, contrôle des inclusions), modes (`<wsl/modes>`, ef et
sf dans les deux modes, `WSL_EXACT` strict, tirage approché par défaut), découpage de
l'ancien `wsl::special` et de l'ancien `wsl::random` en domaines (décision 37), transitions
retirées, documentation (`docs/`, `examples/`). cpp-init (dépôt à part) n'est pas géré d'ici.

La feuille de route est en tickets sur GitHub (`gh issue list`), un par chantier, avec ses
sous-tickets, dans l'ordre : #102 fondations numériques (décisions 58 à 73, dix étapes en
sous-tickets : #22, interface publique de `floating_point_arithmetic`, en est l'étape 3, faite ; absorbe
#41, le niveau `certified`) ; #23 référence engendrée et langue de la documentation ; #24 lot 2
de mdarray, puis les objets mathématiques de `design/algebra.md`. Faits : #4 circuit de déploiement (v0.2.0), #11 arrondi
correct de toutes les fonctions de `ef` (Ziv, décisions 41 et 50 ; v0.4.0), #18 et #21 algèbre des
mesures dans `measure_theory` (décisions 53 à 55), #83 révision de l'algèbre des mesures
(décision 56) et #50 étiquettes de mode sur les opérations des lois (décision 57 ; v0.6.0, suite
dans #96).
