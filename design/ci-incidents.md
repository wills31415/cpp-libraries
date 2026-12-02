# Journal des incidents de CI

Tout ce qui est anormal ou inhabituel dans la CI ou le circuit de déploiement est consigné ici,
au fil de l'eau, même ce qui s'est résolu seul ou qui semble anodin. Cela comprend par exemple :

- un job bloqué ou anormalement lent ;
- un échec non reproductible ;
- un cache ou un journal manquant ;
- une action dépréciée ou un avertissement de runner ;
- une fusion automatique qui ne part pas ;
- une branche qui résiste au nettoyage.

Le but est d'obtenir une CI parfaite : chaque défaut doit trouver sa cause et son correctif,
ou au moins sa garde.

Une entrée par incident, la plus récente en tête :

- date ;
- PR et run, avec le job et l'étape en cause ;
- symptôme, chiffré (durée observée et durée habituelle) ;
- cause, ou « inconnue » ;
- action ;
- état : **ouvert** (cause inconnue, sans garde), **gardé** (cause inconnue, mais une garde
  limite le dégât et le diagnostiquera s'il revient) ou **clos** (cause corrigée).

Si un incident revient, on complète son entrée au lieu d'en créer une autre. On relit les entrées
ouvertes et gardées à la fin de chaque chantier.

## Noter un incident aussitôt

`tools/ci/incident.sh "Titre" --fait "…" --cause "…" --action "…" --etat "…"` écrit l'entrée dans
`design/ci-incidents.pending.md` (local, ignoré par git), sans commit ni PR ; `--fold` la verse ici,
en tête des entrées, dans la PR en cours. `tools/check.sh` n'enregistre pas l'état vérifié tant
que des entrées attendent.

## Délais de garde

Règle : chaque délai vaut au moins trois fois la pire durée mesurée en CI sur un run réussi.
- Le cache froid est compté.
- Pour un test, la pire durée est prise sur toutes les configurations, en parallèle (`-j 4`).

| Quoi | Délai | Pire durée mesurée (2026-11-30, 300 runs) |
|---|---|---|
| Test, par défaut | 120 s | moins de 40 s |
| Test qui déclare `// Délai : N` | N | voir le fichier ; `probability.laws` : 225 s (Sanitizers · Apple Clang) |
| Étape Configuration | 10 min | quelques secondes |
| Étape Compilation | 120 min | 34 min (Release · Apple Clang, cache froid) |
| Étape Tests | 15 min | 4 min (Sanitizers · Apple Clang) |
| Job de compilation (Release, Sanitizers, FMA) | 150 min | 37 min |
| Job Références | 45 min | 12,5 min |
| Petits jobs (Chemins modifiés, Paquet CMake, Synthèse, Publication, autres workflows) | 10 min | 21 s |

Comportement :
- Un test arrivé à son délai échoue en se nommant, et le journal du job est gardé.
- Une étape arrivée à son délai échoue, mais les étapes `if: always()` tournent encore :
  les résumés, et l'enregistrement de ccache, qui sauve une compilation à froid inachevée.
- Le résumé d'un job avertit quand un test dépasse la moitié de son délai : relever son
  `// Délai :` et consigner l'événement ici.

## 2026-12-02 — CI jamais déclenchée sur #143

- **Fait** : la PR #143 (étape 4 de #111), ouverte vers 17 h, n'a reçu que le workflow des PR
  enchaînées ; aucun run « CI », donc aucune Synthèse, et la fusion automatique attendait sans fin.
  Rien dans le commit (pas de `[skip ci]`), ni dans les déclencheurs (`pull_request` sans filtre).
- **Action** : fermeture puis réouverture de la PR (19 h 23) : le run « CI » n'est apparu qu'environ
  cinq minutes plus tard (19 h 28, d'abord en file d'attente, comme celui de #145 ouvert au même
  moment) ; la fermeture a désactivé la fusion automatique, réactivée ensuite.
- **Cause** : probablement un événement `pull_request` perdu ou très retardé côté GitHub.
- **Leçon** : après l'ouverture d'une PR, vérifier qu'un run « CI » existe (`gh run list --branch`) ;
  sinon, fermer et rouvrir, puis réactiver la fusion automatique.
- **État** : contourné.

## 2026-12-02 — `tools/check.sh` : « ninja: warning: premature end of file » (local)

- **Fait** : la vérification FMA locale a signalé un avertissement, et n'a donc pas enregistré
  l'état vérifié. Le seul avertissement venait de ninja (`premature end of file; recovering`),
  aucun du compilateur.
- **Cause** : `.ninja_deps` de `build/check-fma` tronqué, sans doute par une vérification
  précédente interrompue (remise de côté du travail en cours pendant qu'elle tournait).
- **Action** : ninja « récupère » mais garde le fichier tronqué : l'avertissement revenait à chaque
  vérification. Supprimer `build/check-fma/.ninja_deps` (ninja le reconstruit) l'a fait disparaître.
  Ne pas interrompre une vérification en cours.
- **État** : résolu.

## 2026-12-02 — restauration du cache ccache bloquée 45 min (Apple Clang)

- **Où** : PR #124, run 46798514557, job Sanitizers · Apple Clang, étape « ccache (cache) »
  (`actions/cache/restore`).
- **Symptôme** : l'étape démarre et ne finit jamais ; le job échoue au bout de 45 min, avant la
  configuration.
- **Cause** : inconnue (téléchargement du cache figé côté runner macOS).
- **Action** : job relancé ; les étapes de restauration de cache ont un délai de 10 min et
  `continue-on-error` : un cache manquant ne fait que ralentir la compilation.
- **État** : gardé.

## 2026-12-02 — fusion automatique de #119 bloquée (branche en retard)

- **Où** : PR #119, après la fusion de #120.
- **Symptôme** : CI verte, fusion automatique active, mais état `BEHIND` : rien ne part.
- **Cause** : #120, ouverte en parallèle, a été fusionnée la première ; `main` exige une branche à
  jour.
- **Action** : rebase de #119 sur `main` (jamais « Update branch »), nouvelle CI. Leçon : en
  autonomie, ne pas ouvrir une PR indépendante pendant qu'une PR empilée attend sa fusion, ou
  s'attendre à un recalage.
- **État** : clos.

## 2026-12-02 — tests `compile_fail` de mdarray à plus de la moitié de leur délai (Apple Clang)

- **Où** : PR #118, run 46786099105, jobs FMA et Release · Apple Clang (tout testé : CMakeLists.txt
  modifié).
- **Symptôme** : avertissements du résumé : `mdarray.compile_fail.axes` 3 min 09 (délai 5 min),
  `mdarray.compile_fail.expression_array` 1 min 30 et `mdarray.compile_fail.axis` 1 min 27
  (délai 2 min).
- **Cause** : chaque cas d'un test `compile_fail` est une compilation de `<wsl/mdarray>` ;
  Apple Clang sur `macos-26-intel` est le plus lent, et ces tests ne tournent que quand mdarray ou
  l'infrastructure change, d'où des durées absentes du relevé du 2026-11-30.
- **Action** : `// Délai : 600` pour `axes`, `// Délai : 300` pour `axis` et `expression_array`
  (trois fois la pire durée).
- **État** : clos.

## 2026-12-02 — `numbers.rational` au-delà de son délai (Sanitizers)

- **Où** : PR #117, run 46781929580, jobs Sanitizers (GCC 14, Clang 18, Apple Clang), étape Tests.
- **Symptôme** : `numbers.rational` atteint son délai de 120 s sur les trois compilateurs ; 151 s en
  local (ASan + UBSan, `-O1`).
- **Cause** : la division des grands entiers, bit à bit (un tour et des allocations par bit du
  dividende), sur des rationnels venus de doubles quelconques (dénominateurs jusqu'à 2^1074) ;
  le test n'avait été chronométré qu'optimisé, sans sanitizers.
- **Action** : division par l'algorithme D de Knuth (mot par mot), pgcd binaire en place ; test
  ramené de 20 000 à 4 000 tirages : 4 s en local sous sanitizers. Leçon : chronométrer tout
  nouveau test lourd en Debug avec sanitizers avant de pousser (règle des délais : trois fois la
  pire durée).
- **État** : clos (à confirmer au prochain run).

## 2026-12-01 — `git fetch` local bloqué après une fusion

- **Où** : poste local, `git pull` sur `main` juste après la fusion de #112.
- **Symptôme** : `git fetch --update-head-ok -q` sans progrès ni erreur pendant plus de deux
  minutes ; relancé, il a abouti aussitôt.
- **Cause** : inconnue (connexion HTTPS vers GitHub restée ouverte sans données).
- **Action** : relancer avec `-c http.lowSpeedLimit=1000 -c http.lowSpeedTime=20`, qui abandonne
  une connexion figée au lieu d'attendre ; à reprendre dans `tools/clean_branches.sh` si
  l'incident revient.
- **État** : gardé.

## 2026-11-30 — avertissement de setup-uv : cache jamais invalidé

- **Où** : tous les jobs qui installent uv (Release, Sanitizers, FMA, Références), depuis
  l'adoption de `astral-sh/setup-uv`.
- **Symptôme** : l'annotation « No file matched to [**/requirements*.txt, …, **/uv.lock]. The
  cache will never get invalidated ».
- **Cause** :
  - le dépôt n'a ni `pyproject.toml` ni `uv.lock` ;
  - les seules dépendances Python sont mpmath (figé par `cmake/mpmath_version.txt`) et gmpy2,
    installées par `uv run --with`.
- **Action** : `cache-dependency-glob: cmake/mpmath_version.txt`. Le cache de uv change avec la
  version de mpmath.
- **État** : clos.

## 2026-11-30 — délai par défaut trop court pour `probability.exact_rational`

- **Où** : PR #100, run 46510799856, job Sanitizers · Apple Clang, étape Tests.
- **Symptôme** : `probability.exact_rational` a atteint son délai de 120 s
  (`***Timeout 120.42 sec`).
- **Cause** :
  - le relevé des durées par test venait du run hebdomadaire, antérieur à ce test (#93) ;
  - dans les runs de #93 à #97, ce test prenait de 85 à 176 s sur Sanitizers · Apple Clang,
    contre 2 à 15 s ailleurs.
- **Action** : `// Délai : 600`. Pour relever les durées, prendre aussi les runs des PR
  postérieures au dernier run complet.
- **État** : clos.

## 2026-11-30 — téléchargement de ccache refusé (HTTP 618)

- **Où** : PR #100, run 46510067971, job Sanitizers · Clang 18, étape ccache.
- **Symptôme** :
  - `curl: (22) The requested URL returned error: 618` sur l'archive de ccache 4.14.3, servie
    par les releases GitHub ;
  - 618 n'est pas un code HTTP standard ;
  - le job a échoué en 13 s, alors que les huit autres jobs du même run avaient téléchargé la
    même archive.
- **Cause** : défaillance passagère du service de téléchargement de GitHub.
- **Action** : `curl --retry 5 --retry-all-errors --retry-delay 10`.
- **État** : gardé. Si l'incident revient malgré les relances, mettre l'archive en cache
  (`actions/cache`).

## 2026-11-30 — branche locale refusée par `git branch -d` après fusion

- **Où** : `proba/law-modes`, après la fusion de #92.
- **Symptôme** : `git branch -d` refuse la branche (« not fully merged »), alors qu'elle est
  fusionnée dans `main`.
- **Cause** :
  - la référence distante `origin/proba/law-modes` existait encore localement, car elle n'avait
    pas été élaguée après la suppression de la branche par GitHub ;
  - la branche locale l'avait dépassée d'un commit, celui de la fusion ;
  - or `-d` compare la branche à son amont quand celui-ci existe.
- **Action** : `tools/clean_branches.sh` fait d'abord `git fetch --prune`, puis passe
  `git branch -d` sur les branches dont l'amont a disparu (jamais `-D`). La branche a été
  supprimée ainsi.
- **État** : clos.

## 2026-11-30 — job bloqué dans les tests (Release · Apple Clang)

- **Où** : PR #90, run 46469971537, job Release · Apple Clang (`macos-26-intel`), étape Tests.
- **Symptôme** :
  - les tests sont restés en cours 45 min, au lieu de 1 à 2 min d'habitude ;
  - le job n'a été arrêté que par l'annulation due au push suivant ;
  - la compilation, elle, était normale (2 min 35) ;
  - les huit autres jobs étaient verts ;
  - le journal du job annulé n'est pas conservé (`BlobNotFound`), donc le test en cause est
    inconnu.
- **Cause** : inconnue (test bloqué ou runner).
- **Contexte** : le run suivant, sur la branche recalée, était vert ; ses tests ont duré 76 s.
- **Action** :
  - délais de garde partout (section ci-dessus ; le défaut de GitHub est de 6 h) ;
  - pas de relance automatique d'un test arrivé à son délai : elle masquerait le diagnostic.
  Ici, le test bloqué aurait échoué au bout de 2 à 12 min, en se nommant.
- **État** : gardé. S'il revient, l'entrée nommera le test.
