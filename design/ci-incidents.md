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
  - délai par test de 600 s (`execution.timeout` des presets de test) : un test bloqué échoue
    en se nommant, et le journal est gardé ;
  - délai de 30 min sur l'étape Tests ;
  - délai de 60 min sur les jobs de compilation, et de 30 min sur Références et Paquet CMake.
    Le défaut de GitHub est de 6 h.
  - Pas de relance automatique d'un test arrivé à son délai : elle masquerait le diagnostic.
- **État** : gardé. S'il revient, l'entrée nommera le test.
