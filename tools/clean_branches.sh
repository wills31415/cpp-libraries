#!/usr/bin/env bash
# Nettoyage des branches locales après fusion : élague les références distantes supprimées
# (GitHub efface la branche d'une PR fusionnée), puis supprime par `git branch -d` les
# branches locales dont l'amont a disparu. Sans élagage, `-d` compare la branche à une
# référence distante périmée et peut la refuser (journal des incidents, 2026-11-30).
# Jamais `-D` : une branche que `-d` refuse est signalée, à examiner à la main.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

git fetch --prune --quiet origin
current=$(git branch --show-current)
status=0
while IFS=' ' read -r branch track; do
    [[ "$track" == "[gone]" ]] || continue
    if [[ "$branch" == "$current" ]]; then
        echo "garde $branch : c'est la branche courante (passer sur main d'abord)" >&2
        status=1
    elif ! git branch -d "$branch"; then
        echo "garde $branch : non fusionnée dans $current, à examiner" >&2
        status=1
    fi
done < <(git for-each-ref --format='%(refname:short) %(upstream:track)' refs/heads)
exit "$status"
