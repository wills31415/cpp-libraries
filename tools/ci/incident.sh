#!/usr/bin/env bash
# Journal immédiat des incidents de la CI et du circuit (design/ci-incidents.md, règle des
# incidents) : une entrée s'écrit dès qu'on remarque l'événement, sans commit ni PR, dans un
# fichier local ignoré par git ; la PR suivante la verse dans design/ci-incidents.md.
#
#   tools/ci/incident.sh "Titre" --fait "…" [--cause "…"] [--action "…"] [--etat "…"]
#   tools/ci/incident.sh --list     # les entrées en attente
#   tools/ci/incident.sh --fold     # les verser en tête de design/ci-incidents.md, puis vider
#
# tools/check.sh refuse d'enregistrer l'état vérifié tant que des entrées attendent : on ne pousse
# pas en les oubliant.
set -euo pipefail
root=$(git rev-parse --show-toplevel)
pending="$root/design/ci-incidents.pending.md"
journal="$root/design/ci-incidents.md"

case "${1:-}" in
    --list)
        [[ -s "$pending" ]] && cat "$pending" || echo "Aucun incident en attente."
        exit 0
        ;;
    --fold)
        if [[ ! -s "$pending" ]]; then
            echo "Aucun incident en attente."
            exit 0
        fi
        python3 - "$journal" "$pending" <<'PY'
import sys
journal, pending = sys.argv[1], sys.argv[2]
text = open(journal, encoding="utf-8").read()
entries = open(pending, encoding="utf-8").read().strip() + "\n\n"
lines = text.split("\n")
# Les entrées sont rangées de la plus récente à la plus ancienne, après les sections générales :
# insérer avant la première entrée datée.
index = next((i for i, l in enumerate(lines) if l.startswith("## 20")), len(lines))
lines[index:index] = entries.rstrip("\n").split("\n") + [""]
open(journal, "w", encoding="utf-8").write("\n".join(lines))
PY
        : > "$pending"
        echo "Incidents versés dans design/ci-incidents.md."
        exit 0
        ;;
    "" | -*)
        echo "usage : tools/ci/incident.sh \"Titre\" --fait \"…\" [--cause …] [--action …] [--etat …] | --list | --fold" >&2
        exit 2
        ;;
esac

title=$1
shift
fait="" cause="à déterminer" action="à décider" etat="ouvert"
while (($#)); do
    case "$1" in
        --fait) fait=$2; shift 2 ;;
        --cause) cause=$2; shift 2 ;;
        --action) action=$2; shift 2 ;;
        --etat) etat=$2; shift 2 ;;
        *) echo "option inconnue : $1" >&2; exit 2 ;;
    esac
done
[[ -n "$fait" ]] || { echo "il faut --fait" >&2; exit 2; }
{
    printf '## %s — %s\n\n' "$(date +%Y-%m-%d)" "$title"
    printf -- '- **Fait** : %s\n' "$fait"
    printf -- '- **Cause** : %s\n' "$cause"
    printf -- '- **Action** : %s\n' "$action"
    printf -- '- **État** : %s\n\n' "$etat"
} >> "$pending"
echo "Incident noté (en attente) : $title"
