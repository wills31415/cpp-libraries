#!/usr/bin/env python3
"""Valeurs de référence des fonctions (elementary_functions, special_functions), une famille à la fois.

    uv run --no-project --with mpmath --with gmpy2 python \
        tools/elementary_functions/function_references.py FAMILLE FICHIER

FAMILLE : un module de tools/elementary_functions/references/ (exponential, logarithm,
trigonometric…), qui définit arrays() ; CMake engendre chaque famille dans le dossier de build et
ne recalcule que celles dont le module, ou un module partagé (common, exact, parameters),
change. Non versionnées.
"""

import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage : function_references.py FAMILLE FICHIER")
    from references.common import run
    family, output = sys.argv[1:]
    run(family, importlib.import_module(f"references.{family}").arrays, output)
