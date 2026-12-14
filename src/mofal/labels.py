"""Chemical labels for figures: digits that count atoms are written as subscripts.

``chem("Fe4 bcu")`` gives ``"Fe$_4$ bcu"`` and ``chem("F4-BDC")`` gives ``"F$_4$-BDC"``, so
that the cluster Fe4 and the linker F4-BDC cannot be mistaken for each other in a figure.
Only labels of nodes, linkers and formulas should be passed: names such as MOF-5 are left
alone, but D3 or GFN1 would be changed.
"""
from __future__ import annotations

import re

_FORMULA_PART = re.compile(r"(\)|[A-Z][a-z]?)(\d+)")


def chem(label: str) -> str:
    """Mathtext version of a node, linker or formula label."""
    words = []
    for word in str(label).split(" "):
        if "$" not in word and re.fullmatch(r"(?:\(?[A-Z][a-z]?\d*\)?\d*)+(?:-[A-Za-z0-9]+)*[,;:]?", word) and not re.match(r"(MOF|IRMOF)-", word):
            head, *tail = word.split("-")
            head = _FORMULA_PART.sub(lambda m: f"{m.group(1)}$_{{{m.group(2)}}}$", head)
            word = "-".join([head, *tail])
        words.append(word)
    return " ".join(words)
