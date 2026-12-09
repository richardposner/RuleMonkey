#!/usr/bin/env python3
"""Write NFsim's v21 TASEP model scaled to N codons, as BNGL (issue #177).

v21 (validate/basicModels/v21.bngl in RuleWorld/nfsim, and
tests/models/nfsim_basicmodels/v21.bngl here) has ribosomes moving along one
mRNA of 10 codons: one mRNA component and one elongation rule per codon.
This writes the same model with N codons, 100 ribosomes and v21's rate
constants, the polymer whose cost per event grew with the number of rules
in the first comment on #124.  With --copies C it holds C mRNAs and 100*C
ribosomes, and the total initiation rate is C times v21's, so that each
mRNA initiates as often as in v21.

Usage:
  event_trace_v21.py N OUT.bngl [--copies C]
then write its XML with BNG2.pl (the file ends in writeXML()).
"""

from __future__ import annotations

import sys
from pathlib import Path


def v21_bngl(n: int, copies: int = 1) -> str:
    if n < 2 or copies < 1:
        raise ValueError("need at least 2 codons and 1 copy")
    sites = ",".join(f"p{i}" for i in range(1, n))
    lines = [
        f"# v21 at {n} codons, {copies} copies (harness/event_trace_v21.py, issue #177)",
        "begin model",
        "begin parameters",
        f"  k_init     {copies}",
        "  k_elong    1",
        "  k_term     1",
        f"  n_mrna_0   {copies}",
        f"  n_ribo_0   {100 * copies}",
        "end parameters",
        "begin molecule types",
        f"  mrna(p0~free~blocked,{sites})",
        "  ribosome(asite)",
        "end molecule types",
        "begin species",
        f"  mrna(p0~free,{sites})   n_mrna_0",
        "  ribosome(asite)   n_ribo_0",
        "end species",
        "begin observables",
        "  Molecules rib_elong ribosome(asite!1).mrna(p1,p2!1)",
        "  Molecules rib_bound ribosome(asite!+)",
        "end observables",
        "begin reaction rules",
        "  initiate: ribosome(asite) + mrna(p0~free) -> ribosome(asite!1).mrna(p0~blocked!1) k_init TotalRate",
        "  elongate_1: ribosome(asite!1).mrna(p0~blocked!1,p1) -> ribosome(asite!1).mrna(p0~free,p1!1) k_elong",
    ]
    for i in range(2, n):
        lines.append(
            f"  elongate_{i}: ribosome(asite!1).mrna(p{i - 1}!1,p{i}) -> "
            f"ribosome(asite!1).mrna(p{i - 1},p{i}!1) k_elong"
        )
    lines += [
        f"  terminate: ribosome(asite!1).mrna(p{n - 1}!1) -> ribosome(asite) + mrna(p{n - 1}) k_term",
        "end reaction rules",
        "end model",
        "writeXML()",
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str]) -> int:
    copies = 1
    if len(argv) == 5 and argv[3] == "--copies":
        copies = int(argv[4])
    elif len(argv) != 3:
        print(__doc__)
        return 2
    Path(argv[2]).write_text(v21_bngl(int(argv[1]), copies))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
