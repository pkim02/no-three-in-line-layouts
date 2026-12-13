#!/usr/bin/env python3
"""Check the 75-square line covers for the six-direction, index-three case.

Every candidate point needs one million units of line weight. A no-three
subset uses each line at most twice. All arithmetic is integral.
"""
import csv
from collections import defaultdict
from pathlib import Path

UNIT = 10**6
FORMS = "XYDUVW"


def validate(path):
    tables = defaultdict(dict)
    with path.open(encoding="ascii", newline="") as f:
        for row in csv.DictReader(f):
            a, k = int(row["upper"]), int(row["residue"])
            i, z = FORMS.index(row["form"]), int(row["level"])
            weight = int(row["weight"])
            key = (i,z)
            q = tables[a,k]
            if weight <= 0 or key in q or len(row["form"]) != 1:
                raise ValueError("invalid entry")
            q[key] = weight
    wanted = {(a,k) for a in range(37,75) for k in (0,2)}
    if set(tables) != wanted:
        raise ValueError("incorrect family of hexagons")
    total = 0
    max_bound = (0,0,0)
    for (a,k), q in sorted(tables.items()):
        bound = 2*sum(q.values())
        if bound >= 97*UNIT:
            raise ValueError(f"weak bound at {a}, {k}")
        max_bound = max(max_bound, (bound,a,k))
        for x in range(75):
            for y in range(75):
                if (x+y)%3 != k or not a-74 <= x-y <= a:
                    continue
                total += 1
                vals = (x,y,x-y,x+y,2*x-y,x-2*y)
                load = sum(q.get((i,z),0) for i,z in enumerate(vals))
                if load < UNIT:
                    raise ValueError(f"uncovered point {x}, {y} at {a}, {k}")
    b,a,k = max_bound
    print(f"PASS {len(wanted)} regions, {total} site checks")
    print(f"Largest upper bound {b}/{UNIT} at a={a}, k={k}. Every size is at most 96.")


if __name__ == "__main__":
    validate(Path(__file__).with_name("hexagons.csv"))

