#!/usr/bin/env python3
"""Check the sharp example with integer arithmetic and the Python standard library.

Run python3 example.py. Add --write PATH to save the fifteen images as CSV.
The source rows retain their order, so one can follow a point through the maps.
"""
import argparse
import csv
from itertools import combinations, product
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
FORMS = dict(X=(3, 0), Y=(0, 3), D=(3, -3), U=(1, 1), V=(2, -1), W=(1, -2))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_points(filename):
    with filename.open(encoding="ascii", newline="") as f:
        return [(int(r["x"]), int(r["y"])) for r in csv.DictReader(f)]


def determinant(a, b):
    return a[0]*b[1] - a[1]*b[0]


def check(points, n):
    require(all(0 <= x < n and 0 <= y < n for x,y in points), "outside the grid")
    require(len(set(points)) == len(points), "coincident points")
    index = 0
    for (a,b), (c,d), (x,y) in combinations(points, 3):
        area = (a-x)*(d-y) - (b-y)*(c-x)
        require(area, "collinear triple")
        index = gcd(index, area)
    return index


def canonical(points):
    # A sorted list drops all point labels. In each of eight orientations,
    # slide to both coordinate minima before comparing shapes.
    def candidate(swap, sx, sy):
        transformed = [(sx*p[swap], sy*p[1-swap]) for p in points]
        x0 = min(x for x,y in transformed)
        y0 = min(y for x,y in transformed)
        return tuple(sorted((x-x0, y-y0) for x,y in transformed))
    return min(candidate(*op) for op in product((0,1), (-1,1), (-1,1)))


def construction():
    representatives = [(5,15), (2,6), (17,21), (5,36), (24,29), (24,26), (3,23),
                       (11,27), (4,10), (0,14), (8,9), (7,22), (9,32), (0,26)]
    points = []
    for start in representatives:
        x,y = start
        for _ in range(6):
            points.append((x,y))
            x,y = 37+x-y,x
        require((x,y) == start, "orbit does not close")
    require(check(points,75) == 3 and len(set(points)) == 84, "bad starting set")
    return points


def signatures(points):
    ans = []
    for a,b in FORMS.values():
        raw = [a*x+b*y for x,y in points]
        values = [(z-min(raw))//3 for z in raw]
        width = max(values)
        ans.append((width, abs(2*sum(values) - len(points)*width)))
    require(len(set(ans)) == 6, "signature collision")
    return ans


def images(points):
    rows = {}
    for name, (a,b) in FORMS.items():
        raw = [a*x+b*y for x,y in points]
        t = min(raw)
        require(all((v-t) % 3 == 0 for v in raw), "non-integral image")
        rows[name] = [(v-t)//3 for v in raw]
    for f,g in combinations(FORMS, 2):
        require(determinant(FORMS[f], FORMS[g]), "parallel coordinates")
        yield f+g, list(zip(rows[f], rows[g]))


def verify(points, n, write=None, report=True):
    require(check(points, n) == 3, "wrong source lattice index")
    require(len(points) >= n+2, "outside the density range")
    seen = set()
    indices = []
    for name, board in images(points):
        key = canonical(board)
        require(key not in seen, "equivalent boards")
        seen.add(key)
        index = check(board, n)
        indices.append(index)
        if report:
            print(name, "index", index, "widths", *map(max, zip(*board)))
        if write:
            write.mkdir(parents=True, exist_ok=True)
            with (write/(name+".csv")).open("x", newline="", encoding="ascii") as f:
                out = csv.writer(f, lineterminator="\n")
                out.writerow(["x","y"])
                out.writerows(board)
    require(len(seen) == 15, "expected fifteen images")
    if report:
        print("PASS", n, len(points), "points, 15 distinct shapes")
    return indices


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    large = read_points(HERE/"example.csv")
    require(len(large) == 83, "unexpected example size")
    require(large == construction()[1:], "CSV differs from the orbit description")
    require(signatures(large) == [(74,64), (74,44), (74,20), (44,36), (44,28), (44,8)],
            "83-point signatures")
    require(signatures(large[6:]) == [(74,70), (74,62), (74,8), (43,33), (44,26), (44,18)],
            "77-point signatures")
    verify(large, 75, args.write)
    verify(large[6:], 75)
    small = read_points(HERE/"small.csv")
    require(len(small) == 16, "unexpected small example size")
    verify(small, 14)

