# Fifteen layouts for the same points

[Research note (PDF)](paper/fifteen.pdf) · [Interactive viewer](atlas.html) · [Points](example.csv) · [Related work](RELATED.md)

The same set of 83 dots on a 75 × 75 grid has **15 different layouts** under projective transformations. The count identifies rotations and reflections of the square and translations. It ignores the labels on the dots.

**Theorem in this draft.** On an $n\times n$ grid with $n\ge75$, let $S$ consist of at least $n+2$ lattice points with no three collinear. Every nonsingular real projective map taking $S$ back into the grid is affine. There are at most 15 inequivalent images of $S$. Two examples attain 15 on the 75 × 75 grid with 77 and 83 points.

This result bounds the number of images of a fixed set. The question of placing 149 or 150 points on the 75 × 75 grid remains separate.

## See the examples

Download and open [atlas.html](atlas.html) in a browser. It runs offline. Pick a dot and a pair of coordinates to see how the dot moves. The check button compares all 15 shapes and tests every triple using integer determinants. The 16-point example illustrates the affine construction below the side-length threshold of the projective theorem.

The 83-point set is generated from fourteen short orbits with one point removed. For each point $(x,y)$ choose any two of

$$x,\quad y,\quad x-y,\quad (x+y)/3,\quad (2x-y)/3,\quad (x-2y)/3.$$

Subtract each coordinate's minimum on the set. All six coordinates now have integral values. Page 3 gives a short proof that each unordered pair produces a different shape.

## Check the result

Run from this directory with Python 3.10 or later and a C++20 compiler. The first three checks need only their standard libraries.

~~~sh
python3 example.py
python3 hexagons.py
c++ -O3 -std=c++20 verify.cpp -o verify
./verify
~~~

- **Attainment.** [example.py](example.py) generates the 84-point parent, checks every triple, tests the coordinate signatures and compares the full unlabelled sets in all eight orientations. It also checks [small.csv](small.csv). To save the 15 images of the 83-point example as CSV files, run `python3 example.py --write images` with an unused directory name.
- **Denser subsets.** [hexagons.py](hexagons.py) checks [integer line weights](hexagons.csv) for all 76 auxiliary regions on page 8. This step supports the improved ceiling at 97 points. The main theorem is independent of this refinement.
- **Projective transformations.** [verify.cpp](verify.cpp) enumerates the 1,518 possible pairs of arithmetic parameters after the proof's initial reductions. [cover.hpp](cover.hpp) proposes weights with a numerical routine and then verifies the covering inequalities using integers. [support.hpp](support.hpp) checks the final candidate sites. A successful run ends with `VERIFIED 0`. The shorter command `./verify 75 75` checks side 75 on its own.

A reference run used 26,176 interval tests. It reached 3,236 triples of parameters and side length requiring direction bounds. Search statistics may differ if the numerical routine proposes a different valid cover. A nonzero exit status leaves the computation unverified.

## Replay from integer weights

An optional second implementation uses Python, NumPy and a different C++ program for the final site enumeration. It checks all side lengths individually up to the divisor ceiling and uses the supplied integer weights. The first checker can generate new weights in an unused file.

~~~sh
c++ -O3 -std=c++20 replay/literal.cpp -o replay/literal
python3 replay/audit.py
./verify --hints other-weights.txt
python3 replay/audit.py other-weights.txt
~~~

The second implementation should finish with a line beginning `VERIFIED 1518`. See [the replay notes](replay/README.md) for the file format. A replay rechecks the finite inequalities. A reader must still check the mathematical reductions in the note.

## Scope and status

This is a computer-assisted research draft, open to review. OpenAI Codex assisted with the search, proof, code and writing. The two checkers share mathematical ideas and some data. They do not constitute peer review or a formalization. [Related work](RELATED.md) describes the earlier divisor argument and other relevant results. No priority claim is made.
