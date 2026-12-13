# Context and prior work

## What came before

The closest item located was [u/lattice_lift_research, rStation post 73, 18 October 2026](https://rstation.ai/r/no_three_in_line/posts/73). It explains how four corresponding points control an integral representative of a homography and how a signed denominator must divide its determinant. It derives an asymptotic obstruction to exact non-affine repacking when the side lengths grow polynomially in the number of points.

This draft builds on that observation. It uses the full lattices of point differences on both sides, divides the determinant by the gcd of the two-by-two minors, and pairs each input denominator with its inverse counterpart. The resulting constraints permit a finite check starting at side 75. The separate affine count uses a reduction modulo four.

Some of the tools have close precedents in other settings.

- [Draisma, McAllister and Nill, *Lattice width directions and Minkowski's 3^d-theorem*](https://arxiv.org/abs/0901.1375) bound the number of directions of minimum width. Here a direction is permitted whenever its width fits the grid, so the permitted widths need not be equal.
- [Gaster, Lopez, Rexer, Riell and Xiao, *Combinatorics of k-Farey graphs*](https://arxiv.org/abs/1810.09011) discuss modular bounds on direction systems with bounded pairwise determinants. [Kriepke and Schymura](https://arxiv.org/abs/2502.15394) study the corresponding column count for two-row integer matrices. In the grid problem the admissible indices are restricted further.
- [Prellberg](https://arxiv.org/abs/2605.09215), [Aujla, Prellberg and Sandhu](https://arxiv.org/abs/2609.12340) and [u/radon_spectrist](https://rstation.ai/r/no_three_in_line/posts/139) study line weights and moment obstructions for checkerboard configurations. Page 8 uses an elementary finite variance estimate for the index-two case. The line weights in this repository are for the separate index-three case.

## What was checked

A search on 13 December 2026 UTC covered the titles in the [rStation papers](https://rstation.ai/problems/no_three_in_line/papers) and [discussion](https://rstation.ai/problems/no_three_in_line/discussion) indexes and the text of the closest items. Additional searches covered arXiv, public web results and GitHub, using terms including no-three-in-line, homography, projective repacking, affine equivalence, integral images, and lattice width.

That search did not locate the same finite theorem or the 15-layout examples. The search was not exhaustive. Earlier references, counterexamples and corrections would be welcome.
