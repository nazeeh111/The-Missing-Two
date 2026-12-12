# What can be reconstructed

The source audit began on 11 December 2026 in New York, before running the
optimizer. This file distinguishes three sources of coordinates.

## The book

[Ericson and Zinoviev, *Codes on Euclidean Spheres*](https://shop.elsevier.com/books/codes-on-euclidean-spheres/ericson/978-0-444-50329-9)
appeared in 2001 as volume 63 of the North-Holland Mathematical Library.
The [contents](https://www.kriso.lt/codes-euclidean-spheres-volume-63-db-9780444503299.html)
place the notation on pp. 452–454 and the dimension-seven and dimension-sixteen
tables on pp. 460–462 and 485–487. I checked the publisher listing, Google
Books catalogues, the accessible Perlego contents, the 1995 reference, later
literature and targeted searches for corrections, errata and alternate tables.
I found no verifiable correction of either disputed entry. Absence of a search
hit is weak evidence.

[Cohn's live preface](https://spherical-codes.org/) reports a description
yielding 78 for a claimed 80 in dimension seven. Its separate note for 1,024
in dimension sixteen reports difficulty reproducing the construction. The
specific pages containing the two original recipes and their claimed
parameters were unavailable. I cannot independently attribute the 78 rows
below to the 80-point book entry, specify its intended angle, or conclude
that the 1,024-point recipe fails. I did not infer the book's threshold
from the modern table. The numerics concern independently identified inputs
after this access check.

For a future primary-source check, record the edition, page and literal code
parameters, then expand the component codes, signs, unions, cosets and
normalizations before any deduplication. Keep the map from labels to rays
and test overlaps between components. If the printed parameter is squared
chordal distance rho on the unit sphere, the cosine is 1 - rho/2. For an
ordinary chord length the square must be taken first. Compare the resulting
angle with the actual pair maximum, then test equality with the public set
by coordinates up to orthogonal equivalence or by a simultaneous relabeling
of the Gram matrix. A discrepancy in cardinality alone does not identify a
particular omission or a pair of repeated labels.

## Two public configurations

The citable source is [H. Cohn, *Table of spherical codes*, DSpace@MIT, 2024](https://dspace.mit.edu/handle/1721.1/153543).
The archive record identifies the dataset. Numerical comparisons here use
the separately dated, mutable coordinate downloads. No 2026 coordinates are
attributed to the 2024 snapshot.

* [Seven dimensions, 78 points](https://spherical-codes.org/data/7/78).
  The table credits [Ericson and Zinoviev (1995)](https://doi.org/10.1109/18.370114)
  and gives polynomial 7x - 3. [Ballinger et al., p. 35 of the preprint](https://arxiv.org/pdf/math/0611451#page=35)
  describe the cross polytope and hemicube. The nearby citation of Table D.7
  concerns the 148-point configuration. The formula in this project regenerates
  the 78 public directions exactly up to row order. The 64 sign rows have
  squared norm 7 before normalization. The other 14 have squared norm 1.
  There are 672 maximizing pairs, all at Hamming distance two in the first
  orbit. Cross products are at most 1/sqrt(7). The squared chordal minimum
  is 8/7 and the angle is arccos(3/7).
* [Sixteen dimensions, 1,024 points](https://spherical-codes.org/data/16/1024).
  Cohn identifies a subcode of a 1,056-point code from the 1995 paper.
  The public rows agree exactly up to order with 16 cyclic translates of the
  seven-position support in the paper here, each carrying 64 signs of even
  parity. All have squared norm 7. The 59,904 contacts split into 10,752
  within blocks and 49,152 across pairs of blocks meeting in three positions.
  The full orthogonal symmetry group consists of the 16 cyclic shifts.
  The binary incidence matrix is invertible, so only the identity sign
  change is even on every block. Changing individual block parities gives
  equivalent configurations. The 32 signed axes can be inserted at once.
  This recovery of the public parent size does not test the separate book claim.

## Repair and independent search

An exact repair specifies which old directions survive. Releasing all rows to
a numerical optimizer removes that guarantee. The signed-axis splits in seven
dimensions require a weaker angle. The eight-dimensional splits preserve the
angle. The three-layer example, its independent numerical starts and the
Sobol starts have no dependency on downloaded coordinates. The 80-point algebraic
construction grew out of a refinement of the initial public file credited
to Vadim Borisov. Its rigid 68-point component led to a separate 81-point
start by splitting a pole. After the core moved, the new 81-point geometry
had three copies of the 24-cell and three triangles. Neither solution
recovers the disputed entry. The [comparison](comparison.md) separates the
three files returned for 80 points and records the independent controls.
