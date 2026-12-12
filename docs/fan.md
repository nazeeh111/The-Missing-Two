# A finite certificate for the next point

For old unit directions u_i put H(x) = max_i x·u_i. One further point with
cosine at most s is possible exactly when min H on the unit sphere is at most s.
If the origin is in the interior of the convex hull, this minimum is its
centered inradius. For two additions one also needs mutual compatibility.
The simultaneous sign and axis constructions settle that second test in the
families discussed in the paper.

## Why the lower certificate works

Write B_i for nonzero integer representatives and let b be the largest row
length. Take a list of d-element subsets I. Each matrix B_I of rows in increasing
index order must have nonzero determinant. Every (d-1)-subset that occurs must
occur twice, with opposite induced orientations. An occurrence deleting row j
has sign (-1)^j times the determinant sign, with j starting at zero.

These tests imply that the positive cones cover every direction for d at
least two. The two cones on any shared ridge have their extra vectors on
opposite sides of the ridge span, by expanding determinants in the common
row order. Thus their union contains a neighborhood of the relative interior
of the ridge. The union of all cones is closed. If some direction lay outside,
a generic polygonal path from an interior point to that open complement
could avoid the finitely many faces of codimension at least two. Its first
exit could be neither in a cone interior nor through a ridge. This is a
contradiction. Cones may overlap and need not be true hull facets.

Solve B_I h = 1 over the rationals. If x is a unit vector in this cone, write
x = sum lambda_i B_i with lambda_i nonnegative. Then
sum lambda_i = x·h <= ||h||. Taking the inner product with x gives
1 <= H(x) b ||h||, using H(x)>0 from this same positive combination.
Take the smallest 1/(b ||h||) over the list. The direction of the minimizing
cell's h also gives an upper witness by direct pairwise evaluation. All
products, orientation signs, linear solves and final squared comparisons are
checked with integers. The bound holds independently of the floating hull
program.

## Handling near degeneracy

The public 79-row hull as initially triangulated failed an exact orientation
test. Its rejected fan is not used. The --nudge 7 option in src/fan.py
applies a deterministic small integer perturbation, then equalizes radii
to high precision with integer square roots. For each original and surrogate
row it bounds the squared chord by 2 minus twice their dot divided by an
upper-rounded product of lengths (the dot must be positive). A rational
upward square-root bound gives a common displacement epsilon. For every
unit x the two support maxima differ by at most epsilon by Cauchy–Schwarz.
The program subtracts this error from the lower endpoint and adds it to
the upper endpoint. The reported exclusion concerns the original file.
The initial public 80-row file is checked without perturbation. The
second and third 80-row downloads, the numerical 80 and the 32-place algebraic 80
use the same `--nudge 7` option as the public 79. The two weighted lists
in the 68-point proof use the common index list `transition.gz` with the
scalings and perturbation specified in `src/transition.py`.

For the three-frame component the weighted list also includes five cap
centres. Its 12,716 cones and 44,506 paired ridges certify an inradius
greater than 1.0037 for the perturbed rows. The margin pays for the
perturbation and variation over the parameter box. The [five-cap proof](../paper/fivecaps.tex)
shows that each cap can contribute at most one point of a completion and
establishes the different thresholds for the poles.

The compressed files contain strictly increasing lists of 1-based row
indices, one cone per line, in lexicographic order. All the project
examples can be verified offline. The four public-file audits (79 and
all three versions of 80) require their corresponding pinned inputs. The arXiv
archive uses the same index lists as uncompressed text in `anc/data/fans/`.
Generating a new fan with `--build` requires SciPy.
