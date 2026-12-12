# An unrestricted bound in seven dimensions

The public 78 points attain cosine 3/7. The [three-point certificate](../paper/threepoint.tex)
excludes 85 points and hence every larger size at this cosine. It places the
maximum size between **78 and 84**, with no restriction on which original
points survive. It does not settle existence for sizes 79 through 84.

## Verifying the bound

All inputs needed for the proof are in the repository. Use Python 3.10 or
later with its standard library.

~~~sh
python3 -B src/gridcheck.py
python3 -B src/threepoint.py
python3 -B src/threepoint.py --direct
~~~

The [588 integers](../data/upper7-85.txt) specify a target size, degree parameter,
26 nonnegative scalar weights and fourteen positive definite matrices of orders
14 down to 1. Every matrix is stored by rows of its upper triangle. The
[checker](../src/threepoint.py) tests positivity with rational Schur
complements. No feasibility tolerances or optimizer output flags enter
the proof.

For each triple use the three pair products as coordinates. The polynomial
in the paper has a nonnegative sum over ordered distinct triples in any
putative 85-point code. This uses the addition formula for spherical
harmonics, both in the original space and in the orthogonal complement
of the first point. Diagonal terms of the projected sums account for
the factor of 83 on the off-diagonal terms. The method draws on
[Bachoc and Vallentin](https://doi.org/10.1090/S0894-0347-07-00589-9).

The same polynomial is strictly negative at every allowed triple. The
proof covers the continuous domain by closed boxes. On each accepted box
the checker finds that adding a suitable nonnegative multiple of the
Gram determinant makes every Bernstein coefficient strictly negative.
Feasible triples have nonnegative Gram determinant, so the original
polynomial must also be negative there.

| Verification | Result |
| --- | --- |
| [Independent polynomial evaluation](../src/gridcheck.py) | 19,683 grid points, in 3,654 classes under permutation |
| Full degree 26 in all three variables | 4,250 accepted boxes through depth 11 |
| Degree 13 with rigorously bounded univariate parts | 5,623 accepted boxes through depth 11 |

The grid check compares explicit formulas with the constructed Bernstein
arrays. The polynomial degrees make these evaluations sufficient for
identity testing. The two subdivision runs prove the sign between grid
points. Both runs use the same input integers.

The [elementary two-point bound](../src/global_bound.py) gives 87 using a
single degree-nine polynomial. We make no claim that this three-point bound is the
best known or that the three-point relaxation is solved optimally.

## Finding the polynomial

The proof and the search can be repeated separately. The optional
[search program](../src/find_bound.py) requires NumPy. The checked run
used NumPy 2.5.5. The following command needs a fresh output filename.

~~~sh
mkdir -p work
python3 -B src/find_bound.py work/another-upper.txt
python3 -B src/gridcheck.py work/another-upper.txt
~~~

We minimized an upper bound for one third of the cyclic polynomial on a
finite selection of triples, using nonnegative scalar weights and positive
semidefinite matrix variables. The sum of the scalar weights and matrix
traces was bounded by one. The numerical search uses logarithmic barriers,
Cholesky changes of variables and Newton steps. During discovery we added
points where the trial polynomial was largest, using the triangle
inequalities for the three angles and their perimeter bound of twice pi.
We also tested the polynomial on boxes, then searched the undecided
regions for missed maxima. This step found positive values even after
the numerical searches on a grid had suggested a strictly negative peak.

The file [upper-support85.txt](../results/upper-support85.txt) contains the
1,278 triples retained for the last fit. The program restarts the fit on
these points. It multiplies the coefficients by 10 to the fourteenth
power, rounds to integers and adds twice each block's order to its
diagonal. A fresh fit is allowed to differ from the pinned coefficients.
The program finishes by checking the proposed integers on the full domain.
An unsuccessful numerical fit or a failed sign test would give no lower
bound on feasible sizes. These calculations are separate from the matched
searches for coordinates.

## Smaller example

For a quicker rehearsal, [upper7.txt](../data/upper7.txt) contains an
earlier certificate excluding size 86 at degree parameter 9. The same
checker accepts 1,178 boxes with the speedup and 919 at full degree.
The `--small` search uses the earlier [492 triples](../results/upper-support.txt).

~~~sh
python3 -B src/threepoint.py data/upper7.txt
python3 -B src/threepoint.py data/upper7.txt --direct
python3 -B src/find_bound.py --small work/another-small.txt
~~~
