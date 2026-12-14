# How to find a repair at the original angle

A repair of cost $k$ retains all but $k$ of the old **directions**. A different
row order or a positive change of scale has zero cost. In every example
below the target bound is the maximum inner product of the starting code.

To tighten the angle and discard rows, use the
[fixed-row checker](subcodes/README.md). It gives certified counts for both
submitted files and reports a gap when the bounds disagree.

## What reaching 79 or 80 must change

The first three commands let any original directions move within the
stated count. The last keeps all 62 input directions.

~~~sh
python3 edits.py data/base7.csv 80 --moves 16
python3 edits.py data/base7.csv 80 --moves 17 --budget 50
python3 edits.py data/base7.csv 79 --moves 13
python3 edits.py data/near7-62.csv 80
~~~

The commands return **excluded**, **undecided**, **excluded** and
**excluded**. The [component proof](../paper/erasures.tex) requires at
least ten connected omissions in the sign graph. The
[ten-omission proof](../paper/ten.tex) rules out losing just those ten
even with all axes free. The [fixed-axis proof](../paper/orthants.tex)
requires losing one signed axis as well.

The [weighted two-point test](../paper/retained.tex) bounds the mean of a
polynomial over the additions. If its minimum over all possible individual
additions exceeds that bound, the target size is impossible. We use
different weights for signs, pairs of axes, single axes and auxiliary
directions in the empty positions. These weights can vary by harmonic
degree.

| Absent signed axes | Minimum signs absent for 79 | Total at least | Minimum signs absent for 80 | Total at least |
| ---: | ---: | ---: | ---: | ---: |
| 0 | Impossible | — | Impossible | — |
| 1 | 16 | 17 | 21 | 22 |
| 2 | 13 | 15 | 18 | 20 |
| 3 | 11 | 14 | 15 | 18 |
| 4 | 11 | 15 | 13 | 17 |
| 5 | 11 | 16 | 12 | 17 |
| 6 or more | 11 | 17 | 11 | 17 |

The [checker](../src/retained.py) covers the ordered chamber by closed
boxes, tries both parities and allows every choice of the surviving
directions of the specified kinds. Each missing signed axis can account
for at most one new point whose projection onto it exceeds √(5/7).
The calculation also counts pairs of omitted signs at Hamming distance
four and bounds their total imbalance along the unpaired axes.

For 80 points, exactly 17 losses could only be four axes and thirteen
signs, five and twelve, or six and eleven. At size 79, 14 losses require
three axes and eleven signs. None has a known witness here.

### Allowing small movements

A direction is represented if any target point lies within the stated
Euclidean distance on the unit sphere. All counts hold after any common
rotation of the frame. The [displacement proof](../paper/displacement.tex)
gives the following requirements for growth beyond 78.

| Chord radius | Signs with no representative, at least |
| ---: | ---: |
| 1/50 | 4 |
| 1/200 | 6 |
| 1/2500 | 8 |

At radius 1/14336 the stronger sign counts in the first two rows with
missing axes for 79 and the first five for 80 still hold. Use eight as
the default in the other rows. This gives at least **11** and **14**
unrepresented directions in total for the two sizes. Representing
all 48 signs outside a two-coordinate face at radius 1/2500 already
precludes growth past 78.

The [62-point input](../data/near7-62.csv) contains twelve signed axes
and fifty even signs rotated together in the first two coordinates.
The [generator](../src/near_example.py) uses a rational rotation so that
each rotated sign is within 1/14336 of its old position. The twelve
axes stay fixed. The maximum product is exactly 3/7 with 405 contacts.
An 80-point extension would have representatives for at least 50 signs
and 12 axes, exceeding the exclusion threshold of 47 signs with 12 axes.

### Recognizing the frame

The ten-omission calculation uses the same chamber of ordered absolute
coordinates. In the eight exceptional patterns the checker pulls back
face and cap tests through signed permutations. It explicitly handles
boundary equality and checks when a candidate uses up the only point
available at a signed axis. These tests refer to a total of ten sign
omissions. The argument does not require eleven omissions
in a single connected component.

The [frame test](../src/frames.py) identifies seven orthogonal antipodal
pairs even after a rational change of orientation, row permutation and
positive rescaling. With 44 or more sign words it can also recover a
frame from six visible axis lines or from differences occurring at
least four times among the contact pairs. The last line is the orthogonal
complement. Every proposed frame is checked by exact inner products.
The numerical proximity tests use squared integer comparisons in the
standard frame or a recovered frame with equal scales. The program can
miss a useful orientation. Such a miss is never an exclusion.
The procedure applies the sign bounds to both parities.
Required rows split the available graph into components. A component that
cannot contain a tetrahedron or five neighbours of an opposite-parity
word cannot support the necessary change. The tests include a reflection
where the axes have unequal integer lengths before normalization.

## Real completions computed by matching

For a code containing every signed axis and an arbitrary set of normalized
sign rows, the [matching theorem](../paper/rounding.tex) reduces the
continuous completion problem to a finite graph. It applies at the
sign-and-axis threshold in dimensions five, six and seven. Sign rows
may use both parities. The theorem also gives intervals for more general
coordinate restrictions. The structured driver checks that the input
attains its family threshold.

Join two sign words when they differ in one place. An admissible real
completion can be rounded to an independent set in this graph by keeping
all signs and resolving zero coordinates to a common parity. Remove the
old words and their neighbours. A matching with m edges in the remaining
graph rules out at least m of its vertices. The solver supplies an
independent set of exactly the complementary size, certifying optimality
**with the frame and required sign words retained**.

| Input | Target | Minimum losses | Certificate |
| --- | ---: | ---: | --- |
| [18 points](../data/cube7-18.csv) | [68](../data/cube7-68.csv) | 0 | A perfect matching of the 100 available words excludes a 69th point with this input fixed. |
| Same 18 | 69–72 | 1 | The axes remain fixed and one sign is replaced. |
| Same 18 | 73–78 | 2 | Both parities occur twice. At least 59 nonaxis points force just one parity. |
| [36 points](../data/stars7-36.csv) | [61](../data/stars7-61.csv) | 5 | Each replacement gains at most six with the axes retained. |
| [72 points](../data/zero7-72.csv) | 73–78 | 1 | No direct insertion works. Moving the point with a zero coordinate suffices, even with no required rows. |

~~~sh
mkdir -p work
python3 src/repair.py data/cube7-18.csv 68 work/grow68.csv
python3 check.py work/grow68.csv 7 68 --equal 3/7
python3 edits.py data/cube7-18.csv 69
python3 src/repair.py data/stars7-36.csv 61 work/grow61.csv --move-neighbors
python3 src/repair.py data/zero7-72.csv 78 work/zero78.csv --move-neighbors
~~~

For the first four growth problems the structured driver keeps all axes.
The 36-point example comes from seven pairwise distance-four odd words.
The same construction for any one to seven such words gives a code of
size 78 minus six per word. Every gain up to 78 costs the gain divided
by six and rounded up. The [solver](../src/cube.py) also accepts sign
subsets outside this construction. Individual capacity tests take one
matching, while minimizing losses may enumerate many subsets.

## Restoring missing signs

The [76-point test](../data/blocked7-76.csv) starts with the public model.
Remove the two signs `+++++++` and `------+`. Tilt the four signed axes
on coordinates one and two towards the vacancies, as in the
[construction](../src/blockers.py). The first deleted sign now conflicts
with rows 64 and 66. The second conflicts with rows 63 and 65. Every other
old direction is compatible with both.

| Target | Minimum old directions lost | Result |
| --- | ---: | --- |
| 77 | 2 | [One vacancy restored](../data/repair7-77.csv) |
| 78 | 4 | [Both vacancies restored](../data/repair7-78.csv) |

These costs hold even if any old points may change. All three files
have maximum cosine 3/7. The 78-point result is the public row set up to
permutation. No completion of that full set to 80 at the same angle is
asserted.

More generally, mark which of the 64 signs are missing. The rule applies
when these vacancies contain neither all four even signs on a three-bit
face nor five neighbours of any odd sign. The retained signs then force
each other direction to have one of 14 distinct signed-axis labels. Fill
unoccupied labels for free. For the remaining gain, list the old points
that would conflict with each missing sign. Choose enough signs to
minimize the size of the **union** of their conflict sets. Count a shared
blocker only once. Replace those blockers by their own axes and insert the
chosen signs. A search over at most 16,384 subsets of the old nonsign
directions suffices.

The [theorem](../paper/repairs.tex) proves the rule when surviving signs
must stay fixed. It also gives conditions for the same cost to be necessary
when any point can move.

```sh
mkdir -p work
python3 src/repair.py data/blocked7-76.csv 78 work/repaired78.csv --move-neighbors
python3 check.py work/repaired78.csv 7 78 --equal 3/7
```

## Sixteen signs missing

Fix the 48 even words outside the face whose first two signs are both
positive. Keep one further direction proportional to $(L,1,1,1,1,1,1)$,
where $L \ge 30$. All 49 points already have maximum cosine $3/7$.

| Starting directions | Largest size with all 49 fixed | Old points to move to reach 78 |
| --- | ---: | ---: |
| [L = 44](../data/face7-49.csv) | [77](../data/face7-77.csv) | 1 |
| [L = 45](../data/face7-safe49.csv) | [78](../data/face7-78.csv) | 0 |

The [face theorem](../paper/face16.tex) forces all 64 signs at size 78.
Only the all-plus sign can fail the test against the additional point.
It fits exactly when $L\ge 21+6\sqrt{15}$. Moving the additional
point to the first axis always works. For the lower interval this
cost of one is necessary even when all points are allowed to move.

~~~sh
python3 src/face16.py
python3 src/repair.py data/face7-49.csv 77 work/direct77.csv
python3 edits.py data/face7-49.csv 78
python3 src/repair.py data/face7-49.csv 78 work/changed78.csv --move-neighbors
python3 src/repair.py data/face7-safe49.csv 78 work/direct78.csv
python3 check.py work/changed78.csv 7 78 --equal 3/7
python3 check.py work/direct78.csv 7 78 --equal 3/7
~~~

More generally, retain these 48 signs and any compatible extra rows.
To reach 78 remove precisely the nonsign rows conflicting with missing
signs, restore the signs and then fill the free axis labels. With the
48 pinned, the number removed is minimal. The [driver](../src/face16.py)
recognizes the frame from repeated contact differences even if no
coordinate axis appears among the input rows. The tests cover all
168 choices of parity and face and include rational rotations. For
targets below 78 it first tries exact sign and axis additions. A failed
attempt alone does not exclude a different completion.

## Restoring slack rows

For the two 78-point subsets of our new constructions, the driver can
recognize the remaining directions by rational comparison. It requires
an input pair that still attains the completed file's maximum cosine.

```sh
python3 src/repair.py data/orbit7-78.csv 80 work/orbit80.csv
python3 src/repair.py data/cells7-78.csv 81 work/cells81.csv
```

The two inputs have different angles from the public 78. The fixed
68-point threshold example `orbit7-81.csv` serves as a witness for a
different bound. The file for the 81-point comparison is `cells7-81.csv`.

## Arbitrary rational directions

[edits.py](../edits.py) works without a prescribed coordinate frame. It
uses an optional finite proposal pool, followed by a sequence of finer
covers of the unit sphere. The bound is inherited from the input. Each
new point has a set of old neighbours it forces us to remove. A group
must satisfy the angle internally and contribute enough new points to
cover both the deletions and the desired increase.

The algorithm tests cell centres as actual points. A second, more
permissive test allows the worst angular error within the cells. Only
failure of this second test can rule out all real repairs at the requested
cost. The program uses outward rational bounds for the cell radii and
integer comparisons for the products. It handles negative cosines and
required old points. Rows are numbered from one.

```sh
# Five planar points cannot become six with at most one old point moved.
python3 edits.py data/belt2.csv 6 --moves 1

# Two changes suffice. Pinning row 4 makes cost two impossible.
python3 edits.py data/belt2.csv 6 --moves 2 --out work/repaired6.csv
python3 edits.py data/belt2.csv 6 --moves 2 --pin 4

# In three dimensions one replacement suffices to gain two points.
python3 edits.py data/belt3.csv 9 --moves 1 --out work/repaired9.csv
python3 check.py work/repaired9.csv 3 9 --equal 3/5

# Test a finite pool without moving any original direction.
python3 edits.py data/orbit7-78.csv 80 --pool data/orbit7-80.csv --out work/pooled.csv
python3 check.py work/pooled.csv 7 80 --bound 0.452543809122
```

| Status | Exit code | Meaning |
| --- | ---: | --- |
| `repaired` | 0 | Each pair and the permitted losses passed an exact check. |
| `excluded` | 1 | A geometric bound or a finite covering proof excludes every real configuration within the movement limit and pins. |
| Invalid input | 2 | Fix the invocation or data. The program refuses to overwrite an existing output file. |
| `undecided` | 3 | The search reached a resource limit. There is no exclusion. |

With `--pin` give a space-separated list of required input indices.
`--depth` sets the last level, with default 8. `--budget` limits counted
search comparisons and branch visits, with default 5,000,000. It does not
limit the initial geometric tests or final exact audits. The search can grow rapidly
with dimension or movement budget. The structured driver is the practical
choice for the sign families. The program eventually detects infeasibility
with unbounded resources and finds a witness if a solution exists with
strict slack on every pair involving a new point. Exact boundary solutions
can require special directions in the proposal pool.

The two small examples admit independent angle proofs in
[the manuscript](../paper/repairs.tex). The tests check the returned
coordinates, the smallest feasible movement counts, a required label
supplied by an iterator, and the difference between resource exhaustion
and a certificate.
