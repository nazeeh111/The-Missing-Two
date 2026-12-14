# The Missing Two

How many points can you add to a spherical code without losing its minimum
angle? Which old points must move to make room?

[Paper](output/pdf/paper.pdf) · [LaTeX](paper/main.tex) · [Repair guide](docs/repairs.md) · [Independent checker](exact80.py) · [Dated comparison](docs/comparison.md) · [Submission files](submission/README.md)

## Two constructions in seven dimensions

The smaller the maximum inner product, the larger the minimum angle.
Both constructions improve the public coordinate files checked on
**December 12, 2026**. On December 14, [Cohn’s table](https://spherical-codes.org/)
listed both constructions and linked this repository. The listed coordinates
match the release at double precision. Their active components are locally rigid. No
claim of global optimality or priority follows from these comparisons.

| Points | Certified directions | Maximum cosine, rounded up | Minimum angle | Active points and contacts in the algebraic code |
| ---: | --- | ---: | ---: | ---: |
| 80 | [orbit7-80.csv](data/orbit7-80.csv) | 0.452543809122 | 63.09299039° | 68 and 586 |
| 81 | [cells7-81.csv](data/cells7-81.csv) | 0.452920537141 | 63.06878245° | 78 and 627 |

The 80-point search started from Vadim Borisov’s public coordinates.
Seven symmetry orbits lead to [23 polynomial equations](src/algebraic.py).
Keeping those 68 active points fixed, a thirteenth addition first fits
at cosine 0.45460795668770… . The [witness at this threshold](data/orbit7-81.csv)
suggested a way to improve the angle by moving the core as well.

That change led to the 81-point solution. Its [13 equations](src/cells81.py)
describe three copies of the 24-cell and three equilateral triangles.
The last triangle can be added to the [78 active points](data/cells7-78.csv)
without changing the angle. The two local optimality theorems concern
the exact algebraic codes. The normalized decimal directions have separate
integer certificates.

## The original question

The [public 78-point configuration](https://spherical-codes.org/data/7/78)
has 64 even sign vectors and 14 signed coordinate axes. Its maximum
inner product is exactly **3/7**, so the minimum angle is about
**64.62306647°**. Neither new code attains that angle.

**At least 14 original directions must change to reach 79 points.
At least 17 must change to reach 80.** These are necessary costs.
It remains open whether either size can attain $3/7$.

Any enlargement loses a signed axis and at least eleven signs. At
least ten of the omissions lie in one connected set in the sign graph,
containing a tetrahedron or five neighbours of an odd sign. A
[weighted bound](paper/retained.tex) strengthens this count and
allows small movements. For 80 points, at least 14 of the 78
directions have no point within chord distance $1/14336$, in every
orientation. The [repair guide](docs/repairs.md) gives the full tradeoff.

Even 16 sign omissions can be insufficient. Fix two coordinates and
prescribe a sign in each. Retain just the 48 signs outside that face.
[Every 78-point completion](paper/face16.tex) must restore all 16
omitted signs, and no larger code is possible. This holds with all
axes free. A [worked example](docs/repairs.md#sixteen-signs-missing)
shows the exact transition from one necessary move to direct insertion.

| What stays fixed | Cosine needed for 80 points |
| --- | --- |
| All 78 public directions | Exactly $1/\sqrt{13-4\sqrt7}$ |
| The 64 signs | Exactly $\sqrt{13}/7$ |
| The 14 signed axes | Greater than 0.43183. The threshold is unknown here. |
| No restriction | Strictly between 0.419 and 0.452543809122. The optimum is unknown. |

An [exact three-point certificate](docs/global.md) gives
**$78\le A(7,3/7)\le84$** for unrestricted codes. The best possible
minimum angle is between 63.09299039° and 65.22853061° at size 80
and between 63.06878245° and 65.11489487° at size 81. Both intervals
include the 78-point angle. The [historical audit](docs/history.md)
explains why we cannot identify the public code, or its angle, with
the disputed 80-point entry in Ericson and Zinoviev’s 2001 book.

## Check the files

Python 3.10 or later with the standard library suffices. The first three
commands use integer polarization to check 3,003, 3,160 and 3,240 pairs.
The first also verifies the two orbits and the exact cosine $3/7$.

```sh
python3 exact80.py --size 78
python3 exact80.py
python3 exact80.py --size 81
python3 check.py data/base7.csv 7 78 --equal 3/7
python3 check.py data/orbit7-80.csv 7 80 --bound 0.452543809122 --unit-tolerance 1e-28
python3 check.py data/cells7-81.csv 7 81 --bound 0.452920537141 --unit-tolerance 1e-28
python3 src/threepoint.py
python3 src/thresholds.py
python3 src/retained.py --row 6
python3 package.py --check
```

For a complete audit run `python3 -Bu verify.py`. It checks all coordinate
files, algebraic roots, rigidity bounds, cone covers, finite incidence
calculations and archived solver endpoints. The full harmonic calculation
visits 5,172,562 terminal boxes and can be slow in Python. The
[reproduction guide](docs/reproduce.md) explains how to accelerate this
step with C++17, check the external files and rebuild the paper.

## Which submitted rows can stay at 3/7?

The exact decimal directions give a second way to measure the gap.
At most **27 of 80** and **30 of 81** can stay together at the public
78-point angle. Both counts are attainable by deletion alone. As the
angle relaxes, the first maximum jumps straight from 27 to 29.

```sh
python3 subcode.py data/orbit7-80.csv --bound 3/7
python3 subcode.py data/cells7-81.csv --bound 3/7 --verify docs/subcodes/cells7-81.json
```

The [short proofs](docs/subcodes/README.md) give exact threshold pairs,
witnesses and bounds for nearby directions. This follow-up concerns
fixed input rows. Extending the witnesses back to full size remains open.

## Try a repair

The [repair guide](docs/repairs.md) covers a minimum-cost rule for
obstructed signs, an exact reduction of real completions to
[bipartite matching](paper/rounding.tex), and a [general search](edits.py)
for rational directions.
A cost counts old directions displaced. The general search reports a
witness, a proved exclusion or an inconclusive result.

```sh
# Any 16 original directions may change. The bound rules out every choice.
python3 edits.py data/base7.csv 80 --moves 16

# A small relative rotation of 50 signs also leaves too little room.
python3 edits.py data/near7-62.csv 80

# A 50-edge matching certifies this extension is as large as possible.
python3 src/repair.py data/cube7-18.csv 68 matched68.csv

# Exactly four old neighbours must move to reach 78 at cosine 3/7.
python3 src/repair.py data/blocked7-76.csv 78 repaired78.csv --move-neighbors
python3 check.py repaired78.csv 7 78 --equal 3/7

# The second 78-point component has three openings at its own angle.
python3 edits.py data/cells7-78.csv 81 --pool data/cells7-81.csv --out repaired81.csv
python3 check.py repaired81.csv 7 81 --bound 0.452920537141

# The dimension-eight prediction needs two changes at 60 degrees.
python3 src/repair.py data/base8.csv 146 repaired146.csv --move-axes

# Restore all 32 axes of the known 16-dimensional parent.
python3 src/repair.py data/core16.csv 1056 completed.csv
python3 check.py completed.csv 16 1056 --equal 3/7
```

Each output row is divided by its own length. A token `a:b` denotes
$a+b\sqrt D$ for the reported $D$. The command
`python3 src/repair.py data/base7.csv 80 out.csv` reports the fixed-core
obstruction in dimension seven.

## Other exact completion results

| Retained set | Result |
| --- | --- |
| All 14 axes and any subset of sign words in dimension seven | A matching gives the exact completion capacity, allowing real new directions. From 73 points onward the nonaxis labels must have a common parity. |
| All 64 signs in dimension seven | Capacity 78 from $3/7$ up to but excluding $\sqrt{13}/7$, then 92 at equality. |
| New 78-point three-frame component | Capacity 81, then 82 and 83 at two [sharp thresholds](paper/fivecaps.tex). The formula extends to nearby parameters. |
| 128 signs and any retained axes in dimension eight | With $r$ missing signed axes including $p$ opposite pairs, capacity $144-r+\max(2r,\binom{r}{2}-p)$ at cosine $1/2$. |
| 16 cyclic sign blocks in dimension sixteen | Capacity 1,056 from $3/7$ up to but excluding $2/\sqrt{21}$, then 1,280 at equality. |

The [dimension-eight and dimension-sixteen predictions](docs/prediction.md)
preceded the original unrestricted runs. The [81-point prediction](docs/polar-protocol.md)
was a separate follow-up. The 1,024-row formula reproduces the public
subcode of a known 1,056-point configuration. The distinct book claim
remains unverified.

The reference dataset is [Henry Cohn, *Table of spherical codes*, DSpace@MIT](https://dspace.mit.edu/handle/1721.1/153543).
The [comparison](docs/comparison.md) records three different versions
served for 80 points. The repository excludes scans, downloaded coordinate
files, third-party solver code and private material.
