# How to find a repair at the original angle

A repair of cost $k$ retains all but $k$ of the old **directions**. A different
row order or a positive change of scale has zero cost. In every example
below the target bound is the maximum inner product of the starting code.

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
| `excluded` | 1 | The finite covering proof excludes every real configuration within this movement limit and these pins. |
| Invalid input | 2 | Fix the invocation or data. The program refuses to overwrite an existing output file. |
| `undecided` | 3 | The search reached a resource limit. There is no exclusion. |

With `--pin` give a space-separated list of required input indices.
`--depth` sets the last level, with default 8. `--budget` limits counted
search comparisons and branch visits, with default 5,000,000. It does not
limit the initial and final exact audits. The search can grow rapidly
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
