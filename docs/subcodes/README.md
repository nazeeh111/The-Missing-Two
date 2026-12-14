# Which submitted directions can stay?

Take the **exact decimal rows**, normalize each to unit length and ask how many
can remain together at the [public 78-point angle](https://spherical-codes.org/data/7/78).
Write $M(s)$ for the largest subset with every pairwise dot product at most $s$.
Removing rows is the only allowed operation.

| Fixed input | $M(3/7)$ | Must delete | First increase at the cosine of | New maximum at equality |
| --- | ---: | ---: | --- | ---: |
| [80 rows](../../data/orbit7-80.csv) · [proof](orbit7-80.json) | 27 | 53 | rows 65 and 77 | 29 |
| [81 rows](../../data/cells7-81.csv) · [proof](cells7-81.json) | 30 | 51 | rows 69 and 78 | 31 |

The first jump skips 28. In the 80-row file keep rows **33–48, 69–78 and 80**.
At the first increase, add **65 and 66**. In the 81-row file a witness
at $3/7$ is **49–75 and 79–81**. Its 31-row successor uses a different subset.

These are finite statements about two CSV files. They leave open whether
79 or 80 directions in seven dimensions can attain $3/7$. The witnesses
carry no guarantee of extension. See the [repair guide](../repairs.md)
for growth at a starting code's own angle. This follow-up is separate
from the [archived paper](../../output/pdf/paper.pdf) and its ancillary files.

## Replay or export a witness

Run from the repository root with Python 3.10 or later. No packages or
external solver are required. Every index is one-based.

```sh
python3 subcode.py data/orbit7-80.csv --bound 3/7 --verify docs/subcodes/orbit7-80.json
python3 subcode.py data/cells7-81.csv --bound 3/7 --verify docs/subcodes/cells7-81.json
python3 subcode.py data/base7.csv --bound 3/7
```

The control retains all 78 rows. To check the first witness independently
with integer dot products, use a fresh output name.

```sh
mkdir -p work
python3 subcode.py data/orbit7-80.csv --bound 3/7 --out work/kept27.csv
python3 check.py work/kept27.csv 7 27 --bound 3/7
python3 subcode.py data/orbit7-80.csv --bound 3/7 --json --out-after work/kept29.csv
```

The last command prints the exact `first.signed_square`. Pass that fraction
to `python3 check.py work/kept29.csv 7 29 --signed-square FRACTION`.
The first increase for the 81-row input is especially easy to miss. Its
threshold and the full input maximum have identical 31-place enclosures.

| Cosine | Lower endpoint, rounded down at 36 decimal places |
| --- | --- |
| First increase for 80 | 0.429568143364069498549794589209467502 |
| First increase for 81 | 0.452920537140078576212038949126636850 |
| Maximum for 81 | 0.452920537140078576212038949126641741 |

Thresholds are defined by **row pairs**, never by these displayed digits.
The tiny gap depends on rounding of the submitted coordinates. No claim
about this gap for the algebraic configuration follows.

## Why the counts and jumps are exact

Each JSON proof binds the raw input bytes by SHA-256 and the target as
a reduced rational. There are two short checks in each section.

1. Every pair of rows in `keep` meets the bound. This proves a lower bound.
2. The `blocks` partition all input rows exactly once. Within a block,
   **every pair** exceeds the bound, so at most one row can be retained
   from each block. This proves an upper bound.

In `at`, the number of blocks equals the number of retained rows. Let
$\\tau$ be the **smallest cosine of any pair inside a block**. The same
partition proves the upper bound for every $3/7 \\le s < \\tau$. The same
retained rows still fit. At $s=\\tau$ a formerly forbidden pair can coexist.
The `after` section supplies a larger witness and a matching new partition
at equality. Together these prove the first increase and its exact size.

The [generator](../../subcode.py) uses integer dot products. Replay skips
search and obtains twice the dot product by subtracting squared distance
from the sum of the squared lengths. Comparing $c|c|$ for normalized
cosines $c$ preserves signs, order and ties with rational arithmetic.
In particular, replay never trusts a supplied count or rounded threshold.

## What if the rows can move a little?

In any code meeting $3/7$, at most **27** rows of the 80-row input have
a code point within chord distance $1/2100$. At most **30** rows of the
81-row input have one within $1/83$. Both bounds hold in every common
orientation. Both counts are attained by the displayed subsets.

To see this, let $r$ be the stated radius. The original rows have
pairwise cosines below $1/2$, so their chord distances exceed one and
their radius-$r$ balls are disjoint. If rows $x,y$ are both represented
nearby, choose their distinct nearby unit points $u,v$. Then

$$
x\\cdot y \\le u\\cdot v + \\lVert x-u\\rVert + \\lVert y-v\\rVert
\\le 3/7 + 2r < \\tau.
$$

The last strict inequality follows from each exact defining pair.
Thus no block contains two represented rows.
[Tests](../../tests/test_subcode.py) verify both margins exactly.

## Other inputs and inconclusive results

Supply distinct nonzero rational CSV rows of a common dimension of at
least two. Positive rescaling preserves angles. Antipodes are distinct.
Use `--bound=-1/2` for a negative fractional cutoff. Save the proof with
`--certificate FILE`, replay with `--verify FILE` and add `--json` for
a summary. Exports preserve source row order and values using LF line
endings. Existing output files are never overwritten.

The search takes a [minimum-degree independent set](https://www.cse.iitm.ac.in/~meghana/CS6841-JN2023/ReadingList/GreedyIS.pdf)
and tries to partition the conflicts into cliques. This is the coloring
bound used in [maximum-clique algorithms](https://arxiv.org/abs/1207.4616)
on the complementary graph. It starts a block at each retained vertex,
then places the row with the fewest available blocks. The heuristic
affects which proofs are found. The two checks above determine validity.

Pair storage is quadratic. The greedy partition can take cubic work
per threshold, so use modest inputs. Search makes at most 16 threshold
refinements by default. Set `--steps 0` for the original count alone.

| Exit | Interpretation |
| --- | --- |
| 0 | Exact count at the target. A null `first` means all rows fit or the first increase remains unproved. |
| 2 | Invalid input, rejected certificate or output error. |
| 3 | Certified lower and upper bounds differ. A saved witness still fits. |

For example, the five planar rows $(10,0),(3,9),(-8,6),(-8,-6),(3,-9)$
at zero form a five-cycle of conflicts. Two rows fit but three blocks
are needed. More threshold refinements cannot close this gap.
