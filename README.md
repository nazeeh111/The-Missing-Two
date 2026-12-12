# The Missing Two

How many points can you add to a spherical code without losing its minimum
angle? The answer changes when you allow some of the original points to move.

[Paper](output/pdf/paper.pdf) · [LaTeX](paper/main.tex) · [80 points in seven dimensions](data/orbit7-80.csv) · [Independent checker](exact80.py) · [Dated comparison](docs/comparison.md) · [Submission files](submission/README.md)

## The seven-dimensional problem

The [public 78-point configuration](https://spherical-codes.org/data/7/78)
has 64 even sign vectors and 14 signed coordinate axes. Its maximum inner
product is exactly **3/7**, so the minimum angle is about **64.62306647°**.
To grow at that angle, at least nine signs must change in one connected
part of the contact graph. This remains true if all 14 axes can move.
At least one axis must also move, even if every sign is allowed to change.

| What stays fixed in dimension seven | Cosine needed for 80 points |
| --- | --- |
| All 78 public directions | $1/\sqrt{13-4\sqrt7}$ |
| The 64 signs only | $\sqrt{13}/7$ |
| The 14 signed axes only | Greater than 0.43183. The exact threshold is unknown. |
| No restriction | A construction below 0.45255. The optimum is unknown. |

**A separate 80-point construction** attains a maximum inner product of
$0.4525438091213157486\ldots$ and improves the normalized coordinates
attributed to Vadim Borisov in the live table checked on December 12, 2026.
A numerical search starting from that file revealed seven symmetric sets
of points. A system of 23 polynomials now specifies an exact 68-point
component, to which twelve points can be added together. The code is locally
optimal, with slack in those twelve positions. The [decimal directions](data/orbit7-80.csv)
have a separate integer certificate. The local theorem concerns the exact
algebraic code.

A [degree-nine linear programming bound](src/global_bound.py) gives
$78\le A(7,3/7)\le87$ for unrestricted codes. Whether 80 points can
attain that angle remains open in this work.
The [source audit](docs/history.md) explains why neither public configuration
is identified with a disputed entry in the 2001 book.

## Check it

Python 3.10 or later suffices for the mathematical checks. Run from a clean
checkout. The first command verifies all 3,160 pairs by integer polarization.

```sh
python3 exact80.py
python3 check.py data/base7.csv 7 78 --equal 3/7
python3 check.py data/orbit7-80.csv 7 80 --bound 0.452543809122 --unit-tolerance 1e-28
python3 verify.py
```

The last command also checks the two polytope enumerations, the algebraic
root, local rigidity, the full set of eight-dimensional vacancies, the
sixteen-dimensional constructions and the certificates for the thirteenth
addition. It takes longer than the stand-alone angle check.
[Reproduction instructions](docs/reproduce.md) cover the public comparison,
searches and paper build.

## Try a repair

The command reads comma-separated directions and writes a new file. Each
output row is divided by its positive Euclidean length. A token `a:b`
means $a+b\sqrt D$ for the reported $D$.

```sh
# The new 78-row subcode has two certified openings at its own angle.
python3 src/repair.py data/orbit7-78.csv 80 restored.csv
python3 exact80.py restored.csv

# At 60 degrees, two old points must move to gain two in this example.
python3 src/repair.py data/base8.csv 146 repaired.csv --move-axes

# Restore all 32 axes of the known 16-dimensional parent.
python3 src/repair.py data/core16.csv 1056 completed.csv
python3 check.py completed.csv 16 1056 --equal 3/7
```

For the original model, `python3 src/repair.py data/base7.csv 80 out.csv`
returns the proved fixed-core obstruction. The generic [hole search](src/holes.py)
is a numerical proposal method. A failed search alone proves nothing.

## The completion thresholds

| Retained set | Result | Supporting files |
| --- | --- | --- |
| 64 even signs in dimension seven | Maximum size 78 from $3/7$ up to but excluding $\sqrt{13}/7$, then 92 at equality | [Splits](src/build.py), [movement certificate](src/erasures.py) |
| New 68-point component | Maximum size 80 from its own cosine up to but excluding $\sigma$, then 81 at $\sigma=0.45460795668770\ldots$ | [Algebraic model](src/orbit.py), [two covers](src/transition.py) |
| 128 signs and any retained axes in dimension eight | With $r$ missing signed axes including $p$ opposite pairs, maximum size $144-r+\max(2r,\binom{r}{2}-p)$ at cosine $1/2$ | [Construction and audit](src/curve.py) |
| 16 cyclic blocks of 64 signs in dimension sixteen | Maximum size 1,056 from $3/7$ up to but excluding $2/\sqrt{21}$, then 1,280 at equality | [Blocks](src/blocks.py), [incidence proof](src/incidence.py) |

These are completion bounds for specified subsets. The most direct positive
repair at the original minimum angle in this study is the
[144-to-146 construction](data/split8.csv) predicted in the [test protocol](docs/prediction.md).

The reference dataset is [Henry Cohn, *Table of spherical codes*, DSpace@MIT](https://dspace.mit.edu/handle/1721.1/153543).
The paper cites the earlier constructions, the numerical methods and related
rigidity work. No scans, privately obtained source materials or downloaded
coordinate files are redistributed.
