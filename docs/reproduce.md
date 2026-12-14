# Reproducing the results

## Independent checks

Start in a clean clone. Python 3.10 or later with its standard library is
enough for the geometry. The integer inputs are directions. Divide each row
by its own positive length. No tolerance enters the angular comparisons.

```sh
python3 -B check.py data/base7.csv 7 78 --equal 3/7
python3 -B exact80.py --size 78
python3 -B exact80.py
python3 -B exact80.py --size 81
python3 -B check.py data/cells7-81.csv 7 81 --bound 0.452920537141 --unit-tolerance 1e-28
python3 -B check.py data/orbit7-80.csv 7 80 --bound 0.452543809122 --unit-tolerance 1e-28
python3 -B quadratic.py
python3 -B src/degrees.py
python3 -B src/gridcheck.py
python3 -B src/threepoint.py
python3 -B src/thresholds.py
python3 -B src/retained.py --row 6
python3 -Bu verify.py
python3 -B package.py --check
```

* `check.py` uses exact rational dot products, signed squares and integer
  square roots. Two positive multiples count as a duplicate. Antipodes
  count as distinct. The optional tolerance checks raw squared lengths
  before normalization.
* `exact80.py` uses its own decimal parser, integer scaling and squared
  distances. It imports no project code. With `--size 78` it accepts the
  public integer sign and axis format in any order and requires 672 contacts
  at cosine 3/7. For sizes 80 and 81 it checks the strict twelve-place upper
  bounds and the raw squared norms to within 1e-14. Its input may also be a
  text file extracted from the table ZIP. Supply `--size 81` for the second file.
* `quadratic.py` uses pairs of integers for a real quadratic field.
  Its `CASES` dictionary specifies file, size, dimension, radicand and
  exact squared maximum. A token `a:b` means a + b times the positive
  square root of that radicand. In `split8.csv`, for example, it is 3.
* `src/degrees.py` uses rational enclosures for pi and cosine to
  certify the angles in degrees. By default it checks the four stored
  reference pairs. Pass `work/private` to check matching source files too.
* `verify.py` also runs negative controls, recounts every coordinate
  file and checks the finite geometric certificates. It audits 120 trials,
  re-scores 35 original endpoints, 16 external solver outputs and 18
  follow-up endpoints, and checks the polar refinement. Unchanged public
  starts have hashes and scores only. The complete run performs
  millions of exact integer comparisons. Use `python3 -Bu verify.py` to
  follow progress. A successful run ends with `PASS`.
* `package.py --check` checks the complete gzip member and tar end markers,
  compares the archived sources with the allowed inputs, audits both
  table files inside the ZIP and verifies the release digests. It creates
  an isolated extraction under `work/`.
* The [fixed-row proofs](subcodes/README.md) are a separate follow-up in
  the repository. To check both jumps, the movement margins and small
  exhaustive examples, run `python3 -B -m unittest discover -s tests -p test_subcode.py`.

## Checking the movement bounds

The full run includes all fourteen rows of [weights7.txt](../data/weights7.txt).
Row 6 alone uses 54,242 terminal boxes. The fourteen rows use 5,172,562.
The standard-library checker can take a long time. To accelerate the
subdivision, compile the included C++17 implementation and name that
executable explicitly. Run either the standalone test or the full audit.

~~~sh
mkdir -p work
c++ -std=c++17 -O3 src/boxes.cpp -o work/boxes
python3 -Bu src/retained.py --box-checker work/boxes
python3 -Bu verify.py --box-checker work/boxes
~~~

Python still computes all polynomial coefficients, the upper bounds on
the means and the lower endpoint tables with integer or rational arithmetic.
The C++ program uses the same subdivision rules. Each square root is
checked between adjacent integer squares. Both paths must reproduce the
printed thresholds and counts for each row. To inspect the input passed
to the executable use `python3 src/retained.py --export`. No executable
is bundled. Use only a binary you trust.

To rerun the unit tests use `python3 -B -m unittest discover -s tests`.
The tests include a rotated 62-point case, incompatible pins and examples
where the correct result is undecided.

## Public comparison

The public files are excluded from the repository. The following download
checks the historical hashes or identifies a double-precision copy of
the release before saving. For the 80-point comparison
alone add `--only80` to the first command. A changed, inaccessible or
rate-limited reference does not falsify a standalone certificate.

```sh
python3 -B src/references.py --fetch
python3 -Bu verify.py --references work/private
```

Add `--box-checker work/boxes` to the second command to use the compiled
checker. The second command uses the same local files for two independent comparison
tasks. It matches the 7-dimensional and 16-dimensional sign models to the
public rows up to permutation, and compares normalized maxima for the new
80 and 81 against the available references. It also verifies the insertion
bounds for the 79- and 80-point reference sets. See [the audit](history.md)
and [comparison](comparison.md) for attribution and dates.

For a mirror of the raw inputs, use names of the form `live-7-80.csv`
and set `--references` to its path. Canonical hashing trims outer whitespace
per nonblank line, preserves all coordinate tokens and writes one LF per
row. The table's 2024 archive identifies the dataset. The live files may
differ from that snapshot. The downloader recognizes three historical 80-point hashes
and stores them as `live-7-80.csv` (initial), `late-7-80.csv` (second)
and `dec12-7-80.csv` (third). Each file suffices for its own comparison.
Place all three in the same directory to verify every comparison. The December 14 downloads match the release after conversion to double precision.
The downloader stores those separately as `table-7-80.csv` and `table-7-81.csv`,
checks the exact normalized bounds on their decimal tokens, and excludes them
from the historical improvement count. The benchmark requires the original
input files.
Both submitted codes and the stored scalar comparisons can be checked
offline. Confirming that the witness rows belong to the original files
requires those files.

## Construction, repair and proof

See [repair examples](repairs.md) for the 76-to-78 rule and the
arbitrary-dimensional search with required rows and certified exclusions.

[The repair driver](../src/repair.py) accepts rational rows aligned with
the specified coordinate frames. It also recognizes a rationally rotated
seven-dimensional signed frame with sign words, or 48 signs outside a
two-coordinate face without any of the axes. It removes positive scaling but preserves
orientations. It refuses to overwrite its output or to enlarge a subset
whose present angle is stricter than the proposed family bound. A message
that a case is undecided is a limitation of this routine.

```sh
mkdir -p work
python3 -B src/repair.py data/orbit7-78.csv 80 work/restored.csv
cmp work/restored.csv data/orbit7-80.csv
python3 -B src/repair.py data/cells7-78.csv 81 work/three-frames.csv
cmp work/three-frames.csv data/cells7-81.csv
python3 -B src/repair.py data/base8.csv 146 work/repaired.csv --move-axes
python3 -B src/repair.py data/core16.csv 1056 work/completed.csv
python3 -B check.py work/completed.csv 16 1056 --equal 3/7
```

The eight-dimensional driver selects the fewest signed axes needed
with the signs fixed. It chooses vacancies to minimize the number of
opposite pairs at a given size. Multiple selections can be optimal.
`src/curve.py` verifies all vacancy sets. To check the particular output,
use the emitted radicand with the quadratic checker.

```sh
python3 -B -c "from quadratic import check; print(len(check('work/repaired.csv',146,8,3,1,4)))"
```

| Part of the proof | Programs in `src/` |
| --- | --- |
| Fixed axes and binary neighbourhoods | `orthants.py`, `prefix.py` |
| Sign rounding and minimum-cost repairs | `cube.py` checks matchings, `frames.py` transports rational solutions and tests required rows |
| Missing signs | `erasures.py` uses clipping, `hyperplanes.py` reads the printed table and solves by direct intersection |
| Sixteen-dimensional blocks | `incidence.py` checks the incidence argument, `printed.py` reads the printed lists, `block_group.py` reproduces the symmetry calculation |
| Algebraic core and twelve additions | `orbit.py`, `algebraic.py` |
| Three frames and a triangle | `cells81.py`, `data/parameters81.txt` at the project root |
| Positive weights, symmetry and local optimality | `rigidity.py`, `symmetry81.py` |
| Five caps for the 78-point component | `completion81.py` |
| Thirteenth addition | `transition.py` uses the same cone indices with two different lists of vectors |
| Fixed decimal input | `fan.py` verifies both orientation and integer normal equations |
| [Ten sign omissions](../paper/ten.tex) | `ten.py` checks the incidences and eight separate covers |
| Sixteen vacancies in a face and a tilted direction | `face16.py` |
| Movement and missing representatives | `robust.py`, `retained.py`, optional `boxes.cpp` |
| Fixed-size bounds at 80 and 81 | `thresholds.py` |
| Elementary two-point upper bound of 87 | `global_bound.py` |
| [Three-point upper bound of 84](global.md) | `threepoint.py`, `gridcheck.py` |

The following generators rewrite the corresponding files in `data/`.
Use them on a clean checkout to compare the regenerated formulas.

```sh
python3 -B src/build.py
python3 -B src/cube.py
python3 -B src/blockers.py
python3 -B src/blocks.py
python3 -B src/block_group.py
python3 -B src/layers.py
python3 -B src/near_example.py
python3 -B src/face16.py --write
python3 -B src/algebraic.py --write
python3 -B src/materialize.py --write
python3 -B src/cells81.py --write
python3 -B src/completion81.py --write
git diff --exit-code -- data
```

The algebraic solver uses a floating-point proposal converted to rationals
before any proof step. It checks the residual exactly. The 32-place
coordinate files are numerical presentations and are separately certified
as rational directions. The local bounds apply to the exact algebraic cores.

## Optional numerical experiments

The matched search used Python 3.12, NumPy 2.5.5 and SciPy 1.18.1. Use
an isolated environment with those dependencies to reproduce the solver.
Each run limits the numerical libraries to one thread. Floating-point
line searches can diverge across systems, even with identical seeds.
CPU times and trajectories are observations. They are unnecessary for
the existence or nonexistence proofs.

```sh
python3 src/benchmark.py
python3 src/score.py work/runs work/matched
python3 src/benchmark.py --dimensions 7 --arms public --seeds 8 9 10 11 12 13 14 15 --out work/additional
python3 src/explore.py
python3 src/archive_runs.py --out work/rebuilt-results
```

The first command checks its gradient and runs all 48 matched trials.
It uses public files in `work/private/`. The original 80-point control
needs the initial Borisov file as `live-7-80.csv`. Do not silently substitute
the later version for it. Without public files one can
run `python3 src/benchmark.py --arms sobol split` or just the independent
layer search. The two supplementary groups have their own score table.
To reproduce the subsequent polishing and insertion experiments, run

```sh
python3 src/polish.py work/runs/7-public-7.csv work/runs/7-split-0.csv work/layer-runs/80-7.csv --out work/polished
python3 src/holes.py work/private/live-7-79.csv --out work/from79.csv
```

See [the external comparison](external.md) for the 16 runs of the
published solver. To repeat the 81-point refinement and its 24 anneals,
then eight runs each from the second and third 80-point files, use

```sh
python3 src/polar.py
python3 src/symmetric.py
python3 src/polar_trials.py
mkdir -p work/updated
cp work/private/late-7-80.csv work/updated/live-7-80.csv
python3 src/benchmark.py --arms public --dimensions 7 --public work/updated --out work/updated-runs
mkdir -p work/dec12
cp work/private/dec12-7-80.csv work/dec12/live-7-80.csv
python3 src/benchmark.py --public work/dec12 --dimensions 7 --arms public --out work/dec12-runs
python3 src/followup.py --work work --out work/rebuilt-followup
```

The last command expects the reported pattern of exported trials, including
the seed 2 improvements of the second and third 80-point references. Other numerical
trajectories can fail this regression check. To verify only the stored
follow-up evidence, use `python3 src/followup.py`.

Polishing, selecting cone indices and solving the polynomial system all
occur outside the matched budget. For example, to regenerate and immediately
test a proposed set of cones, use

```sh
python3 src/fan.py data/orbit7-80.csv work/orbit.gz --nudge 7 --build --exclude 0.47787155
```

A different hull triangulation may fail verification. Only an accepted
cover implies a bound. See [the cone proof](fan.md).

## Paper and archives

Run `python3 -B package.py` with pdfLaTeX on PATH. It creates a source
archive, extracts it in a new directory and compiles `main.tex` there
three times with shell escape disabled. All checks use the submitted
source. To compare the rebuilt PDF byte for byte in the same TeX
environment, run `python3 -B package.py --check --rebuild`. Other TeX
distributions may produce different PDF bytes. The checked edition used
TeX Live 2026. The manuscript has no external bibliography build step.
See the [submission instructions](../submission/README.md).
