# Reproducing the results

## Independent checks

Start in a clean clone. Python 3.10 or later with its standard library is
enough for the geometry. The integer inputs are directions. Divide each row
by its own positive length. No tolerance enters the angular comparisons.

```sh
python3 -B check.py data/base7.csv 7 78 --equal 3/7
python3 -B exact80.py
python3 -B check.py data/orbit7-80.csv 7 80 --bound 0.452543809122 --unit-tolerance 1e-28
python3 -B quadratic.py
python3 -B verify.py
python3 -B package.py --check
```

* `check.py` uses exact rational dot products, signed squares and integer
  square roots. Two positive multiples count as a duplicate. Antipodes
  count as distinct. The optional tolerance checks raw squared lengths
  before normalization.
* `exact80.py` uses its own decimal parser, integer scaling and squared
  distances. It imports no project code. Its first argument may also be a
  text file extracted from the table ZIP.
* `quadratic.py` uses pairs of integers for a real quadratic field.
  Its `CASES` dictionary specifies file, size, dimension, radicand and
  exact squared maximum. A token `a:b` means a + b times the positive
  square root of that radicand. In `split8.csv`, for example, it is 3.
* `verify.py` also runs negative controls, recounts every coordinate
  file, checks the finite geometric certificates and re-scores the 35
  distinct exported optimization endpoints. The complete run performs
  millions of exact integer comparisons. Use `python3 -Bu verify.py` to
  follow progress. A successful run ends with `PASS`.
* `package.py --check` compares the contents of the release archives with
  the allowed inputs, audits the table file inside its ZIP and verifies
  the release digests. It creates an isolated extraction under `work/`.

## Public comparison

The public files are excluded from the repository. The following download
checks the pinned content hashes before saving. For the 80-point comparison
alone add `--only80` to the first command. A changed, inaccessible or
rate-limited reference does not falsify a standalone certificate.

```sh
python3 -B src/references.py --fetch
python3 -Bu verify.py --references work/private
```

The second command uses the same local files for two independent comparison
tasks. It matches the 7-dimensional and 16-dimensional sign models to the
public rows up to permutation, and compares normalized maxima for the new
80 points and the specified reference. It also verifies the insertion
bounds for the 79- and 80-point reference sets. See [the audit](history.md)
and [comparison](comparison.md) for attribution and dates.

For a mirror of the raw inputs, use names of the form `live-7-80.csv`
and set `--references` to its path. Canonical hashing trims outer whitespace
per nonblank line, preserves all coordinate tokens and writes one LF per
row. The table's 2024 archive identifies the dataset. The live files may
differ from that snapshot.

## Construction, repair and proof

[The repair driver](../src/repair.py) accepts rational rows aligned with
the specified coordinate frames. It removes positive scaling but preserves
orientations. It refuses to overwrite its output or to enlarge a subset
whose present angle is stricter than the proposed family bound. A message
that a case is undecided is a limitation of this routine.

```sh
mkdir -p work
python3 -B src/repair.py data/orbit7-78.csv 80 work/restored.csv
cmp work/restored.csv data/orbit7-80.csv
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
| Fixed axes and binary neighbourhoods | `orthants.py` |
| Missing signs | `erasures.py` uses clipping, `hyperplanes.py` reads the printed table and solves by direct intersection |
| Sixteen-dimensional blocks | `incidence.py` checks the incidence argument, `printed.py` reads the printed lists |
| Algebraic core and twelve additions | `orbit.py`, `algebraic.py` |
| Positive weights and local optimality | `rigidity.py` |
| Thirteenth addition | `transition.py` uses the same cone indices with two different lists of vectors |
| Fixed decimal input | `fan.py` verifies both orientation and integer normal equations |
| Elementary global upper bound | `global_bound.py` |

The following generators rewrite the corresponding files in `data/`.
Use them on a clean checkout to compare the regenerated formulas.

```sh
python3 -B src/build.py
python3 -B src/blocks.py
python3 -B src/layers.py
python3 -B src/algebraic.py --write
python3 -B src/materialize.py --write
git diff --exit-code -- data
```

The algebraic solver uses a floating-point proposal converted to rationals
before any proof step. It checks the residual exactly. The 32-place
coordinate files are numerical presentations and are separately certified
as rational directions. The paper's local bound concerns the exact core.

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
It uses public files in `work/private/`. Without public files one can
run `python3 src/benchmark.py --arms sobol split` or just the independent
layer search. The two supplementary groups have their own score table.
To reproduce the subsequent polishing and insertion experiments, run

```sh
python3 src/polish.py work/runs/7-public-7.csv work/runs/7-split-0.csv work/layer-runs/80-7.csv --out work/polished
python3 src/holes.py work/private/live-7-79.csv --out work/from79.csv
```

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
