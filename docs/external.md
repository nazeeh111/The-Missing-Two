# External control, December 12, 2026

This control was designed after the main experiment and geometric
reconstruction. It is a separate comparison with
[Vahteristo's released solver](https://github.com/ilmari99/Spherical-code-solver/tree/faba465090df138bd9945aef7671fd1078f2132c).
It can neither change the original protocol nor turn retrospective work into a
prediction.

The external solver uses its published per-instance fit and its default
deterministic, unscrambled Sobol start. The eight perturbation seeds are
0 through 7 at both (7,80) and (8,146). A wrapper stops it at 20,000
objective and analytic gradient evaluations, including the initial
optimization at inverse temperature 100 and all line searches. Each size
therefore has the same evaluation budget as one arm in the initial
experiment. There are no constraints, warm starts, restarts from our
endpoints or post-processing in this control.

An external observer measures the normalized peak on every charged iterate
and retains the best, as in the main experiment. It never supplies these
measurements to the optimizer. The solver also makes separate peak checks
for its own bookkeeping. The timings include these checks and the extra
observer work. Generating the starting directions is timed separately. The
comparison matches full objective and gradient calls. Wall time, matrix
operations, trajectories, solver tolerances and historical fitting costs
need not match. The numerical libraries are the same as in our other runs,
with slightly newer patch versions than the solver's own environment.

Use a clean checkout in an isolated environment to reproduce the control.

```sh
git clone https://github.com/ilmari99/Spherical-code-solver.git work/vahteristo
git -C work/vahteristo checkout --detach faba465090df138bd9945aef7671fd1078f2132c
python3 -B src/tuned.py
```

The third-party checkout and raw run logs stay under the ignored directory
`work/`. This test uses a gradient count in place of the paper's wall clock
budget. It is a test of this implementation and protocol on two instances.

## Measured results

| Dimension, size | Best | Median | Search CPU, s | Start CPU, s | Separate solver peak checks |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7, 80 | 0.453888011937 | 0.457360048168 | 88.162 | 0.163 | 1,245 |
| 8, 146 | 0.488337202511 | 0.489967311212 | 171.268 | 0.206 | 2,494 |

Each row used 160,000 full evaluations. The first row improves on the
best independent Sobol run of the original solver. The second beats
the angle-preserving split at cosine 0.5, while the public 146-point file
remains better. All [sixteen exact endpoint scores](../results/tuned.csv),
[coordinates](../results/tuned/) and [500-call checkpoints](../results/tuned-trace.csv)
are archived. To check the stored files use `python3 src/controls.py`.
After a new numerical run, use
`python3 src/controls.py --from-runs work/tuned --results work/rebuilt-tuned`
to score and audit its outputs separately.
