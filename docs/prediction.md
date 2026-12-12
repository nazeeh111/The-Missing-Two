# Prospective test, 2026-12-11 (New York)

The independent variable is the ambient dimension of a parity code with signed axes.
This protocol is committed after checking the formulas and public table and before
any unrestricted search. The prediction concerns feasibility and edit count. It
is neither a blind prediction of the table nor a new record claim.

* In dimension seven, keeping the 64 even signs permits at most 78 points
  at cosine 3/7, even with arbitrary changes to the other 14 points.
  At sqrt(13)/7 a signed-axis replacement becomes possible.
* In dimension eight, the 128 signs already have cosine 1/2. Two descendants of
  a signed axis can be sqrt(3)/2 along that axis and plus or minus 1/2 along
  another. This gives 146 from 144 at the same minimum angle by relocating two
  old points and adding two. Prediction for the edit test: a single relocation
  cannot give 146. The previously known 240-point root configuration is a
  positive control for feasibility with a larger change.
* The current 16-dimensional 1024-row file appears to use 16 separate
  seven-coordinate sign blocks. I predict that their 32 unused signed axes can
  all be filled at 3/7 and that the resulting regular block configuration
  cannot accept even one more point while fixed. The table explicitly mentions
  the known size 1056. This is a test of saturation, independent of the
  unresolved 2001 book entry.

## Numerical comparison

Use the same unrestricted normalized pairwise log-sum-exp continuation,
limited-memory BFGS and repeated perturbed anneals for all starts at each of
(7,80) and (8,146). Include the explicit split, independent space-filling
starts and a separate warm start at the public coordinates. Use at least
eight independently seeded runs per arm and at least 10,000 complete objective
and gradient evaluations per run. Count line searches. Report initialization
cost separately, CPU time, all final scores, best values and medians. Archive
the best independent directions as decimals for exact rechecking. A moved
numerical endpoint is not a certificate of any original point being retained.
Strict comparisons must use normalized coordinates, with the exact symbolic
code checked separately. A success against a specific file would not establish
a current global record.
