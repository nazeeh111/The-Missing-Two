# Coordinate comparison, December 14, 2026

Smaller maximum inner product means a larger minimum angle. The citable
source is [Cohn’s DSpace dataset](https://dspace.mit.edu/handle/1721.1/153543).
The comparison files came from the [live table](https://spherical-codes.org/).
We obtained reference files on December 11–12 in New York and checked
the 79-, 80- and 81-point entries again on December 12.

## December 14 update

[Cohn’s table](https://spherical-codes.org/) now credits Nazeeh Abdul-Hadi
and links this repository for both entries. All 560 coordinates for
[80 points](https://spherical-codes.org/data/7/80) and 567 for
[81 points](https://spherical-codes.org/data/7/81) match the corresponding
release values in row order after conversion to binary64. Treating the
displayed decimals as exact rationals and normalizing each row gives
the following intervals.

| Size | Pairs checked | Maximum inner product | Witness |
| ---: | ---: | --- | --- |
| 80 | 3,160 | [0.4525438091213157972738, 0.4525438091213157972739] | 49, 65 |
| 81 | 3,240 | [0.4529205371400786264898, 0.4529205371400786264899] | 41, 65 |

These files are rounded copies of the constructions. The improvements
below refer only to the earlier files. The public URLs can change.

## Direct comparison, December 11–12

The [80-point](../data/orbit7-80.csv) and [81-point](../data/cells7-81.csv)
files are 32-place decimal directions. Take every decimal token as a rational
number and normalize each vector **exactly**. The resulting enclosures
are disjoint for each submitted file and every corresponding reference.

| Seven-dimensional input | Maximum inner product, outward enclosure | A maximizing pair, 1-based |
| --- | --- | --- |
| [Initial 80, credited to Vadim Borisov](https://spherical-codes.org/data/7/80) | [0.4526511531013477359859, 0.4526511531013477359860] | 58, 59 |
| [Second 80, attribution unverified](https://spherical-codes.org/data/7/80) | [0.4526313466696964108069, 0.4526313466696964108070] | 35, 67 |
| [Third 80, credited to Vadim Borisov](https://spherical-codes.org/data/7/80) | [0.4525888754528782964870, 0.4525888754528782964871] | 47, 53 |
| [New 80](../data/orbit7-80.csv) | **[0.4525438091213157486003, 0.4525438091213157486004]** | 17, 57 |
| [81, credited to Antoine Jay](https://spherical-codes.org/data/7/81) | [0.4529374953062866657356, 0.4529374953062866657357] | 1, 77 |
| [New 81](../data/cells7-81.csv) | **[0.4529205371400785762120, 0.4529205371400785762121]** | 29, 41 |

The same 80-point address returned three different files. A repeat of the
initial download agreed with the initial hash. A later response had a
smaller cosine, while the table page retrieved at the time still displayed
0.452651153102 and Borisov’s credit. The cause of this discrepancy is
unknown. No credit or publication order is inferred for the second file.
On another check on December 12, the table credited Borisov for
0.452588875453. The third download agrees with that upper rounding.
On December 12 the 79- and 81-point files remained unchanged. The table credited
Antoine Jay for 81 points. Its value of
0.452937495307 is rounded up to twelve places. Values labelled approximate
below use nearest rounding.

The [audit program](../src/references.py) identifies snapshots by SHA-256
after stripping outer whitespace per row and adding one LF. For each
comparison [the scalar witnesses](../results/reference-pairs.csv) record the
digest, row numbers, scale for those two rows, two squared lengths and
a dot product after clearing denominators. These give offline lower bounds
conditional on the recorded inputs. Independent verification of provenance
requires the matching files. The full audit on the matching files checked
all pairs, including all three versions at size 80.

The [angle checker](../src/degrees.py) uses rational bounds for pi and
alternating series for cosine. The respective gains in degrees are

| Comparison | Strict lower bound | Strict upper bound |
| --- | ---: | ---: |
| New 80 against initial 80 | 0.006897223313528 | 0.006897223313530 |
| New 80 against second 80 | 0.005624559624421 | 0.005624559624423 |
| New 80 against third 80 | 0.002895616908138 | 0.002895616908140 |
| New 81 against public 81 | 0.001089826793835 | 0.001089826793837 |

The ceilings at twelve decimal places are **0.452543809122** and
**0.452920537141**. Neither priority nor a global optimum is claimed.
Decimal rounding changes the maximizing pairs. Both submission files have
32 maximizing pairs, and the independent checkers can choose different
witnesses among ties. For 81 points, the distance checker finds 25 and 43.
The exact algebraic configurations have 586 and 627 contacts.

## Related cases

| Public directions | Reference maximum, approximately | Result of the test |
| --- | ---: | --- |
| [6, 46](https://spherical-codes.org/data/6/46) | 0.434834721516 | Retaining all 32 signs forces at least √11/6 to reach 46. |
| [7, 78](https://spherical-codes.org/data/7/78) | 3/7 exactly | The explicit formula gives the identical row set. |
| [7, 79](https://spherical-codes.org/data/7/79) | 0.452257740480 | Keeping all points fixed requires a cosine above 0.47633418 for one insertion. |
| [7, 81](https://spherical-codes.org/data/7/81) | 0.452937495306 | The 68-point component first reaches 81 near 0.454607956688. Releasing it yields the second improvement above. |
| [8, 144](https://spherical-codes.org/data/8/144) | 0.480459060257 | The prediction used a different sign-and-axis example at 0.5. |
| [8, 146](https://spherical-codes.org/data/8/146) | 0.481521356899 | The two-axis repair preserves 0.5. The public code is better. |
| [16, 1024](https://spherical-codes.org/data/16/1024) | 3/7 exactly | The formula reproduces this separate public example and permits 32 axes. |

There is no assignment of 3/7 to the unavailable 2001 book entries.
See [historical limits](history.md). The 1,056- and 1,280-point constructions
are beyond the ordinary size limit of the table.

## Equal search cost

The [prospective protocol](prediction.md) was committed locally before the
unrestricted runs. We used eight seeds (0–7) and exactly 20,000 complete
objective and analytic gradient evaluations per trial, including the initial
score and every line search. Each arm therefore used 160,000 evaluations per
size, or 960,000 across the six rows. A dense symmetric array is evaluated at
every call, including for the split start. Search arithmetic was float64.
The CPU totals exclude start generation and file verification.

| Size | Initial configuration | Best final cosine | Median | Search CPU, seconds | Initialization CPU, seconds |
| --- | --- | ---: | ---: | ---: | ---: |
| 7, 80 | Sobol and farthest point | 0.453888382535 | 0.470969959045 | 52.164 | 0.109 |
| 7, 80 | Two-axis split | 0.453888429029 | 0.457207730835 | 47.990 | 0.007 |
| 7, 80 | Public coordinates | 0.452544488079 | 0.452651153101 | 51.863 | 0.013 |
| 8, 146 | Sobol and farthest point | 0.506693631809 | 0.507313159601 | 99.674 | 0.110 |
| 8, 146 | Two-axis split | 0.500000000000 | 0.500000000000 | 99.082 | 0.014 |
| 8, 146 | Public coordinates | 0.481521356899 | 0.481521356899 | 102.656 | 0.014 |

[All 48 runs](../results/trials.csv) include the exact enclosures of saved
endpoints and their witness pairs. The [history](../results/history.csv)
gives cumulative evaluation counts and the incumbent after each anneal,
including partial final anneals. Each line also identifies its run's final
file by name and SHA-256. The supplement stores the 35 distinct endpoints
across both experiments after excluding the two unchanged public starts.
The marker `reference` means a float64 normalization of the original
start. Its last digits may differ from the raw decimal audit above.
The listed scores summarize the best
incumbent per trial. A return of the initial state is allowed. Converting
an exact split to float64 slightly changes its value. The exact starting
files are checked by [quadratic arithmetic](../quadratic.py). The two final
dimension-eight seeds were run separately following a connection reset,
using the identical script, matched seeds and evaluation cap. Timings are
observations on the task host, not reproducibility criteria.

The [solver](../src/benchmark.py) adapts [Vahteristo's repeated anneals](https://arxiv.org/abs/2610.19988).
It normalizes rows inside log-sum-exp, projects the gradient through
normalization and optimizes with limited-memory BFGS. The first anneal uses
a preliminary inverse temperature of 100 and then 16 geometric values from
24 to 2.4 million. Each reset applies a tangent Student perturbation and
lowers the inverse temperature. The implementation uses four scales from
0.003 to 0.065 radians and revisits different portions of the schedule.
This is a matched-budget comparison within one implementation. It does not
replicate the external 32-trial parameter fitting experiment.

The split gave better medians than the independent Sobol arm at both sizes.
In seven dimensions its best value lost by about 4.65 × 10⁻⁸. Two of the
eight public starts improved the seven-dimensional input by more than
10⁻¹⁰. None improved the eight-dimensional input at that scale.
The size of this experiment does not support a general algorithm ranking.

See also the [separate external solver comparison](external.md), using
the published per-instance parameters.

## Outside the equal-budget comparison

* A [three-layer formula](../src/layers.py) constructs 81 directions at
  5/11. Deleting one equatorial point gives 80 at the same cosine. Eight
  extra 20,000-evaluation runs from perturbed layer starts reached
  0.452681458051, then [0.452680759675 after polishing](../data/layer-search7-80.csv).
  They use no public coordinates.
* The other eight [supplementary trials](../results/supplementary.csv)
  continued public starts with seeds 8–15 and the same budget per trial.
  None improved the incumbent. These and the layer trials add 320,000
  evaluations. They are kept separate from the six matched rows.
* [A numerical insertion](../src/holes.py) into the public 79-point file
  started near 0.47633434. Releasing the facet and the new row reached
  0.46047355. Larger neighbourhoods reached 0.45728235 and 0.45348878.
  Full release and polishing gave [0.452680759675](../data/insert7-80.csv).
  The near equality with the layer result is not a test of congruence.
* The split's best trial reached [0.453887992064](../data/released7-80.csv)
  after polishing. The public start at seed 7 gave the
  [stronger numerical endpoint](../data/candidate7-80.csv) near
  0.452543809121316. Higher inverse temperatures and trust-region linear
  programs were used for polishing. These costs and the mathematical
  reconstruction are outside the matched experiment.
* The latter endpoint suggested seven active symmetry orbits. Solving the
  resulting equations and choosing twelve new slack directions gave the
  [algebraic construction](../src/algebraic.py). Its 68 active points have
  586 contacts. The census in [Canli's released preprint](https://github.com/arhancanli/quantavane-spherical-codes/releases/tag/census-preprint-2026-11)
  used an earlier archived 80-point entry, with 578 contacts and cosine near
  0.45388799206338. A similar point count alone does not identify the codes.
* Exact fan certificates bound the insertion cosines of the fixed public
  79, all three public versions of 80 and the new rounded 80. The latter is between 0.47787155
  and 0.47787197. The [cone proof](fan.md) explains the arithmetic.
  For the exact 68-point core, the two weighted covers further rule out
  **any** rearrangement of twelve fillers that would allow a thirteenth
  below the threshold proved in the paper.

## Follow-up on 81 points

After deriving the two-pole threshold we [recorded a target](polar-protocol.md)
of less than 0.4530 from the new start. This was a separate test after
the initial 80-point investigation. We knew the public 81-point value
and had already tried a different insertion from a preliminary set of
80 points, which gave about 0.45334105.

The [deterministic comparison](../src/polar.py) allowed 60 tangent linear
programs per start, stopping once the trust region was too small. These
were local refinements, separate from annealing.

| Start | Before | After | Linear programs | Search CPU, seconds |
| --- | ---: | ---: | ---: | ---: |
| [Polar split](../data/orbit7-81.csv) | 0.454607956688 | 0.452920537140 | 48 | 30.055 |
| Public 81 | 0.452937495306 | 0.452937495306 | 14 | 9.406 |
| Independent layers | 0.454545454545 | 0.454545454545 | 14 | 1.790 |

The [polishing traces](../results/polish/) include the winning endpoint.
A [symmetry-constrained run](../src/symmetric.py) used 40 coordinate
variables and one common bound, 174 product inequalities, 12 norm equations
and seven SLSQP iterations. The agreement suggested the new [three-frame
formula](../src/cells81.py). The mathematical proof starts from that formula.

As specified in the follow-up, we applied the original unrestricted
solver to all three **unpolished** starts, with eight seeds and 20,000
evaluations each. We separately repeated the 80-point warm start from
the second and then the third downloads. [All 40 trials](../results/followup.csv) and
[the histories](../results/followup-trace.csv) are included.

| Size and start | Best | Median | Search CPU, seconds | Initialization CPU, seconds |
| --- | ---: | ---: | ---: | ---: |
| 81, polar split | 0.453027033871 | 0.453247153889 | 55.241 | 0.017 |
| 81, independent layers | 0.452940857845 | 0.453027267737 | 56.855 | 0.006 |
| 81, public | 0.452937495306 | 0.452937495306 | 57.120 | 0.018 |
| 80, second download | 0.452544503410 | 0.452631346670 | 58.138 | 0.025 |
| 80, third download | 0.452544451957 | 0.452588875453 | 37.986 | 0.011 |

None of the 81-point anneals improved the public input. Local relaxation
of the polar split achieved the improvement. With each of the second and
third public 80-point files, only seed 2 improved its start. The latter
endpoint has cosine in [0.4525444519573246189433, 0.4525444519573246189434].
The third file arrived after the first two controls. We reused all eight
seeds, the same solver and 20,000 evaluations per seed. The different CPU
times in these rows do not establish a difference in algorithmic efficiency.

Across the initial 48 trials, 16 supplementary runs, [16 external
controls](external.md) and these 40 follow-ups, the archived full-budget
runs account for **2,400,000** objective and gradient evaluations.
This count excludes short implementation checks, initialization outside
the recorded budgets, local refinements and certification.
