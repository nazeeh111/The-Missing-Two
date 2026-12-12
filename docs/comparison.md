# Coordinate comparison, December 12, 2026

Smaller maximum inner product means a larger minimum angle. The citable source
is [Cohn's DSpace dataset](https://dspace.mit.edu/handle/1721.1/153543).
Current entries and raw coordinates came from the [live table](https://spherical-codes.org/).
We acquired the comparison files on December 11–12 in New York and checked
the 79-, 80- and 81-point entries again on December 12. The [audit script](../src/references.py)
pins the canonical SHA-256 digests. It stops if the public files change.

## Direct numerical comparison

The candidate is the [32-place coordinate file](../data/orbit7-80.csv).
The following bounds are for decimal tokens interpreted as rational directions
and normalized **exactly**. Two different checks use dot products and squared
distances respectively.

| Seven-dimensional input | Maximum inner product, outward enclosure | One maximizing pair, 1-based |
| --- | --- | --- |
| [Borisov, 80](https://spherical-codes.org/data/7/80) | [0.4526511531013477359859, 0.4526511531013477359860] | 58, 59 |
| [New 80](../data/orbit7-80.csv) | [0.4525438091213157486003, 0.4525438091213157486004] | 17, 57 |

The disjoint intervals prove an improvement of more than 0.00010734 against
that coordinate file. The angle increases from about 63.08609317° to
63.09299039°. The displayed reference value is 0.452651153102. The proposed
upward rounding is **0.452543809122**. The comparison does not establish
priority, acceptance by the table, or a global optimum. The old record may
change. The algebraic code in the paper has a slightly smaller cosine than
its normalized decimal approximation, by less than 4 × 10⁻³³.

| Public directions | Reference maximum, approximately | Result of the test |
| --- | ---: | --- |
| [6, 46](https://spherical-codes.org/data/6/46) | 0.434834721516 | Retaining all 32 signs forces at least √11/6 to reach 46. |
| [7, 78](https://spherical-codes.org/data/7/78) | 3/7 exactly | Our formula gives the identical row set. |
| [7, 79](https://spherical-codes.org/data/7/79) | 0.452257740480 | Adding one fixed-position neighbour requires a cosine above 0.47633418. |
| [7, 81](https://spherical-codes.org/data/7/81) | 0.452937495306 | The new frozen 68-point component first reaches 81 at about 0.454607956688. |
| [8, 144](https://spherical-codes.org/data/8/144) | 0.480459060257 | The model used in the prediction is the sign-and-axis example at 0.5. |
| [8, 146](https://spherical-codes.org/data/8/146) | 0.481521356899 | The two-axis repair preserves 0.5. The public code is better. |
| [16, 1024](https://spherical-codes.org/data/16/1024) | 3/7 exactly | Our formula reproduces this separate public example and permits 32 axes. |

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
  79 and 80, and of the new rounded 80. The latter is between 0.47787155
  and 0.47787197. The [cone proof](fan.md) explains the arithmetic.
  For the exact 68-point core, the two weighted covers further rule out
  **any** rearrangement of twelve fillers that would allow a thirteenth
  below the threshold proved in the paper.
