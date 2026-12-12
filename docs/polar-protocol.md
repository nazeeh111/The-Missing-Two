# Follow-up prediction on 81 points, December 12, 2026

The [original dimension-eight prediction](prediction.md) preceded the main
search. This later test uses the proved threshold and the specific
[polar witness](../data/orbit7-81.csv) committed in 1b8c2f2. The public
81-point value is already known. An earlier unrestricted experiment adding
a point to a different, preliminary 80-point solution reached about
0.45334105. This is a prospective test of a new starting configuration.

The polar pair in the fixed-core witness creates 33 contacts. Its maximum
cosine is about 0.454608. The next obstruction involves the high multiplicity
of the contacts inside the original 68-point component, at about 0.452544.
I predict that sharing the excess between the core and the new polar
constraints will give a maximum below 0.4530 after local relaxation. This
target is deliberately distinct from the published coordinate comparison
near 0.45293750. No improvement over that file is presumed.

First test deterministic tangent linear programs on the threshold
configuration, the public 81 and the independent layers. Use the same
iteration cap and keep the best normalized iterate. This tests local
polishing, separately from the matched annealing experiment. Verify any
promising decimal output with exact normalized products. If the result
beats the public file, test the same starts with the unrestricted
20,000-evaluation anneals, eight seeds each, and report this follow-up
separately. Treat all costs outside those anneals as additional.
