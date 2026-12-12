# The Missing Two

How many extra points fit around a fixed set of even-parity signs on a sphere?
The seven-dimensional 78-point code consists of 64 signs and 14 signed axes.
Its minimum angle is arccos(3/7). With those 64 signs fixed, the first cosine
at which an 80-point completion is possible is sqrt(13)/7. In dimension eight,
a pair of axes can instead be split without any angular loss.

These statements concern the [public 78-point code](https://spherical-codes.org/data/7/78)
and its relatives. Identifying the construction flagged in the 2001 book
requires separate evidence. See the [prospective tests](docs/prediction.md).

Run from the repository root with Python 3.10 or later.

```sh
python3 check.py data/base7.csv 7 78 --equal 3/7
python3 quadratic.py
python3 check.py data/roots8.csv 8 240 --equal 1/2
python3 src/build.py
git diff --exit-code -- data
```

Each CSV row denotes a direction divided by its positive Euclidean length.
In the quadratic files a token `a:b` means a + b sqrt(D), with D specified
by the case in [quadratic.py](quadratic.py). Both checkers compare the exact
normalized products. Generated data use no downloaded inputs.
