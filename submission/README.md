# Submission materials

## Spherical-code table

[table-upload.zip](table-upload.zip) contains only `7-80.txt`, 80 lines of
seven comma-separated UTF-8 decimal coordinates. It is byte-identical to
[the checked directions](../data/orbit7-80.csv). The maximum normalized
inner product rounds upward to **0.452543809122** at twelve places. The
comparison on December 12, 2026 was against **0.452651153102**. Recheck
the [current entry](https://spherical-codes.org/data/7/80) before submitting.

Use the coordinates ZIP with the [table's upload form](https://spherical-codes.org/upload-code).
[reference.txt](reference.txt) is separate proposed credit text. The
submitter supplies their preferred attribution and a contact email in the
form. No minimal polynomial is asserted. The 23 equations in the paper
isolate the algebraic configuration. The table stores double-precision
coordinates, so its stored digits can differ from the input.

## Manuscript

[arxiv-source.tar.gz](arxiv-source.tar.gz) is the
[TeX submission](https://info.arxiv.org/help/submit_tex.html).
Its top-level file is `main.tex`. Choose pdfLaTeX. The numbered statements,
proofs and bibliography are in the source. The [compiled paper](../output/pdf/paper.pdf)
was built from an extraction of that archive. The
[ancillary directory](https://info.arxiv.org/help/ancillary_files.html)
contains the data, standard-library proof checks and optional search code.
The proof certificates are plain text inside the archive.

The manuscript is unbranded. No author names, affiliations, contact
details or distribution license were inferred. A submitting researcher
must approve the byline, choose a license and inspect the submission
service's compiled version. For a named edition, insert the author lines
after the title in `paper/main.tex` and regenerate with `python3 package.py`.
The manuscript and code have not been submitted to either service.

## Integrity

From the repository root use `python3 -B package.py --check` or
`shasum -a 256 -c submission/SHA256SUMS`. The independent checker
`python3 -B exact80.py PATH/7-80.txt` works on the extracted upload alone.
[Reproduction instructions](../docs/reproduce.md) cover the longer proofs,
the benchmark and comparison with the public inputs.
