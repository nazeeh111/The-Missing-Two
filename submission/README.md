# Submission materials

## Spherical-code table

[table-upload.zip](table-upload.zip) contains just two plain-text files.
Each row has seven comma-separated decimal coordinates encoded as UTF-8.

| Upload | Identical repository file | Cosine rounded up at 12 places |
| --- | --- | ---: |
| 7-80.txt | [orbit7-80.csv](../data/orbit7-80.csv) | **0.452543809122** |
| 7-81.txt | [cells7-81.csv](../data/cells7-81.csv) | **0.452920537141** |

Both improve the [December 11–12 comparison files](../docs/comparison.md).
On December 14 the [table](https://spherical-codes.org/) already listed both
constructions and linked this repository. The ZIP preserves the 32-place
coordinates. There is no need to resubmit these entries.
The 80-point URL returned three versions across December 11 and 12.
Check the current table before proposing any further update.

Use the ZIP with the [upload form](https://spherical-codes.org/upload-code).
[reference.txt](reference.txt) is proposed credit text, supplied separately.
The submitter provides their preferred attribution and a contact email.
No minimal polynomial is asserted. The manuscript gives two polynomial
systems isolating the exact configurations. The table stores double-precision
coordinates, so its final digits may differ from the submitted text.

## Manuscript

The [arXiv source archive](arxiv-source.tar.gz) follows the
[TeX submission instructions](https://info.arxiv.org/help/submit_tex.html).
Its top-level file is main.tex. Choose pdfLaTeX. The numbered statements,
proofs and bibliography are in the source. The [compiled paper](../output/pdf/paper.pdf)
was built from an extraction of this archive. Its
[ancillary directory](https://info.arxiv.org/help/ancillary_files.html)
has the data, standard-library proof checks and optional search code.
The proof certificates are plain text inside the archive.

The manuscript is unbranded. No author names, affiliations, contact
details or distribution license were inferred. A submitting researcher
must approve the byline, select a license and inspect the submission
service's compiled version. For a named edition insert the author lines
after the title in paper/main.tex and regenerate with the package script.
The arXiv package is prepared for submission.

## Integrity

From the repository root run the following commands.

    python3 -B package.py --check
    shasum -a 256 -c submission/SHA256SUMS

The [independent checker](../exact80.py) also works on the two extracted
coordinate files alone.

    python3 -B exact80.py PATH/7-80.txt
    python3 -B exact80.py PATH/7-81.txt --size 81

[Reproduction instructions](../docs/reproduce.md) cover the longer proofs,
the benchmark and comparison with the public inputs.
