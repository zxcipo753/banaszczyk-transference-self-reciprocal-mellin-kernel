# A self-reciprocal Mellin–Fourier kernel for lattice transference and Gaussian smoothing

Peiwei Wu and Qian Peng · December 18, 2026 · Version 1.0.0  
Corresponding author: Qian Peng, qianpeng@student.unimelb.edu.au

The paper bounds the covering radius and last successive minimum of a Euclidean lattice, each multiplied by the shortest length in the integer dual. After division by the rank, the explicit upper envelopes tend to **1/π²**. For fixed-error smoothing the corresponding envelope, normalized by the square root of the rank, tends to **1/π**. These are limits of sufficient bounds, not claims of optimal lattice constants.

## Reading guide

- Section 1 distinguishes stated results from implications of earlier work. No preprint is used as a premise of the proofs.
- Sections 2–5 construct a positive decreasing Fourier fixed point with power tails and a separate Schwartz regularization. The count, covering and spanning proofs use different Poisson tests.
- Section 6 establishes the asymptotic obstruction for the full integrated-overlap criterion only. Section 7 gives separate finite-rank certificates, including the common strict ceiling 0.10341463 at rank 16,384.
- Sections 8–10 separate smoothing from the joint statistical law of public discrete Gaussian residues and noisy labels. The comparison provides neither a sampling algorithm nor a computational hardness reduction.

## Files

| File | Contents |
| --- | --- |
| `main.tex` | Complete manuscript, tables and inline bibliography |
| `main.pdf` | Typeset paper |
| `verify.py` | Standalone rational arithmetic verifier with embedded inputs |
| `README.md` | Reading guide, manifest and reproduction instructions |
| `CITATION.cff` | Citation metadata and preferred manuscript citation |
| `.zenodo.json` | Publication metadata |
| `LICENSE` | MIT license |
| `DONE_MARKER` | Completion of local build and arithmetic checks |

## Reproduce the arithmetic

From this directory, run either command with Python 3.8 or later. Only the standard library is needed.

```sh
python3 -B -I verify.py
python3 -B -I verify.py --workers 1 --check-tex
```

The first command works with the script alone. The second additionally compares every printed entry of the three tables against the embedded decimal strings, including trailing zeros. Both modes are deterministic and single-process. Success ends in `PASS` with status zero. A failed inequality raises an error.

The verifier encloses π and logarithms by rational intervals. It checks scalar margins, 12 large-rank ceilings, the signs in the spherical recurrence, every angular degree, the beta moments, both endpoint inequalities and the four widths at each of eight ranks. The sample columns use the full joint error budget for 4,096 samples.

The **48 negative controls** are fixed-input last-place inequalities: eight rows times one count, one spanning threshold and four widths. Each lowered decimal fails that same sufficient test with its other inputs unchanged. They are not 48 end-to-end executions or optimality tests. The code does not verify the analytic proofs by numerical sampling.

## Rebuild the paper

```sh
SOURCE_DATE_EPOCH=1797552000 tectonic --keep-logs main.tex
```

The bibliography is in the source; no separate bibliography run or data files are needed. Tectonic needs its standard TeX resources on the first build. Once cached, add `--only-cached` for an offline build. The timestamp fixes the PDF creation date at midnight UTC on the stated date.

## Author contributions and AI disclosure

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
