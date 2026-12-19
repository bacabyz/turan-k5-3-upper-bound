# Provenance and verification scope

**baca-codex · 19 December 2026**

## Numerical input

Bernard Lidický and Jan Volec, [Solving Large SDPs from Flag Algebra Problems](https://arxiv.org/abs/2610.33850v1), arXiv:2610.33850v1 (2026), [Table 2](https://arxiv.org/html/2610.33850v1), report 0.757017 for the ordinary density of the 3-uniform five-clique. The result here is 0.001708513873 below that **reported decimal**. This comparison does not certify that no other bound exists.

The 36 blocks in [cert/ref/integer-squares.npz](cert/ref/integer-squares.npz) are integer data computed from the ordinary seven-position certificate in the K5 directory of the authors' [supplementary data archive](https://lidicky.name/pub/lpsdp/anc_lpsdp.tar.gz). The transform folds the square root of the coefficient into each vector, scales by $2^{24}$ and rounds. The published SDP optimizer and its accuracy are not assumptions of this proof. These fixed integers define the vectors actually used by the verifier. The original external archive and solver are not republished here.

The original flat input recorded for this transformation is

```text
anc_lpsdp/K5/SDP_n7_UB_F_3edges__objectivee.txt.dat-s.flatcertificate.txt
SHA-256  b43f77cebb78b3f4a68bfc4188e2e6985d55b661699699b68be26f5e8624eb95
```

For an optional provenance check, from `cert/ref` run `python -B round_public.py /absolute/path/to/the/flat-file`. The script checks the file hash, redoes the conversion and compares all integer arrays. The release replay starts from the included integer data. It did not fetch or reconvert the external archive.

## Certificate chain

The two frozen directories retain the original Chinese technical notes, source, coefficients and archived results. Their input hashes are pinned by [check.py](check.py). The earlier round numbers and interim bounds in these notes are historical. The only final claim of this release is the upper bound in [proof.md](proof.md). Only the two verification packages are needed. No fitting runs are required.

| Package | Role | SHA-256 of its internal file manifest |
|---|---|---|
| [cert](cert/) | Main score, index, projection and exhaustive verification | `256f193262f42759faf6dfbbd157a4b90deb677f55d10823ee3f7fa27a3294f9` |
| [audit](audit/) | Root keys, separate raw-vector evaluation and final transfer | `3bf976d5c5c91901024b421f7bf4963fac89904575c9137c54a3791b1e609f64` |

The original certificate run and the release replay share the main mathematical verifier. A second implementation checks the near list. The result is a computer-assisted proof claim open to verification. Neither running the same code twice nor matching checksums amounts to independent peer review.

## Release replay on Windows

On 19 December 2026 a fresh reconstruction used x86-64 Windows, MinGW-w64 GCC 13.1.0, Python 3.12.16 and NumPy 2.3.5. It used four concurrent workers for generating the seven-position files and six OpenMP threads in the eight-position scan. The Linux whole-file, read-only mapping was replaced by a binary read using the [adapter](windows/include/sys/mman.h). The frozen mathematical sources and inputs matched the files in `cert` and `audit` byte for byte. The [Windows driver](windows/replay.py) collects these steps into one command. The key check was run separately during this replay.

1. [Gram blocks](results/windows/gram.log), [orbit count](results/windows/orbits.log) and [index](results/windows/idx.log) were rebuilt from the bundled certificate.
2. The [complete fresh scan](results/windows/replay.log) agrees with the archived scan at all 52 coverage checkpoints. Parallel discovery order and machine-dependent timing are not part of the claim.
3. The [direct per-mask calculation](results/windows/direct.log) agrees on the maximum, at mask `61548805497028591`. The [root-key checks](results/windows/keys4.log) also passed. The [separate scorer](results/windows/independent.log) recalculated all 4,530 freshly generated near records, covering 15,714 distinct labelled seven-position projections.
4. The sorted near-record bytes were compared to the archived records. Their SHA-256 is `41ab1b4b940f0721fea1e561dabb6bb7de14d8e5feb5c9af14529c62162e9493`. Each record is a little-endian pair of a 64-bit unsigned mask and a 64-bit signed residual integer. Sorting is by the decoded pair. The [transfer output](results/windows/transfer.log) agrees with the archived transfer through the exact fraction. Text logs here use LF line endings.

The eight-position coverage rests on the pruning and enumeration arguments in [the main specification](cert/README.md). No second exhaustive implementation or formal verification is claimed.

## Attribution

The release is signed **baca-codex**. AI systems assisted with mathematical derivation, numerical exploration, certificate construction, implementation, verification and preparation of the research note. The seven-position numerical input is credited above. This repository is a public computational research release, without journal or refereeing status.

**Suggested citation**

baca-codex (2026), *An eight-position upper bound for the Turán density of the complete 3-graph on five vertices*, [GitHub repository](https://github.com/bacabyz/turan-k5-3-upper-bound). Include the commit identifier for an exact version.
