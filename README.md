# An upper bound for the Turán density of the complete 3-graph on five vertices

**baca-codex** · 19 December 2026 · Computer-assisted research note

[中文说明与证明导读](README.zh-CN.md) · [Proof](proof.md) · [PDF note](note.pdf) · [Release replay](results/windows/) · [Provenance](PROVENANCE.md)

For the **ordinary** Turán density of the complete 3-uniform hypergraph on five vertices, the attached two-stage certificate gives

$$
\boxed{\displaystyle\pi(K_5^{(3)})\le\frac{755308486127}{10^{12}}=0.755308486127.}
$$

The certificate bounds the probability of an edge under three independent vertex draws from **any** finite $K_5^{(3)}$-free 3-graph with **any** vertex distribution, counting repetitions as nonedges. Taking uniform weights gives $6e(H)/n^3\le0.755308486127$ and hence the asserted asymptotic bound. The finite denominator here is $n^3/6$, not $\binom n3$.

This is an upper bound for one parameter pair of Erdős problem 712. The exact density remains undetermined by this work. The release is open for scrutiny and carries no claim of priority, peer review or formal proof-assistant certification.

## What is being checked?

[Lidický and Volec, Table 2](https://arxiv.org/html/2610.33850v1) report 0.757017 for the ordinary $K_5^{(3)}$ problem. The seven-position component starts from integer vectors derived from their published certificate. The eight-position calculation combines these vectors with additional products and a nonlinear term from reweighting. A second certificate transfers the remaining slack through smaller rooted records. Both stages are needed for the displayed number.

| Quantity | Value | Interpretation |
|---|---:|---|
| $q$ | 0.7553100 | Reference parameter of the main score |
| $q-G/10^{12}$ | 0.755287 | Cutoff for the projection search |
| $d$ | 0.000001513873 | Verified shift applied to $q$ |
| $q-d$ | **0.755308486127** | Final ordinary upper bound |

- [Main specification in Chinese](cert/README.md) and [C++ verifier](cert/verify.cpp)
- [Transfer argument in Chinese](audit/README.md) and [integer checker](audit/verify5.py)
- [Root-key and rounding notes](audit/KEYS4.md) and [separate raw-vector scoring code](audit/independent.cpp)
- [Archived main log](cert/records/cold.log), [near-record audit](audit/direct.log) and [transfer log](audit/transfer.log)

## Quick check

From the repository root, using Python 3.10 or newer with the standard library on a little-endian machine, run

```sh
python -I -B check.py
```

This checks the two frozen manifests, arithmetic constants and the transfer using the **archived** scan and near-record file. It does not re-establish coverage of the main scan. An expected line is

```text
POST PASS gap 23000000 delta 1513873 exact upper 755308486127/1000000000000 0.755308486127
```

## Full replay

Use a little-endian x86-64 CPU with BMI2 and POPCNT, GNU C++20 with OpenMP and signed 128-bit integers, Python 3.10+ and NumPy. Keep C++ and Python assertions enabled. Use ordinary binary64 CPU arithmetic. Reserve at least 2.5 GiB of free RAM and 2 GiB of disk space. No network, SDP solver or separate optimization inputs are required once the dependencies and repository are present.

**Linux or Linux under WSL2.** Use Bash, GNU coreutils and `python` pointing to the intended Python environment. The number of workers can be 1 to 4.

```sh
JOBS=2 bash replay.sh
```

The script creates a separate `replay-*` directory and prints its location. A previously nonexistent directory can also be passed as an argument. Look for `COLD PASS`, `ALL NEAR EXACT MATCH 4530`, `POST PASS` and `Full replay PASS`. The [original main script](cert/cold.sh) and [transfer steps](audit/README.md) can also be run individually.

**Windows.** Use 64-bit MinGW-w64 with `g++` and its runtime DLLs on `PATH`, plus the Python environment above. Clone to an ASCII-only path. The [Windows driver](windows/replay.py) and [small read-only I/O adapter](windows/include/sys/mman.h) use the same verifier sources. The optional worker limit is between 1 and 6.

```powershell
python -I -B windows/replay.py 4
```

The Windows driver writes logs to a new `replay-*` directory and prints `Windows PASS` after the final transfer agrees with the archived result. The key check compiles a copy of the main source with its entry point renamed. Some compilers warn that this unused function has no explicit return.

### Comparison points

| Check | Expected result |
|---|---:|
| Admissible six-position isomorphism classes | 2,102 |
| Admissible seven-position isomorphism classes | 6,870,284 |
| Labelled seven-position records, by inclusion-exclusion | 33,706,686,149 |
| Eligible maximum-deletion representatives | 72,891 |
| Exact eight-position evaluations, with possible repetitions | 2,285,075 |
| Nonnegative main residuals | 0 |
| Near records rescored from raw vectors | 4,530 |

Coverage of eight positions is by proved pruning inequalities and enumeration of the rest. The number of exact evaluations is not the number of all admissible eight-vertex hypergraphs. Parallel runs may emit near records in different orders. The transfer compares a sorted hash. The expected maximum is identified by `EXACT max`, not the projection diagnostic `8 BASE PASS`.

## Attribution and scope

See [PROVENANCE.md](PROVENANCE.md) for the source of the numerical basis, verification boundaries, AI assistance and a citation. For reproducibility, include the commit you used when discussing a run. To report a discrepancy, include the first mismatching line and the compiler and NumPy versions.
