# CKKS coefficient-to-slot experiments

This repository evaluates a two-stage coefficient-to-slot transform for sparsely packed CKKS ciphertexts. The first stage writes two shifted copies of its output. A second-stage rotation can then serve both sides of a block boundary. For 4096 logical slots, the number of plaintext–ciphertext products falls from 191 to 128 with two rescalings.

## Start with the archived results

Run the commands from the repository root. Verification uses make and the Python 3 standard library. Python 3.9 or later is recommended. Keep assertions enabled.

```sh
make verify
make algebra
```

The first command recomputes both affine bounds from the archived Gram data, checks the two discrete error witnesses from their contributions, checks the stored summaries and regenerates the statistics from CSV files in a temporary directory. The second command runs 12 numerical transform comparisons, checks 11 private-interval cases and evaluates perturbation radii. The names of the legacy theorem fields in the JSON records predate the paper's current numbering.

## Build and test

Use Go 1.24 or later with Lattigo v6.2.0. Both Go modules include their dependency versions and checksums. The first build needs access to the modules unless they are cached. The Go programs use Unix resource accounting. The reported measurements came from macOS on Apple silicon with 24 GB of unified memory.

```sh
make test
./build/bootexp -help
```

The tests check periodic inputs, block wraparound, rectangular splits and tiling. The test target also runs Go vet and compiles the independent generator for the discrete witnesses.

## Run new measurements

Each target can be run separately. These are memory-intensive operations. Run one target at a time. The larger ring and the interleaved trial can put substantial pressure on a 24 GB machine. They are excluded from the quick verification commands.

| Command | Purpose | Output |
| --- | --- | --- |
| `make crossparam` | Generate the 1024-slot integer tables and compare 2048 real basis inputs | `crossparam_n1024.csv`, `cert_n1024.json` |
| `make ablation` | Compare two keys, nine inputs and six configurations, including the scale control | `ablation_6arm.csv`, `ablation_summary.json` |
| `make isolated` | Time configurations in separate processes at ring dimensions 32768 and 65536 | `isolated_*.csv`, `isolated_meta/`, `isolated_summary.json` |
| `make interleaved` | Reproduce the preliminary, order-sensitive comparison within a shared process | `bench_timing.csv`, `bench_summary.json` |
| `make discrete` | Generate public tables and recompute the fixed-input witnesses | A fresh directory under `certificates/discrete/tmp/` |

New measurements default to `build/results/`. Repeating a target replaces its earlier output there. To keep multiple runs, use a fresh folder, for example `make ablation CKKSOPT_RESULTS="$PWD/build/run-02"`. The discrete reconstruction uses Bash, Python, Go, a C++17 compiler and Apple Accelerate on macOS. It creates substantial scratch data in its own directory.

## Interpretation

The primary latency comparison uses separate processes, matched input seeds and independent keys. Ratios are medians of paired times. The ablation shares the ciphertext entering the transform within a trial. The first eight inputs contribute to the main summary and the ninth tests a change in the declared scale. The (8,8) and (8,16) identifiers give the first and second baby-step sizes.

| Configuration | Products | Body automorphisms | Decompositions | CtS time ratio | Refresh time ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| Standard | 191 | 36 | 18 | 1.0000 | 1.0000 |
| Dual copy (8,8) | 128 | 29 | 19 | 0.9694 | 0.9805 |
| Dual copy (8,16) | 128 | 33 | 15 | 0.8529 | 0.9209 |

The table uses 16 paired trials with four workers at ring dimension 32768. Fresh measurements depend on the hardware, memory pressure and encryption randomness. Equality on ideal periodic inputs does not guarantee uniform accuracy after rounding. The two discrete lower bounds use different inputs.

## Repository layout

- [Experiment labels](docs/labels.md) maps the paper's terminology to identifiers in the data.
- [Go experiment driver](cmd/bootexp) contains the transform, quantization and timing code.
- [Analysis scripts](scripts) regenerate the statistics and check the numerical results.
- [Evidence](evidence) contains the archived CSVs, process metadata, affine projection statistics and discrete contributions. Serialized keys, ciphertexts, build caches and large generated polynomial tables are excluded.
- [Affine checks](certificates/affine) start from the recorded Gram matrices and reference traces. Generating those Gram records from the original 4096-slot tables is outside this compact replay.
- [Discrete reconstruction](certificates/discrete) includes the public-table generator and independent fixed-point checks.

The 1024-slot table dump can be regenerated with `make crossparam`. The quick check uses its archived summary. The isolated timing data do not contain a compressed-reference timing point. See [the Lattigo license](LICENSE-Lattigo.txt) for the upstream library terms.
