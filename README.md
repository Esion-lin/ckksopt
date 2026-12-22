# CKKS coefficient-to-slot experiments

This repository evaluates a two-stage coefficient-to-slot transform for sparsely packed CKKS ciphertexts. The first stage writes two shifted copies of its output. A second-stage rotation can then serve both sides of a block boundary. For 4096 logical slots, the number of plaintext–ciphertext products falls from 191 to 128 with two rescalings.

## Cross-platform results

[Raw Windows trials](evidence/x86_64/) and [Apple silicon trials](evidence/measurements/) use the same two rescaling levels and four workers. The comparison below fixes both baby steps at 16 and repacks before the second rescaling. Each entry is one minus the median of eight within-build latency ratios against standard 6+6. Each layout has two processes in opposite batch orders, with four measured trials per process sharing keys.

| Platform and build | CtS time saved | Refresh time saved |
| --- | ---: | ---: |
| Apple silicon | 16.7% | 7.9% |
| Ryzen 5 5600, Windows v1 | 17.1% | 8.1% |
| Ryzen 5 5600, Windows v3 | 16.7% | 8.7% |
| Ryzen 5 5600, Windows v3 with shared AVX2 kernels | 16.3% | 8.4% |

All three layouts in the AVX2 panel use the same vectorized routines. The differences between rows do not measure the speedup of AVX2 itself. See the [Windows reproduction instructions](docs/windows-x64.md) and [configuration guide](docs/labels.md).

## Start with the archived results

Run the commands from the repository root. Verification uses make and the Python 3 standard library. Python 3.9 or later is recommended. Keep assertions enabled.

```sh
make verify
make algebra
```

The first command recomputes both affine bounds from the archived Gram data, checks the two discrete error witnesses from their contributions, checks the stored summaries and regenerates the statistics from CSV files in a temporary directory. It also compares the regenerated entries for Tables 2–4 and Figure 2 against the numerical data extracted from the article. The second command runs 12 numerical transform comparisons, checks 11 private-interval cases and evaluates perturbation radii. The names of the legacy theorem fields in the JSON records predate the paper's current numbering.

## Build and test

Use Go 1.24 or later with Lattigo v6.2.0. Both Go modules include their dependency versions and checksums. The first build needs access to the modules unless they are cached. The original measurements came from macOS on Apple silicon with 24 GB of unified memory. The Windows driver records the process peak working set after the timed trials.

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

## Reproduce on Linux x86-64

Use a native x86-64 Linux host with Go 1.24 or later, Python 3.9 or later, GNU Make and Bash. Use a quiet machine with memory comparable to the 24 GB Apple silicon host or more. Leave several GB of free disk space for Go modules and generated tables. Run one of the following from the extracted repository.

```sh
bash scripts/run-x86.sh
# To also run the original single-worker, four-worker and N=65536 experiments
bash scripts/run-x86.sh --full
```

The driver checks the platform and build, replays the archived checks, runs the tuning and matched timing panels in reversed orders, then measures all three six-arm precision comparisons. Each invocation creates a private result directory under `build/x86.*` and prints its path. Keep `platform.txt`, `run.log`, `summary.txt`, the CSVs and the JSON metadata. The driver does not upload data. The additional x86-64 measurements in this copy use native Windows.

## Interpretation

The primary comparison fixes the (16,16) baby steps and repacks before the second rescaling on both sides. Four workers, two process orders, four trials per order and one warm-up per process give eight pairs. Timings pair input seeds across fresh keys. Precision comparisons use the same ciphertext in each arm. The two types of pairs are distinct.

| Layout | Products | Rotations | Decompositions | CtS ms | Refresh ms | Keys + tables GB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Standard 6+6 | 191 | 40 | 14 | 785.0 | 1595.9 | 4.453 |
| Dual copy | 128 | 37 | 11 | 654.3 | 1473.2 | 3.904 |

Median paired ratios are 0.832830 and 0.920817 for CtS and refresh latency. The (16,16) precision study gives ratios of 0.786796 and 1.000286 against standard with repacking first. Excluding the two diagnostic cases leaves 14 pairs per schedule. See [the reading guide](docs/labels.md) for denominators, control paths and raw measurements.

## Reconstruct the public tables

On Apple silicon with Apple Clang, Accelerate, Python and Go, run `make reconstruct`. This creates a fresh directory in `build/`. The generator reverses the BSGS pre-rotations, checks the baseline compression, compares all three dual-copy schedules and rebuilds the integer block bounds against both standard encodings. It then regenerates the projection weights, affine Gram records, window bounds and witnesses. Reconstruction uses exact hashes for the published tables and the projection weight matrix. Floating-point changes in table generation across platforms may change hashes. Portable verification from stored data uses `make verify`.

## Repository layout

- [Experiment labels](docs/labels.md) maps the paper's terminology to identifiers in the data.
- [Go experiment driver](cmd/bootexp) contains the transform, quantization and timing code.
- [Analysis scripts](scripts) regenerate the statistics and check the numerical results.
- [Evidence](evidence) contains the archived CSVs, process metadata, affine projection statistics and discrete contributions. Serialized keys, ciphertexts, build caches and large generated polynomial tables are excluded.
- [Affine checks](certificates/affine) start from the recorded Gram matrices and reference traces. Generating those Gram records from the original 4096-slot tables is outside this compact replay.
- [Discrete reconstruction](certificates/discrete) includes the public-table generator and independent fixed-point checks.

The 1024-slot table dump can be regenerated with `make crossparam`. The quick check uses its archived summary. The isolated timing data do not contain a compressed-reference timing point. See [the Lattigo license](LICENSE-Lattigo.txt) for the upstream library terms.
