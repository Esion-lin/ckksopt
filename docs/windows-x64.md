# Reproducing the Windows x86-64 measurements

Windows uses `cmd/bootexp/rss_windows.go` to record the peak working set in bytes after timing. Unix builds use `cmd/bootexp/rss_unix.go`. Heap use and serialized key/table sizes are separate quantities. All builds use the same layout, key-generation, input, clock and output-checking code. The optional AVX2 build replaces selected shared ring operations as described below.

## Replay the reported measurements

Run the commands from the directory containing `go.mod`. Only Python 3.9 or newer is needed to check the retained CSVs and reproduce the table and figure. Leave Python assertions enabled.

```text
python -B scripts/summarize_x64.py evidence/x86_64
python -B scripts/paper_panels.py
python -B scripts/compare_builds.py
python -B scripts/storage_rows.py
python -B scripts/check_paper.py
```

The first command optionally accepts a second argument naming a JSON output file. The second prints the LaTeX rows for Table 2 and the coordinates for Figure 2. The third checks all three Windows runs and regenerates Table 3 including the Apple silicon comparison. The fourth reconstructs Table 4. The last command checks all three tables and the plotted coordinates against the archived numerical rows. In the paper source bundle it also checks the LaTeX sections. The macOS data remain in `evidence/measurements`. The x86-64 runs and host metadata are under `evidence/x86_64`. The checker matches each arm's product, rotation, decomposition, key and byte counts to the corresponding original measurements before computing the new ratios.

## Collect fresh measurements

Use 64-bit Windows, a native amd64 Go toolchain and 64-bit Python. The recorded run used Go 1.27.4, Lattigo v6.2.0 and Python 3.12.16. The first build needs the Go modules listed in `go.mod`, whose digests are pinned by `go.sum`. Choose a fresh output directory and run one benchmark at a time. The largest working sets are several GiB.

```text
python -B scripts/run_windows.py build/windows-repeat --tuning --precision
```

The default run measures the matched schedules. The two optional switches add the tuning panel and the matched six-arm precision experiment. Each invocation runs the Go unit tests and vet before building. The default build uses four Go workers, GOAMD64=v1 and CGO_ENABLED=0. GOGC=15 limits allocation during setup on a machine with 16 GiB RAM. As on macOS, the isolated driver performs a collection before each trial and suspends GC throughout the timed interval. The timer starts at packing and stops after unpacking. Individual packing samples can be zero when the operation fits in one Windows clock tick. The paper uses the directly timed CtS and full intervals.

* `matched/controls.csv` contains the 6+6 and 7+5 standards and dual copy, all at (16,16).
* `controls/controls.csv` compares dual copy (8,16) with four standard schedules. This panel uses separate keys. An arm that occurs in both panels must be paired only within its own panel.
* For each panel, the first batch runs the arms in CSV order and the second reverses them. Each process generates new keys and warms up once. Pair the four trials by (batch, trial), using the same plaintext seed and independent encryption. Report the median of eight dual/standard ratios. The absolute times are medians of the eight observations per arm. A refresh win requires a strict ratio below one. The eight pairs form two groups of four sharing process keys.
* `matched16/ablation_6arm.csv` uses the same ciphertext within each comparison. Compare `W_toep_lateT` with `R1_lateT` for the matched repack-first ratios. Trials 0 through 6 under each of two keys give 14 pairs. Trials 7 and 8 are separate scale diagnostics. The CSV's built-in ratios use `R1_stock` instead. The runner records the SHA-256 digests of the regenerated public integer tables before the large binary dumps are omitted from the compact archive.
* `generalized_theorems.json` is the independent numerical check in Section 3. Recompute it with `python -B scripts/verify_generalized.py`. The output defaults to `build/results`. These floating-point checks do not measure encrypted latency.

The Linux driver `scripts/run-x86.sh` remains available for native Linux machines. Its additional experiments do not form part of the Windows measurements. No keys or ciphertexts are retained.

## Reproduce the two additional matched builds

The Ryzen 5 5600 supports the v3 target. These binaries require x86-64-v3, including AVX2. Execute the panels in sequence on the same machine. Run the default build above first to compare all three.

    python -B scripts/run_windows.py build/windows-v3 --variant v3
    python -B scripts/run_windows.py build/windows-avx2 --variant avx2
    python -B scripts/compare_builds.py build/windows-repeat build/windows-v3 build/windows-avx2

The archives are under `evidence/x86_64/v3` and `evidence/x86_64/avx2`. Table 3 combines those panels with the original Apple silicon and v1 panels. The added runs cover the matched schedules only. Each build has six fresh processes, 24 timed refreshes and output checks on every trial. All three arms run the same executable in each panel. Explicit SIMD applies at the shared Lattigo ring layer for every caller. The executable digest appears in each host record.

Both new builds set GOAMD64=v3. The second uses a separate module file and a private copy of the pinned Lattigo module. The generator in `scripts/simd_kernels.py` emits ten AVX2 routines with four uint64 coefficients per vector. They implement ordinary and lazy add/subtract, Barrett reduction, Montgomery multiplication and multiply-accumulate. Barrett reduction falls back to scalar code for reciprocals larger than uint32. Montgomery multiplication combines 32-bit partial products with explicit carries. The NTT butterfly loops keep their original implementations. Standard forward NTT output reduction uses the new code when eligible.

The runner executes `simd/differential_test.go.in` inside the copied ring package together with upstream tests before timing. It checks exact 64-bit results over nine moduli and lengths 8, 24, 1024 and 32768, including unaligned data, edge cases, random inputs, separate outputs and both in-place aliases. The test and generated source hashes are recorded in `kernel_checks.json`. To inspect freshly measured executables on the same machine, keep their build directories and run the following.

    python -B scripts/check_simd.py build/bootexp-v3.exe build/windows-v3
    python -B scripts/check_simd.py build/bootexp-avx2.exe build/windows-avx2

The check matches the executable SHA-256, inspects its ring code and verifies the generated source hashes for the AVX2 variant. The disassembly summaries count static instruction sites. Rebuilding in a different path can change the binary digest. The experiment compares layouts within each executable. Different builds ran at different times with independent keys. Comparing their absolute medians does not isolate the effect of a compiler flag or of SIMD.

## Check the regenerated tables

After a fresh run with `--precision`, run the following command with a new scratch directory. It copies the four public binaries, verifies their hashes against the fresh manifest and runs the original fixed-point calculation. This requires extra disk space.

    python -B scripts/verify_x64_tables.py build/windows-repeat/matched16 build/fresh-bounds

The reported Windows run differed from the Apple silicon archive in all four digests. See `evidence/x86_64/matched16/public.txt` and `evidence/main/tuned/public.txt`. The Windows norm intervals in `matched16/bound.json`, in units of 10^-18, are [147170, 147173] for standard and [110804, 110807] for dual copy. Dividing opposite endpoints gives an outward enclosure of [0.75288, 0.75292] for the ratio of Frobenius norms of encoding errors. These are public-table errors. The encrypted RMSE measurements use the raw six-arm CSV.

The compact replay checks the interval arithmetic from saved rational values. Regenerating the values requires the four binaries from a fresh run. Compare the manifest before attributing a new result to these specific tables. The archived block bounds and witnesses apply only to the original Apple silicon tables.
