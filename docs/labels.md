# Experiment labels

The identifiers below match the stored CSV and JSON files.

| Paper terminology | Implementation label | Interpretation |
| --- | --- | --- |
| Standard | `R1_stock` or `R1` | 64 + 127 diagonals, repacking after the second rescaling |
| Standard, in place | `R1_inplace` | Standard matrices and order, reusing the input buffer |
| Standard, repack first | `R1_lateT` | Standard matrices with repacking before the second rescaling |
| Dual copy, nearest, after | `W_naive_earlyT` | Nearest-integer rounding, rescale then fold and repack |
| Dual copy, nearest, before | `W_naive_lateT` | Nearest-integer rounding, fold and repack then rescale |
| Dual copy, feedback, after | `W_toep_earlyT` | Toeplitz feedback, rescale then fold and repack |
| Dual copy, feedback, before | `W_toep_lateT` | Toeplitz feedback, fold and repack then rescale |
| Dual copy (8,8) | `W_opt29` | 29 body automorphisms, 19 decompositions including repacking |
| Dual copy (8,16) | `W_keyopt` | 33 body automorphisms, 15 decompositions including repacking |
| Standard 6+6, tuned | `std66_16_16` | 64 + 127 diagonals with steps (16,16) |
| Standard 7+5 | `std75_16_8`, `std75_16_16` | 128 + 63 diagonals with steps (16,8) and (16,16) |
| Dual copy (16,16) | `dual16_16` | 37 body automorphisms, 11 decompositions including repacking |
| Equal and column-dependent splits | `half_split` and `column_revised` | 64 + 72 variant used for the affine certificates |

Within an ablation the labels refer to a fixed pair of schedules, given by the folder below. The timed dual-copy schedules use feedback rounding and repack before the second rescaling. In the logs, `earlyT` and `lateT` describe the position of the rescaling relative to the last linear operations. The paper labels the position of **repacking** relative to rescaling.

## Transform and parameter names

- CtS and StC correspond to `CoeffsToSlots` and `SlotsToCoeffs`. Modulus raising and modular reduction correspond to `ModUp` and `EvalMod`. The last fold and repacking maps are C and T.
- The main Lattigo v6.2.0 configuration is derived from `N15QP880H16384H32`. Both n = 4096 and n = 1024 use it. The larger ring uses `N16QP1546H192H32` with the overrides defined by the experiment.
- The DFT uses `HomomorphicEncode`, `BitReversed=false`, `RepackImagAsReal`, `Levels=[1,1]`. The default reference uses `LogBSGSRatio=2`. Dual-copy schedules have per-stage values [2,2], [2,4] or [4,4]. The tuned reference selects BSGS ratios for the requested baby steps. The normalized first prime is `QDiff`.
- The squared-input cases are `consumed_real_square` and `consumed_rescaled_matched`. The latter changes the declared scale. `seed1701`, `seed1702` and `seed1703` are the random inputs. `high_same`, `half_same`, `high_reverse` and `mixed_amplitude` are the structured inputs.
- Downstream operations are `square`, `cross`, `mixed` and `chain`. The peak columns of Table 2 refer to `chain`, the squared product of the first two outputs.

## Reading the data

The Apple silicon measurements are under `evidence/measurements/`. The corresponding Windows panels are `evidence/x86_64/{matched16,controls,matched}/`. The Windows archive includes the host record, raw CSVs, per-process metadata, public table digests, fixed-point norm calculation and a summary. The v3 and AVX2 subdirectories contain additional timing panels.

- Section 4 uses `evidence/main/` and `evidence/main/tuned/` for the 128-product comparison against each standard table. Each folder contains a separate signed witness. The 65-consecutive-slot guarantee concerns the 136-product variant only. Table 1 uses the affine and discrete certificates and `cert_n1024.json`.
- Table 2 uses `matched16/ablation_6arm.csv` with both layouts at (16,16). The root ablation and `schedule16/` use dual-copy (8,8) and (8,16) against standard (8,16). Trial numbers 0 through 6 enter the 14 paired ratios. Numbers 7 and 8 isolate the off-scale square and the control that resets the scale metadata. The table uses `R1_stock` as denominator. The abstract and matched precision comparison use `R1_lateT` to hold the repacking order fixed.
- Table 3 uses `matched/controls.csv` in each of `evidence/measurements`, `evidence/x86_64`, `evidence/x86_64/v3` and `evidence/x86_64/avx2`. The last two builds both target v3. The last build shares AVX2 ring kernels across all three layouts. For each build, pair by batch and trial. Divide each dual-copy time by the paired reference time before taking the median. The two orders use separate processes. Four trials in each process share keys. Figure 2 shows the eight pairs against `std66_16_16` on each of Apple silicon and Windows v1.
- The separate five-configuration comparison in Section 6.1 uses `controls/controls.csv` on Apple silicon and Windows v1. Run `python -B scripts/paper_panels.py --extended` for all the scheduling rows. The additional Apple silicon measurements in Section 6.3 use `isolated_n32768_p4.csv`, `isolated_n32768_p1.csv` and `isolated_n65536_p4.csv`.
- Table 4 uses process metadata from `isolated_meta/` and `matched/`. Add serialized key bytes and table bytes before rounding to decimal GB. The compressed reference is a storage comparison only. The script uses the block widths checked by `exportPublic` in `cmd/bootexp/controls.go` to obtain 375128064 bytes. To repeat the block equality test, run the public-table generator.
- The paired precision paragraph in Section 5 uses the ratio of `W_toep_lateT` to `R1_lateT` for each trial, including the peak error of `chain`. A ratio of table medians cannot recover this statistic. The ratios at n = 1024 are arithmetic means.
