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
| Equal and column-dependent splits | `half_split` and `column_revised` | 64 + 72 variant used for the affine certificates |

The ablation holds the dual-copy schedule at (8,8). The two timed schedules use feedback rounding and repack before the second rescaling. In the logs, `earlyT` and `lateT` describe the position of the rescaling relative to the last linear operations. The paper labels the position of **repacking** relative to rescaling.

## Transform and parameter names

- CtS and StC correspond to `CoeffsToSlots` and `SlotsToCoeffs`. Modulus raising and modular reduction correspond to `ModUp` and `EvalMod`. The last fold and repacking maps are C and T.
- The main Lattigo v6.2.0 configuration is derived from `N15QP880H16384H32`. Both n = 4096 and n = 1024 use it. The larger ring uses `N16QP1546H192H32` with the overrides defined by the experiment.
- The DFT uses `HomomorphicEncode`, `BitReversed=false`, `RepackImagAsReal`, `Levels=[1,1]`. The reference uses `LogBSGSRatio=2`. Dual-copy schedules have per-stage values [2,2] or [2,4]. The normalized first prime is `QDiff`.
- The squared-input cases are `consumed_real_square` and `consumed_rescaled_matched`. The latter changes the declared scale. `seed1701`, `seed1702` and `seed1703` are the random inputs. `high_same`, `half_same`, `high_reverse` and `mixed_amplitude` are the structured inputs.
- Downstream operations are `square`, `cross`, `mixed` and `chain`. The peak columns of Table 2 refer to `chain`, the squared product of the first two outputs.

## Reading the data

Table 1 uses the affine and discrete certificates plus `cert_n1024.json`. Table 2 reports the first eight input cases per key from `ablation_6arm.csv`. Table 3 uses `isolated_n32768_p4.csv`, `isolated_n32768_p1.csv`, `isolated_n65536_p4.csv` and the process metadata. The preliminary interleaved timing experiment is separate. Table 4 uses the operation and byte counts. Its compressed reference has a storage measurement only in the comparison shown.

The ratios for n = 1024 are arithmetic means of paired errors divided by their reference errors. The isolated-process latency ratios and the main precision ratios are medians of paired ratios. The large-ring CtS error was sampled during warm-up.
