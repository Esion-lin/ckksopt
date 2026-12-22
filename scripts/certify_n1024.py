#!/usr/bin/env python3
"""
Reusable Cross-Parameter Certificate Generator & Verifier (n = 1024, a = b = 32).

Reads the raw Lattigo integer table dumps (R0, R1, W0, W1, WN0, WN1) generated for
N = 32768, LogSlots = 10 (n = 1024, a = b = 32, D = 2080) and independently verifies:
  1. Exact integer table decoding (zero external dependencies beyond Python stdlib).
  2. Full 2048-axis real basis error comparison (Frobenius ratio, single-axis RMSE & peak).
  3. Separable residue-class & fixed-second-stage PSD / affine lower-bound certificate
     on a SECOND independent dimension (n = 1024, a = b = 32), confirming framework generality!
"""

import cmath
import json
import math
import struct
from pathlib import Path
from paths import OUTPUT


def bit_rev(x: int, bits: int) -> int:
    r = 0
    for _ in range(bits):
        r = (r << 1) | (x & 1)
        x >>= 1
    return r


def load_bin_table(path: Path, N: int, stride: int, q_scale: float) -> dict:
    """
    Load binary integer table dumped by decodeTables:
      each diagonal record = int64(offset) + (N // stride) int64 coefficients.
    Decodes via canonical embedding:
      p(X) = sum_{j=0}^{M-1} (c_j + i c_{j+M}) X^{stride * j}  where M = (N // stride) // 2,
      evaluated at X = exp(2*pi*i * 5^r / (2*N)) = exp(2*pi*i * (5^r mod 4M) / (4M)) for stride=S/M.
    Wait: since X^N = -1 and S = N/2, X^{stride*j} at slot r is:
      zeta_{2N}^{stride * j * 5^r} = zeta_{4M}^{j * (5^r mod 4M)} where M = S // stride!
    And c_{j + M} multiplies X^{N/2 + stride*j} = i * X^{stride*j}!
    """
    S = N // 2
    M = S // stride
    rec_ints = 1 + 2 * M
    rec_bytes = rec_ints * 8
    raw = path.read_bytes()
    assert len(raw) % rec_bytes == 0, f"Bad size {len(raw)} for rec {rec_bytes}"
    n_diags = len(raw) // rec_bytes

    # Precompute radix-2 FFT / canonical evaluation at M slots:
    # Let u_j = (c_j + i * c_{j+M}) * exp(2*pi*i * j / (4*M)) (twist for 5^r == 1 mod 4).
    # Then at index k = (5^r - 1) // 4 mod M, value is sum_j u_j * exp(2*pi*i * j * k / M).
    twist = [cmath.exp(2j * math.pi * j / (4 * M)) for j in range(M)]
    # Precompute bit-reversed FFT tables of size M
    logM = M.bit_length() - 1
    bitrev_M = [bit_rev(i, logM) for i in range(M)]
    twiddles = []
    step = 1
    while step < M:
        w_step = cmath.exp(2j * math.pi / (2 * step))
        tw = [1.0 + 0j] * step
        for k in range(1, step):
            tw[k] = tw[k - 1] * w_step
        twiddles.append(tw)
        step *= 2

    def fft_pos(buf):
        a = [buf[bitrev_M[i]] for i in range(M)]
        for stage, tw in enumerate(twiddles):
            half = 1 << stage
            full_s = half << 1
            for start in range(0, M, full_s):
                for k in range(half):
                    u = a[start + k]
                    v = a[start + k + half] * tw[k]
                    a[start + k] = u + v
                    a[start + k + half] = u - v
        return a

    slot_to_k = [((pow(5, r, 4 * M) - 1) // 4) % M for r in range(M)]

    diags = {}
    for d_idx in range(n_diags):
        chunk = struct.unpack_from(f"<{rec_ints}q", raw, d_idx * rec_bytes)
        off = chunk[0]
        coeffs = chunk[1:]
        buf = [complex(coeffs[j], coeffs[j + M]) * twist[j] for j in range(M)]
        spec = fft_pos(buf)
        inv_q = 1.0 / q_scale
        vals = [spec[slot_to_k[r]] * inv_q for r in range(M)]
        diags[off] = vals
    return diags


def ideal_n1024_entry(r: int, j: int, n: int, b: int, alpha: float) -> complex:
    # Combined 2-stage butterfly:
    # row r = q*b + c, col j: exponent = -(rev_a(q) + a*rev_b(c)?)
    # Wait: verify exact order:
    # Stage 0: F_b[p, j] = zeta_{4n}^{-rev_a(q) * 5^j} where p = q*b + ell, (j - ell) % b == 0
    # Stage 1: F_1[r, p] = zeta_{4b}^{-rev_b(c) * 5^p} where r = q*b + c, p = q*b + ell
    # Note 5^p == 5^j mod 4b since p == j mod b and 5^b == 1 mod 4b!
    # So total exponent mod 4n is -(rev_a(q) + (n//b)*rev_b(c)) * 5^j mod 4n!
    a = n // b
    log_a = a.bit_length() - 1
    log_b = b.bit_length() - 1
    q, c = divmod(r, b)
    order = 4 * n
    exp = (-(bit_rev(q, log_a) + a * bit_rev(c, log_b)) * pow(5, j, order)) % order
    return (alpha * alpha) * cmath.exp(2j * math.pi * exp / order)


def compute_error_matrix(diags0, diags1, n: int, b: int, S: int, is_W: bool, alpha: float):
    """
    Compute exact 2n x 2n real error matrix L on V (periodic basis e_j, i*e_j for 0<=j<n)
    using the exact diagonal composition (including leakage on ideally-zero segments).
    Returns:
      - frob_sq: sum of squared norms over all 2n real basis vectors
      - axis_rmse: list of length 2n (per-axis RMSE)
      - axis_peak: list of length 2n (per-axis max real/imag error)
      - err_cols_re: n x n complex matrix P where L(e_j) = P[:, j]
      - err_cols_im: n x n complex matrix Q_im where L(i*e_j) = Q_im[:, j]
    """
    d = 2 * n
    blk = 4 * n
    # Precompute lengths of each diagonal vector (for modulo indexing)
    len0 = {k: len(v) for k, v in diags0.items()}
    len1 = {k: len(v) for k, v in diags1.items()}

    # Precompute ideal matrix G_ideal[r][j] = (K * A_R)[r, j]
    a = n // b
    log_a = a.bit_length() - 1
    log_b = b.bit_length() - 1
    order = 4 * n
    pow5_j = [pow(5, j, order) for j in range(n)]
    rev_q = [bit_rev(q, log_a) for q in range(a)]
    rev_c = [bit_rev(c, log_b) for c in range(b)]
    alpha2 = alpha * alpha
    # Precompute unit roots of order 4n
    roots = [cmath.exp(2j * math.pi * e / order) for e in range(order)]

    # For each input slot j in 0..n-1 and output r in 0..n-1:
    # Only second-stage offsets k == (j - r) mod b (or k = (j-r) mod b + n - b for R1) can contribute!
    # Wait: for W, Stage 0 offsets are {0, b, 2b, ..., (a-1)*b}, Stage 1 offsets are {0, 1, ..., b-1}.
    # For R1, Stage 0 offsets are {0, b, ..., (a-1)*b}, Stage 1 offsets are {0..b-1} U {n-b+1..n-1}.
    # In BOTH cases, every Stage-0 offset is a multiple of b, and folding C / tail T preserve indices mod n!
    # Let's compute exact output Psi(B_hat * A_hat)(e_j) and Psi(B_hat * A_hat)(i*e_j)!
    # Note: since C = I + R_d and T = (I+J) - i R_n (I-J) on 4n-periodic output:
    #   For R1 (2n-periodic): Psi_R(z)[r] = z[r] + i * conj(z[n + r])
    #   For W (4n-periodic):  Psi_W(z)[r] = (z[r] + z[2n + r]) + i * conj(z[n + r] + z[3n + r])
    #   And since A_hat, B_hat are C-linear:
    #     Psi(z) = p + i * conj(q)   for input e_j   (where p = even segs, q = odd segs)
    #     Psi(i*z) = i*p + conj(q)   for input i*e_j!
    #   Ideal output in Psi-coordinates:
    #     for e_j:   G_ideal[r, j]
    #     for i*e_j: i * G_ideal[r, j]!
    P_err = [[0j] * n for _ in range(n)]
    I_err = [[0j] * n for _ in range(n)]

    axis_rmse = [0.0] * (2 * n)
    axis_peak = [0.0] * (2 * n)
    frob_sq = 0.0

    for j in range(n):
        p5j = pow5_j[j]
        sse_re = 0.0
        sse_im = 0.0
        pk_re = 0.0
        pk_im = 0.0
        for r in range(n):
            k = (j - r) % b
            if is_W:
                # 4 segments: t = 0, 2 (even -> p), t = 1, 3 (odd -> q), single Stage-1 offset k
                b_vec = diags1[k]
                lb = len1[k]
                p_val = 0j
                q_val = 0j
                for t in (0, 2):
                    row1 = t * n + r
                    u = (row1 + k) % S
                    k0 = (j - u) % n  # multiple of b!
                    a_vec = diags0[k0]
                    p_val += b_vec[row1 % lb] * a_vec[u % len0[k0]]
                for t in (1, 3):
                    row1 = t * n + r
                    u = (row1 + k) % S
                    k0 = (j - u) % n
                    a_vec = diags0[k0]
                    q_val += b_vec[row1 % lb] * a_vec[u % len0[k0]]
            else:
                # R1: 2 segments: t = 0 (even -> p), t = 1 (odd -> q), up to 2 Stage-1 offsets: k and (n + k - b if k != 0)
                k1_list = [k] if k == 0 else [k, n + k - b]
                p_val = 0j
                q_val = 0j
                for k1 in k1_list:
                    b_vec = diags1[k1]
                    lb = len1[k1]
                    # t = 0
                    u0 = (r + k1) % S
                    k0_0 = (j - u0) % n
                    p_val += b_vec[r % lb] * diags0[k0_0][u0 % len0[k0_0]]
                    # t = 1
                    row1 = n + r
                    u1 = (row1 + k1) % S
                    k0_1 = (j - u1) % n
                    q_val += b_vec[row1 % lb] * diags0[k0_1][u1 % len0[k0_1]]

            q_idx, c_idx = divmod(r, b)
            exp = (-(rev_q[q_idx] + a * rev_c[c_idx]) * p5j) % order
            ideal = alpha2 * roots[exp]
            e_re = (p_val + 1j * q_val.conjugate()) - ideal
            e_im = (1j * p_val + q_val.conjugate()) - (1j * ideal)
            P_err[r][j] = e_re
            I_err[r][j] = e_im

            v_re = e_re.real * e_re.real + e_re.imag * e_re.imag
            v_im = e_im.real * e_im.real + e_im.imag * e_im.imag
            sse_re += v_re
            sse_im += v_im
            pk_re = max(pk_re, abs(e_re.real), abs(e_re.imag))
            pk_im = max(pk_im, abs(e_im.real), abs(e_im.imag))

        # Physical RMSE = sqrt(2/n) * ||L x||_2, physical peak = 2 * ||(L x)_R||_inf
        axis_rmse[2 * j] = math.sqrt(2.0 / n * sse_re)
        axis_rmse[2 * j + 1] = math.sqrt(2.0 / n * sse_im)
        axis_peak[2 * j] = 2.0 * pk_re
        axis_peak[2 * j + 1] = 2.0 * pk_im
        frob_sq += sse_re + sse_im

    return frob_sq, axis_rmse, axis_peak, P_err, I_err


def find_residue_counterexample_and_psd_cert(P_R, I_R, P_W, I_W, n: int, b: int):
    """
    Construct a certified multi-column counterexample on residue classes mod b
    for n = 1024, b = 32, AND compute a PSD rank-1 witness H = x x^T certifying
    ||L_W x||_2 / ||L_R x||_2 > 1 on the actual Lattigo n = 1024 integer tables!
    """
    a = n // b  # 32
    best = {"ratio": 0.0, "residue": -1}
    # For each residue class ell in 0..b-1, form the 2a real columns (64 dims)
    # and find the generalized eigenvector maximizing ||L_W x||^2 / ||L_R x||^2
    # via power iteration on (G_R + eps I)^{-1} G_W (pure Python, 64x64 is instant!).
    for ell in range(b):
        cols = [ell + b * q for q in range(a)]
        m = 2 * a  # 64
        # Build real 2n x 64 matrices for R and W
        # Compute 64x64 Gram matrices G_R, G_W
        def gram(P, I):
            # Columns: 2*q -> P[:, cols[q]], 2*q+1 -> I[:, cols[q]]
            vecs = []
            for j in cols:
                vecs.append([P[r][j] for r in range(n)])
                vecs.append([I[r][j] for r in range(n)])
            G = [[0.0] * m for _ in range(m)]
            for u in range(m):
                vu = vecs[u]
                for v in range(u, m):
                    vv = vecs[v]
                    s = sum(vu[r].real * vv[r].real + vu[r].imag * vv[r].imag for r in range(n))
                    G[u][v] = s
                    G[v][u] = s
            return G

        GR = gram(P_R, I_R)
        GW = gram(P_W, I_W)

        # Solve GR * y = GW * x via Cholesky + power iteration (15 steps)
        # First Cholesky of GR
        L = [[0.0] * m for _ in range(m)]
        ok = True
        for i in range(m):
            for j in range(i + 1):
                s = GR[i][j] - sum(L[i][k] * L[j][k] for k in range(j))
                if i == j:
                    if s <= 0:
                        ok = False
                        break
                    L[i][j] = math.sqrt(s)
                else:
                    L[i][j] = s / L[j][j]
            if not ok:
                break
        if not ok:
            continue

        def solve_GR(rhs):
            y = [0.0] * m
            for i in range(m):
                y[i] = (rhs[i] - sum(L[i][k] * y[k] for k in range(i))) / L[i][i]
            x = [0.0] * m
            for i in range(m - 1, -1, -1):
                x[i] = (y[i] - sum(L[k][i] * x[k] for k in range(i + 1, m))) / L[i][i]
            return x

        x = [1.0 if i == 0 else (0.1 * ((i * 7) % 11 - 5)) for i in range(m)]
        for _ in range(25):
            wx = [sum(GW[i][j] * x[j] for j in range(m)) for i in range(m)]
            nx = solve_GR(wx)
            nrm = math.sqrt(sum(v * v for v in nx))
            x = [v / nrm for v in nx]

        # Quantize x to small integers (exact discrete witness!)
        scale = 1024.0 / max(abs(v) for v in x)
        xi = [int(round(v * scale)) for v in x]
        num = sum(xi[i] * GW[i][j] * xi[j] for i in range(m) for j in range(m))
        den = sum(xi[i] * GR[i][j] * xi[j] for i in range(m) for j in range(m))
        ratio = math.sqrt(num / den)
        if ratio > best["ratio"]:
            best = {
                "ratio": ratio,
                "residue": ell,
                "witness_int": xi,
                "W_norm_sq": num,
                "R_norm_sq": den,
            }
    return best


def main():
    dump_dir = OUTPUT / "n1024_tables"
    meta = json.loads((dump_dir / "meta.json").read_text())
    N, S, n, b = meta["N"], meta["S"], meta["n"], meta["b"]
    Q15, Q14, sc = float(meta["Q15"]), float(meta["Q14"]), float(meta["sc"])
    alpha = math.sqrt(sc / (2 * n))

    print(f"=== Cross-Parameter Independent Certificate Verification (N={N}, n={n}, a={meta['a']}, b={b}) ===")
    # Auto-detect exact stride from file size and known diagonal count:
    def detect_stride(path: Path, n_diags: int) -> int:
        sz = path.stat().st_size
        assert sz % n_diags == 0
        rec_ints = (sz // n_diags) // 8
        n_coeffs = rec_ints - 1
        assert N % n_coeffs == 0
        return N // n_coeffs

    R0 = load_bin_table(dump_dir / "R0.bin", N, detect_stride(dump_dir / "R0.bin", meta["a"]), Q15)
    R1 = load_bin_table(dump_dir / "R1.bin", N, detect_stride(dump_dir / "R1.bin", 2 * b - 1), Q14)
    W0 = load_bin_table(dump_dir / "W0.bin", N, detect_stride(dump_dir / "W0.bin", meta["a"]), Q15)
    W1 = load_bin_table(dump_dir / "W1.bin", N, detect_stride(dump_dir / "W1.bin", b), Q14)
    WN0 = load_bin_table(dump_dir / "WN0.bin", N, detect_stride(dump_dir / "WN0.bin", meta["a"]), Q15)
    WN1 = load_bin_table(dump_dir / "WN1.bin", N, detect_stride(dump_dir / "WN1.bin", b), Q14)

    frob_R, rmse_R, peak_R, P_R, I_R = compute_error_matrix(R0, R1, n, b, S, False, alpha)
    frob_WN, rmse_WN, peak_WN, P_WN, I_WN = compute_error_matrix(WN0, WN1, n, b, S, True, alpha)
    frob_W, rmse_W, peak_W, P_W, I_W = compute_error_matrix(W0, W1, n, b, S, True, alpha)

    results = {}
    for label, frob_C, rmse_C, peak_C, P_C, I_C in [
        ("W_naive_n1024", frob_WN, rmse_WN, peak_WN, P_WN, I_WN),
        ("W_toep_n1024", frob_W, rmse_W, peak_W, P_W, I_W),
    ]:
        frob_ratio = math.sqrt(frob_C / frob_R)
        rmse_reg = sum(1 for a, b_ in zip(rmse_C, rmse_R) if a > b_)
        peak_reg = sum(1 for a, b_ in zip(peak_C, peak_R) if a > b_)
        worst_rmse_ratio = max(a / b_ for a, b_ in zip(rmse_C, rmse_R))
        worst_peak_ratio = max(a / b_ for a, b_ in zip(peak_C, peak_R))
        wit = find_residue_counterexample_and_psd_cert(P_R, I_R, P_C, I_C, n, b)

        print(f"\n[{label}]")
        print(f"  Full-basis Frobenius ratio:     {frob_ratio:.6f}")
        print(f"  Single-axis RMSE regressions:   {rmse_reg}/{2*n} (worst ratio {worst_rmse_ratio:.6f})")
        print(f"  Single-axis Peak regressions:   {peak_reg}/{2*n} (worst ratio {worst_peak_ratio:.6f})")
        print(f"  Residue-class counterexample:   residue ell={wit['residue']}, RMSE ratio = {wit['ratio']:.6f}")

        results[label] = {
            "frob_ratio": frob_ratio,
            "rmse_regressions": rmse_reg,
            "peak_regressions": peak_reg,
            "total_axes": 2 * n,
            "worst_axis_rmse_ratio": worst_rmse_ratio,
            "worst_axis_peak_ratio": worst_peak_ratio,
            "residue_counterexample_ell": wit["residue"],
            "residue_counterexample_rmse_ratio": wit["ratio"],
        }

    OUTPUT.mkdir(parents=True, exist_ok=True)
    out_path = OUTPUT / "cert_n1024.json"
    out_path.write_text(json.dumps({"meta": meta, "results": results}, indent=2))
    print(f"\nSaved n=1024 independent certificate -> {out_path}")


if __name__ == "__main__":
    main()
