"""Generate the AVX2 ring kernels for the native amd64/v3 benchmark.

All inputs are uint64. The 256-bit vectors contain four independent coefficients.
Do not enable this module outside the GOAMD64=v3 build.
"""
from pathlib import Path

OPS = {
    "addvec":"Add", "addlazyvec":"AddLazy", "subvec":"Sub", "sublazyvec":"SubLazy",
    "reducevec":"Reduce", "reducelazyvec":"ReduceLazy",
    "mulcoeffsmontgomeryvec":"Mul", "mulcoeffsmontgomerylazyvec":"MulLazy",
    "mulcoeffsmontgomerythenaddvec":"MulAdd",
    "mulcoeffsmontgomerylazythenaddlazyvec":"MulLazyAddLazy",
}

# A 64x64 product from four 32x32 partial products. After adding the high half
# of p00 to p01, only the low half of that sum is added to p10. This accounts
# for the middle carry without ever overflowing either 64-bit intermediate.
def product(x, xh, y, yh, high, need_low):
    code = f"""
    VPMULUDQ {x}, {y}, Y4
    VPMULUDQ {x}, {yh}, Y5
    VPMULUDQ {xh}, {y}, Y6
    VPMULUDQ {xh}, {yh}, {high}
    VPSRLQ $32, Y4, Y8
    VPADDQ Y8, Y5, Y5
    VPAND Y14, Y5, Y8
    VPADDQ Y8, Y6, Y6
    VPSRLQ $32, Y5, Y5
    VPSRLQ $32, Y6, Y8
    VPADDQ Y5, {high}, {high}
    VPADDQ Y8, {high}, {high}
"""
    if need_low:
        code += """    VPSLLQ $32, Y6, Y6
    VPBLENDD $170, Y6, Y4, Y4
"""
    return code

# dst = low64(a*b), including both cross terms. Inputs may be overwritten by
# dst only after the partial products have been formed.
def low(a, ah, b, bh, dst):
    return f"""    VPMULUDQ {a}, {bh}, Y5
    VPMULUDQ {ah}, {b}, Y6
    VPMULUDQ {a}, {b}, {dst}
    VPADDQ Y6, Y5, Y5
    VPSLLQ $32, Y5, Y5
    VPADDQ Y5, {dst}, {dst}
"""

def credit(q="Y12"):
    # Unsigned comparisons via a sign-bit flip. The output matches CRed
    # even if the input is outside the canonical interval [0,2q).
    return f"""    VPXOR Y15, Y0, Y2
    VPXOR Y15, {q}, Y3
    VPCMPGTQ Y2, Y3, Y2
    VPANDN {q}, Y2, Y2
    VPSUBQ Y2, Y0, Y0
"""

def vector_op(op):
    s = "    VMOVDQU (SI), Y0\n"
    if op.startswith("Reduce"):
        # floor(2^64/q) fits uint32 on the fast path, and so does the quotient.
        s += """    VPSRLQ $32, Y0, Y1
    VPMULUDQ Y10, Y0, Y2
    VPMULUDQ Y10, Y1, Y3
    VPSRLQ $32, Y2, Y2
    VPADDQ Y2, Y3, Y3
    VPSRLQ $32, Y3, Y3
    VPMULUDQ Y3, Y12, Y4
    VPMULUDQ Y3, Y13, Y5
    VPSLLQ $32, Y5, Y5
    VPSUBQ Y4, Y0, Y0
    VPSUBQ Y5, Y0, Y0
"""
    elif op.startswith("Mul"):
        s += """    VMOVDQU (DI), Y1
    VPSRLQ $32, Y0, Y2
    VPSRLQ $32, Y1, Y3
"""
        s += product("Y0","Y2","Y1","Y3","Y7",True)
        s += "    VPSRLQ $32, Y4, Y3\n"
        s += low("Y4","Y3","Y10","Y11","Y0")
        s += "    VPSRLQ $32, Y0, Y2\n"
        s += product("Y0","Y2","Y12","Y13","Y1",False)
        s += "    VPSUBQ Y1, Y7, Y0\n    VPADDQ Y12, Y0, Y0\n"
        if op == "MulAdd":
            s += credit()
        if "Add" in op:
            s += "    VPADDQ (DX), Y0, Y0\n"
    elif op.startswith("Sub"):
        s += "    VPADDQ Y12, Y0, Y0\n    VPSUBQ (DI), Y0, Y0\n"
    else:
        s += "    VPADDQ (DI), Y0, Y0\n"
    if "Lazy" not in op:
        s += credit()
    return s+"    VMOVDQU Y0, (DX)\n"

def generate(folder, ops=OPS):
    src = (folder/"vec_ops.go").read_text()
    go = "package ring\n\n"
    asm = '#include "textflag.h"\n\n'
    for old,op in ops.items():
        signature = src.split("func "+old+"(",1)[1].split(") {",1)[0]
        extra = ""
        if op.startswith("Reduce"):
            args = "p1,p1,p2,modulus,bredconstant[0]"
            extra = " && bredconstant[0] <= 0xffffffff"
        else:
            args = "p1,p2,p3,"+("0" if op=="AddLazy" else "modulus")
            args += ",mredconstant" if op.startswith("Mul") else ",0"
        p, y, z, q, k = args.split(",")
        guard = "len(p1) >= 8 && len(p1)%8 == 0 && len(p2) >= len(p1)"
        if z=="p3":
            guard += " && len(p3) >= len(p1)"
        # Original functions remain available for scalar fallback and tests.
        src = src.replace("func "+old+"(", "func scalar_"+old+"(",1)
        go += f"""//go:noescape
func avx{op}(x, y, z *uint64, n int, q, k uint64)

func {old}({signature}) {{
    if {guard}{extra} {{
        avx{op}(&{p}[0], &{y}[0], &{z}[0], len(p1), {q}, {k})
        return
    }}
    scalar_{old}({', '.join(signature.replace(' []uint64','').replace(' [2]uint64','').replace(' uint64','').split(', '))})
}}

"""
        asm += f"""TEXT ·avx{op}(SB),NOSPLIT,$0-48
    MOVQ x+0(FP), SI
    MOVQ y+8(FP), DI
    MOVQ z+16(FP), DX
    MOVQ n+24(FP), CX
    VPBROADCASTQ q+32(FP), Y12
    VPSRLQ $32, Y12, Y13
    VPBROADCASTQ k+40(FP), Y10
    VPSRLQ $32, Y10, Y11
    VPCMPEQD Y14, Y14, Y14
    VPSLLQ $63, Y14, Y15
    VPSRLQ $32, Y14, Y14
loop{op}:
"""
        asm += vector_op(op)
        asm += f"""    ADDQ $32, SI
    ADDQ $32, DI
    ADDQ $32, DX
    SUBQ $4, CX
    JNZ loop{op}
    VZEROUPPER
    RET

"""
    (folder/"vec_ops.go").write_text(src,encoding="utf8")
    (folder/"ckks_avx2_amd64.go").write_text(go,encoding="utf8")
    (folder/"ckks_avx2_amd64.s").write_text(asm,encoding="utf8")
