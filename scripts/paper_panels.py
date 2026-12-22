"""Render LaTeX rows and paired plot coordinates from verified CSV panels."""
from pathlib import Path
import sys, contextlib, io, math
from summarize_x64 import report
from paths import EVIDENCE

ARMS = {
    "R1_lateT": ("Standard $6+6$", "$(8,16)$", 18),
    "std66_16_16": ("Standard $6+6$", "$(16,16)$", 14),
    "std75_16_8": ("Standard $7+5$", "$(16,8)$", 18),
    "std75_16_16": ("Standard $7+5$", "$(16,16)$", 14),
    "W_keyopt": ("Dual copy", "$(8,16)$", 15),
    "dual16_16": ("Dual copy", "$(16,16)$", 11)
}

def precision_panel(stats,host):
    print(r"\midrule")
    print(r"\multicolumn{9}{@{}l}{\emph{"+host+r"}}\\")
    for a, row in stats["matched16"]["table2"].items():
        layout = "Standard" if a.startswith("R1") else "Dual copy"
        rounding = "Feedback" if a.startswith("W_toep") else "Nearest"
        order = "Before" if a.endswith("lateT") else "After"
        values = [f"{x:.4f}" for x in row.values()]
        print(" & ".join([layout,rounding,order,*values])+r"\\")


def panel(stats, host, name):
    timing = stats[name]
    c, f = timing["cts_ms"], timing["total_ms"]
    if name=="controls":
        print(r"\multicolumn{8}{@{}l}{\emph{"+host+r", dual copy $(8,16)$}}\\")
    else:
        print(r"\multicolumn{8}{@{}l}{\emph{"+host+r", matched $(16,16)$}}\\")
    for a in c["medians"]:
        def values(metric):
            rt = f'{metric["vs"][a]["median"]:.4f}' if a in metric["vs"] else "---"
            return [f'{metric["medians"][a]:.1f}',rt]
        wins = str(f["vs"][a]["wins"])+"/8" if a in f["vs"] else "---"
        print(" & ".join([*map(str, ARMS[a]),*values(c), *values(f), wins])+r"\\")

def plot(hosts):
    def ratios(data, key):
        return data["matched"][key]["vs"]["std66_16_16"]["ratios"]
    points = [[r for name, data in hosts for r in ratios(data,k)] for k in ("cts_ms","total_ms")]
    mn,mx=min(map(min,points)),max(map(max,points))
    low = math.floor((min(mn,0.80)-.01)*100)/100
    high = math.ceil((max(mx,1)+.02)*100)/100
    print(r"\begin{axis}[width=\linewidth,height=4.5cm,xmin=.5,xmax=16.5,")
    print(f" ymin={low:.2f},ymax={high:.2f},")
    print(r""" xtick={1,...,16},xticklabels={1,2,3,4,5,6,7,8,1,2,3,4,5,6,7,8},
 ytick distance=0.05,
 ylabel={Time ratio},ymajorgrids,grid style={dotted,gray!50},
 tick label style={font=\scriptsize},label style={font=\footnotesize},
 legend style={at={(0.5,1.02)},anchor=south,legend columns=2,
 /tikz/every even column/.append style={column sep=9pt},font=\footnotesize,draw=none}]
\draw[black!60,thin] (axis cs:.5,1)--(axis cs:16.5,1);""")
    for x,style in [(4.5,'gray!70,dashed'),(8.5,'black!65'),(12.5,'gray!70,dashed')]:
        print(fr"\draw[{style}] (axis cs:{x},{low:.2f})--(axis cs:{x},{high:.2f});")
    for i, opt in enumerate(["blue!55!black,mark=*,mark size=2pt","teal!85!black,mark=triangle*,mark size=2.7pt"]):
        coords = "".join(f"({j},{r:.5f})" for j,r in enumerate(points[i],1))
        print(r"\addplot[only marks,"+opt+"] coordinates\n{"+coords+"};")
    print(r"""\node[font=\scriptsize,fill=white,inner sep=1.2pt] at (axis cs:4.5,0.887) {Apple silicon};
\node[font=\scriptsize,fill=white,inner sep=1.2pt] at (axis cs:12.5,0.887) {x86-64};
\legend{CtS,Full refresh}
\end{axis}""")

if __name__=="__main__":
    extended = "--extended" in sys.argv
    if extended:
        sys.argv.remove("--extended")
    with contextlib.redirect_stdout(io.StringIO()):
        arm = report(EVIDENCE/"measurements")
        x64 = report(Path(sys.argv[1]) if len(sys.argv)>1 else EVIDENCE/"x86_64")
    assert arm["platform"]["arch"] == "arm64"
    assert x64["platform"]["arch"].lower() in ("amd64","x86_64")
    hosts = [("Apple silicon",arm), ("x86-64",x64)]
    print("% Table 2")
    for label, data in hosts:
        if "matched16" in data:
            precision_panel(data,label)
    print(r"\bottomrule")
    if extended:
        print("% Supplementary schedule comparisons")
        for name in ("controls","matched"):
            for label, data in hosts:
                if name in data:
                    print(r"\midrule")
                    panel(data,label,name)
        print(r"\bottomrule")
    print("% Figure 2")
    plot(hosts)
