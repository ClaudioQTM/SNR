"""Produce a standalone LaTeX table fragment only from complete direct confirmations."""
from summarize import ROOT, data
import numpy as np

def fragment(rows, p, b):
    body = [
        r"% Requires booktabs. Times in units of 1/Gamma_tot.",
        r"\begin{table*}[t]",
        r"  \centering",
        r"  \caption{Connected bias-to-signal ratio for $\beta="+f"{b:g}"+
        r"$ and $P_{\rm in}="+f"{p:g}"+r"\Gamma_{\rm tot}$. "+
        r"The dead time is $0.15/\Gamma_{\rm tot}$. Each trajectory lasts "+
        r"$75/\Gamma_{\rm tot}$ with a step of $0.0025/\Gamma_{\rm tot}$. "+
        r"Entries give the signed ratio and one paired Monte Carlo standard error. "+
        r"The intervals for the magnitude are pointwise normal approximations.}",
        r"  \label{tab:connected-bsr-search}",
        r"  \begin{tabular}{rrrrrr}",
        r"    \toprule",
        r"    & & \multicolumn{2}{c}{$t_{\rm bin}=2/\Gamma_{\rm tot}$} & \multicolumn{2}{c}{$t_{\rm bin}=3/\Gamma_{\rm tot}$} \\",
        r"    \cmidrule(lr){3-4}\cmidrule(lr){5-6}",
        r"    $M$ & Trajectories & $\mathrm{BSR}\pm\mathrm{SE}$ & 95\% CI for $|\mathrm{BSR}|$ & $\mathrm{BSR}\pm\mathrm{SE}$ & 95\% CI for $|\mathrm{BSR}|$ \\",
        r"    \midrule",
    ]
    for M,g in rows.groupby("M"):
        assert len(g)==2 and g.n.nunique()==1
        fields=[str(M),f"${int(g.n.iloc[0]):,}$".replace(",",r"\,")]
        for k in g.sort_values("w").itertuples():
            lo=max(0,abs(k.bsr)-1.96*k.se)
            fields.extend([rf"${k.bsr:.4f}\pm {k.se:.4f}$",rf"$[{lo:.4f},\,{k.bound:.4f}]$"])
        body.append("    "+" & ".join(fields)+r" \\")
    body += [r"    \bottomrule",r"  \end{tabular}", r"  \par\smallskip",
             r"  \begin{minipage}{0.95\linewidth}\footnotesize",
             r"    Each count applies to both widths. The bias is the mean paired difference of the connected estimates, evaluated separately in each record at zero and finite dead time. The signed fixed-bin signal $S$ is computed by quantum regression. Both the bias and its standard error are divided by $|S|$. The trajectory calculation for $M=6,7$ uses a reduced representation of the discrete propagation maps. Standard errors exclude numerical approximation error.",
             r"  \end{minipage}", r"\end{table*}", ""]
    return "\n".join(body)

def tables(r):
    z=r[(r.dt==.0025)&(r.tau==.15)&r.complete&r.stage.str.startswith("validate")]
    choices=[]
    for (stage,p,b),g in z.groupby(["stage","p","beta"]):
        if len(g)==8 and g.verified.all():
            choices.append((p,b,stage))
    if not choices:
        print("No complete candidate has passed.")
        return
    p,b,stage=min(choices)
    sub=r[(r.stage==stage)&(r.p==p)&(r.beta==b)&(r.dt==.0025)]
    primary=sub[sub.tau==.15].sort_values(["M","w"])
    assert np.allclose(primary.t+primary.pair+primary.cube,primary.d)
    (ROOT/"bsr_table.tex").write_text(fragment(primary,p,b))
    sub.to_csv(ROOT/"recommended.csv",index=False,float_format="%.12g")
    print(primary[["M","w","n","bsr","se","bound","ds","dbound","affected3"]].to_string(index=False))
    print("Sensitivity")
    print(sub[sub.tau==.25][["M","w","bsr","se","bound"]].to_string(index=False))

if __name__=="__main__":
    tables(data())
