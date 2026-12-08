from pathlib import Path
import re

p18 = Path(__file__).resolve().parent.parent
t = (p18 / "source_original_readonly" / "main.tex").read_text(encoding="utf-8")

# 1. Remove tikz, add placeins
t = t.replace(
    "\\usepackage{graphicx,booktabs,array,multirow}\n\\usepackage{tikz}\n\\usetikzlibrary{arrows.meta,positioning,fit,calc,shapes.geometric}",
    "\\usepackage{graphicx,booktabs,array,multirow,placeins}",
)

# 2. Clean \textit in author block
old_auth = """\\author{
\\IEEEauthorblockN{1\\textsuperscript{st} Nguyen Minh Tuan}
\\IEEEauthorblockA{
\\textit{Quantum Intelligence Algorithms Laboratory }\\\\
\\textit{Department of Information Security,}\\\\
\\textit{ Faculty of Information Technology,}\\\\
\\textit{Posts and Telecommunications Institute of Technology,}\\\\
Ho Chi Minh City, 70000, Viet Nam\\\\
minhtuan@ptit.edu.vn
}

\\and

\\IEEEauthorblockN{2\\textsuperscript{nd} Bui Phi Hung}
\\IEEEauthorblockA{
\\textit{Quantum Intelligence Algorithms Laboratory }\\\\
\\textit{Department of Information Security,}\\\\
\\textit{ Faculty of Information Technology,}\\\\
\\textit{Posts and Telecommunications Institute of Technology,}\\\\
Ho Chi Minh City, 70000, Viet Nam\\\\
n23dcat028@student.ptithcm.edu.vn
}}"""

new_auth = """\\author{
\\IEEEauthorblockN{1\\textsuperscript{st} Nguyen Minh Tuan}
\\IEEEauthorblockA{
Quantum Intelligence Algorithms Laboratory\\\\
Department of Information Security, Faculty of Information Technology\\\\
Posts and Telecommunications Institute of Technology\\\\
Ho Chi Minh City, 70000, Viet Nam\\\\
minhtuan@ptit.edu.vn
}

\\and

\\IEEEauthorblockN{2\\textsuperscript{nd} Bui Phi Hung}
\\IEEEauthorblockA{
Quantum Intelligence Algorithms Laboratory\\\\
Department of Information Security, Faculty of Information Technology\\\\
Posts and Telecommunications Institute of Technology\\\\
Ho Chi Minh City, 70000, Viet Nam\\\\
n23dcat028@student.ptithcm.edu.vn
}}"""
assert old_auth in t
t = t.replace(old_auth, new_auth)

# 3. Replace inline TikZ fig1 with fig1.pdf
s_idx = t.index("\\begin{figure*}[t]\n \\centering\n \\resizebox{0.98\\textwidth}")
e_idx = t.index("\\end{figure*}", s_idx) + len("\\end{figure*}")
new_fig1 = """\\begin{figure*}[ht!]
 \\centering
 \\includegraphics[width=0.98\\textwidth]{fig1.pdf}
 \\caption{Two-stage causal architecture. The early instrument receives $A$, sends a counted quantum system $M$ of dimension at most $d$, and records the classical outcome $c$. The late decoder receives $M$, the delayed physical subsystem $B$, and $c$. The dashed/dotted connections distinguish classical feed-forward from delayed physical access. The absence of any additional early-to-late quantum path is part of the resource definition, not a property inferred from a wiring illustration.}
 \\label{fig:architecture}
\\end{figure*}"""
t = t[:s_idx] + new_fig1 + t[e_idx:]

# 4. Update remaining figure files and floats to [ht!]
for old_f, new_f in [
    ("fig02_rank_geometry.pdf", "fig2.pdf"),
    ("fig03_streamed_isometry.pdf", "fig3.pdf"),
    ("fig04_3d_kl_domain.pdf", "fig4.pdf"),
    ("fig05_haar_rank_stress.pdf", "fig5.pdf"),
    ("fig06_weyl_prior_art.pdf", "fig6.pdf"),
    ("\\begin{figure*}[t]", "\\begin{figure*}[ht!]"),
    ("\\begin{table*}[t]", "\\begin{table*}[ht!]"),
    ("\\begin{table}[t]", "\\begin{table}[ht!]"),
]:
    t = t.replace(old_f, new_f)

# 5. Add explicit prose cross-reference & analysis for Figure~\ref{fig:weyl} (fig6.pdf)
anchor_weyl = "the Weyl family is not used to establish the novelty of the rank dichotomy."
assert anchor_weyl in t
t = t.replace(
    anchor_weyl,
    anchor_weyl + " Figure~\\ref{fig:weyl} displays this exact $F_{\\mathrm{opt}}=q^{m-n}$ progression for $n=8$ and $q\\in\\{2,3\\}$ across integer memory capacities $m=0,\\ldots,8$."
)

# 5b. Fix 'Its kernel'
t = t.replace("Its kernel has an operational meaning:", "The operator kernel has an operational meaning:")

# 6. Merge Discussion and Limitations + Conclusion cleanly (10 sections)
t = t.replace(
    "\\section{Discussion and Limitations}\n\\label{sec:discussion}\n\\label{sec:limits}\n",
    "\\section{Discussion, Limitations, and Conclusion}\n\\label{sec:discussion}\n\\subsection{Analytical implications and boundaries}\n"
)
t = t.replace(
    "\\section{Conclusion}\\label{sec:conclusion}",
    "\\subsection{Conclusion}\\label{sec:conclusion}"
)

# 7. Clean Declarations + add GitHub URL + FloatBarrier
old_decl = """\\textbf{Declarations}\\\\
\\noindent \\textbf{Authors' contributions:} 
Nguyen Minh Tuan: includes conceptualization, data curation preparation, research, methodology composition, software, visualization, original draft writing, and validation.Bui Phi Hung: vision, writing-original version, checking writing, and final editing \\\\
\\textbf{Availability of data and materials:} Not applicable.\\\\
\\textbf{Competing interests:} We confirm no conflict of interest.\\\\
\\textbf{Funding:} This study is supported by Posts and Telecommunications Institute of Technology, Viet Nam. Number: 999/QĐ-HV.\\\\
\\textbf{Consent to Participate declaration:} Not applicable.\\\\
\\textbf{Ethical approval:} Ethical approval was not required for this study because it used publicly available datasets and did not involve direct human participant recruitment or intervention.\\\\
\\textbf{Consent to participate: }Not applicable.\\\\
\\textbf{Consent to publish: }Not applicable.\\\\
\\textbf{Acknowledgments:} We acknowledge anonymous referees' comments for their worthy advice and valuable discussions."""

new_decl = """\\section*{Declarations}
Authors' contributions: Nguyen Minh Tuan contributed conceptualization, data curation, methodology, software, visualization, and validation; Bui Phi Hung contributed supervision, original draft preparation, review, and editing.\\\\
Availability of data and materials: Reproducible simulation datasets, verification scripts, and figure-provenance records are available at \\url{https://github.com/Thien-y1502/causal-qec-memory-cost-artifact}.\\\\
Competing interests: The authors declare no competing interests.\\\\
Funding: This study is supported by Posts and Telecommunications Institute of Technology, Viet Nam (Grant 999/QD-HV).\\\\
Ethical approval and consent declarations: Ethical approval and participant consent were not required because the study relies solely on mathematical analysis and synthetic numerical verification without human participant recruitment or intervention.\\\\
Acknowledgments: Anonymous referees are acknowledged for constructive comments and valuable discussions.

\\FloatBarrier"""
assert old_decl in t
t = t.replace(old_decl, new_decl)

# 8. Clean bibliography: curly quotes, en-dash, Tuan name formatting
t = t.replace("N. M. Tuan", "Nguyen Minh Tuan")
t = t.replace("\u201c", "``").replace("\u201d", "''").replace("\u2013", "--")
t = re.sub(r"\n{3,}", "\n\n", t)

(p18 / "overleaf_package" / "main.tex").write_text(t, encoding="utf-8")
print("Wrote 18_J55 main.tex, chars:", len(t))
