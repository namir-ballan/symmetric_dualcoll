# Working preferences (Nameer)

Standing instructions for any thread working on Symmetric DualColl. Read this, `truths.md`, and the write-up before doing anything.

- Files: `truths.md` (claims only: Approved / Pending approval / In progress, stable IDs T<n> and P<n>), `symmetric_dualcoll.tex` + `.md` copy (definitions, theorems, full proofs, open problems, appendices). Keep .tex, .md and PDF in sync on every edit.
- **Always compile `symmetric_dualcoll.tex` to `symmetric_dualcoll.pdf` and attach the PDF to the reply after every change.** (pdflatex may need installing: `apt-get install texlive-latex-base texlive-latex-recommended texlive-latex-extra`.)
- Theorem numbers in the PDF match the T-IDs (each tagged environment is preceded by `\setcounter{theorem}{T-1}`).
- Terminology: objects are *symmetric* if a symmetry maps one to the other; a *class* is a maximal set of mutually symmetric objects (link class, rank class, tree class, logical-link class). Avoid "orbit" in prose.
- Only Nameer moves claims to Approved. Theoretical work only; computational checks are evidence, never proof.
