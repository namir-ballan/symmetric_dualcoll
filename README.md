# Symmetric DualColl

Extending DualColl to exploit topology symmetry for better runtime, accuracy, and tree count.

## Layout

- `DualColl_arxiv.pdf` — the original DualColl paper (arXiv version).
- `paper/` — LaTeX source of the original DualColl paper (`main.tex`, bibliography, figures, algorithms, legacy sections).
- `symmetry/` — the symmetry extension:
  - `symmetric_dualcoll.tex` / `.md` / `.pdf` — the write-up (definitions, theorems, proofs, open problems).
  - `truths.md` — claim tracker (Approved / Pending approval / In progress, IDs T<n> and P<n>).
  - `WORKFLOW.md` — working conventions.
  - `*_note.md` — working notes: results with proofs proposed for `truths.md`, not yet in the write-up.
  - `code/` — computational checks (Python scripts and their `*_results.txt` outputs). These are evidence, not proofs.
