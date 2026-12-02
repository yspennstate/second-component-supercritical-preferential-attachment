# The second component in barely supercritical preferential attachment on a fixed vertex set

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

## Summary
Fix $\alpha > 0$, let $c = \alpha/[2(\alpha + 1)]$, and consider the simple preferential attachment graph $G^\alpha_{n, m}$ (and its P\'olya multigraph $G^{\alpha,*}_{n, m}$) on $n$ vertices with $m = \lfloor c n (1 + \varepsilon) \rfloor$ edges, where $\varepsilon > 0$, $\varepsilon \to 0$, and $n \varepsilon^3 \to \infty$. For every fixed $D > 2(\alpha + 2)/(\alpha + 1)$, we prove that
$$\mathbb{P}\!\left(L_2(G^\alpha_{n, m}) > D \varepsilon^{-2} \log(n \varepsilon^3)\right) \longrightarrow 0,$$
resolving the upper-bound question in Problem 5.4 of Janson and Warnke (*Ann. Appl. Probab.* 2021).

## Repository Contents
- `main.tex` / `main.pdf` — Complete manuscript with full proofs, vector figures, symbol table, and provenance-backed AI disclosure.
- `figures/` — Vector PDF figures (`fig1_deficit_domination.pdf`, `fig2_selection_bias_exact.pdf`, `fig3_supercritical_L2_runs.pdf`).
- `explore.py` — Simple-process simulations across 54 parameter/seed combinations.
- `audit.py` — Exact rational verification of component-removal identities and constants.
- `independent_audit.py` — Independent exhaustive enumeration of all $4^8 = 65536$ endpoint words across five values of $\alpha$ and selection-bias verification.

## Reproducibility
```bash
python audit.py
python independent_audit.py
python explore.py
pdflatex main.tex && pdflatex main.tex
```
