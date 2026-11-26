[← Back to `Chi-Linked/word-avoidance`](../README.md)

# Unavoidable sets and discontinuous entropy thresholds in finite-state shifts

**Author:** Chi-Linked  
**Status:** Open working preprint — **not yet peer-reviewed, independently human-verified, or formally verified**. Corrections, counterexamples, and pointers to related or overlapping literature are warmly welcomed via [GitHub Issues](https://github.com/Chi-Linked/word-avoidance/issues).

- **Compiled PDF:** [`shift-entropy-thresholds.pdf`](shift-entropy-thresholds.pdf) (15 pages)
- **LaTeX source & bibliography:** [`paper.tex`](paper.tex), [`references.bib`](references.bib)
- **Example sanity-check script:** [`verify_examples.py`](verify_examples.py) (zero-dependency Python 3; checks the finite examples and numerical constants in Sections 1, 3, 4, and 5)

---

## Summary of Main Results

When forbidding a set $D$ of words of length $k$ from a symbolic shift $X$, two natural thresholds arise: making the subshift $X_D$ avoiding $D$ empty ($D$ is *unavoidable* in $X$), or merely forcing its topological entropy $h(X_D)$ to zero.

1. **Stationary probability threshold (Theorem 1.1):** In any positive-entropy sofic shift presented by a finite strongly connected labelled graph with positive Markov transition probabilities, the minimum stationary probability $\mu(D)$ forcing $h(X_D) = 0$ and the minimum stationary probability of an unavoidable set both equal $1/k + O(\log k / k^2)$ as $k \to \infty$ (with exponentially small probability on words not beginning with any prescribed letter $z$).
2. **Discontinuous entropy threshold at probability $1/k$ (Theorem 1.2):** In the full shift on $q$ letters, for any $D \subseteq \Sigma^k$ of density $\rho = |D|/q^k$ and any $L \ge k$ with $L\rho < 1$,
   $$h(X_D) \ge \log q + \frac{\log(1 - L\rho)}{L - k + 1},$$
   so for every fixed $\alpha < 1$, the worst-case entropy below $|D| \le \alpha q^k / k$ stays at $\log q - \Theta_{q,\alpha}(1/k)$, whereas nonempty zero-entropy subshifts already arise at size at most $\lfloor (q^k - q)/k \rfloor$ ($k \ge 2$). The $h(X) - O_{X,\alpha}(1/k)$ lower bound extends to every irreducible positive-entropy sofic shift under its unique measure of maximal entropy.
3. **Cardinality equivalence and leading constants for vertex shifts (Theorem 1.3, Corollary 4.1, Proposition 4.2):** For the vertex shift $X$ of any irreducible 0–1 adjacency matrix $M$ with Perron root $\lambda > 1$, a Cauchy–Schwarz splicing argument shows
   $$0 \le U_X(k) - Z_X(k) = O_M\left(\frac{\lambda^{k-1}}{k}\sqrt{\frac{\log k}{k}}\right),$$
   so the minimum zero-entropy size $Z_X(k)$ and minimum unavoidable-set size $U_X(k)$ are asymptotically equal. We also determine exact leading constants in constant-out-degree shifts (recovering Kautz digraph feedback asymptotics and characterizing $U_X(k)/C_X(k) \to 1$), give a two-ended extension upper bound matching the exact constant $5/2$ on an irregular four-state shift, and exhibit periodicity non-convergence on complete bipartite shifts.

---

## AI Use and Verification Status

Generative AI systems — specifically **OpenAI Codex (GPT-series models)** and **Google Antigravity (Gemini-series models)** — were used extensively throughout this work under the author's direction, including problem formulation, proof discovery and development, finite-case computational checks, literature and citation verification, TikZ diagram coding, and manuscript drafting and revision.

- All proofs in `paper.tex` are self-contained mathematical arguments and do not depend on computational verification.
- Independent human mathematical refereeing and machine formalization (e.g., in Lean 4) have **not** yet been performed.
- If you find a mathematical gap, an edge-case issue, a citation discrepancy, or prior work that overlaps with or subsumes any result here, please open a GitHub Issue so it can be investigated and credited transparently.

---

## Rebuilding the PDF and Running Checks

Compile the manuscript with [Tectonic](https://tectonic-typesetting.github.io/) (or standard `pdflatex` + `bibtex`):

```bash
tectonic paper.tex
# or:
pdflatex paper.tex && bibtex paper && pdflatex paper.tex && pdflatex paper.tex
```

Run the zero-dependency example sanity checks:

```bash
python3 verify_examples.py
```

---

## License

The manuscript (`paper.tex`, `references.bib`, `shift-entropy-thresholds.pdf`) is released under [CC BY 4.0](../LICENSE). The helper script `verify_examples.py` is additionally licensed under the MIT License.
