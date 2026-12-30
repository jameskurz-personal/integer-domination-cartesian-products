# Integer Domination in Cartesian Products of Graphs

**James Kurz** · Independent Researcher · [james.kurz@gmail.com](mailto:james.kurz@gmail.com) · [ORCID 0009-0005-1784-7675](https://orcid.org/0009-0005-1784-7675)

At demand three and above, integer domination on a Cartesian product has a simple lower bound. Multiply the ordinary domination numbers of the two factors. At demand two, we can guarantee 89.2% of that product.

[Read the paper (PDF)](paper/paper.pdf) · [LaTeX source](paper/paper.tex) · [Lean 4 statements](lean/PalomarChallenge.lean) · [Certificates](cert/)

## Main theorems

For an integer $k \ge 1$, the $\{k\}$-domination number $\gamma_{\{k\}}(G)$ is the minimum total weight of a function $V(G) \to \{0, 1, \dots, k\}$ whose sum over every closed neighborhood is at least $k$, with $\gamma_{\{1\}}(G) = \gamma(G)$. Brešar, Henning, and Klavžar (2006) asked whether there is an integer $k \ge 2$ such that $\gamma_{\{k\}}(G \square H) \ge \gamma(G)\gamma(H)$ for all finite simple graphs $G, H$.

- **Exact product bound for $k \ge 3$ (Theorem 1.1; Lean 4.37.0).** For all finite simple graphs $G, H$ and every integer $k \ge 3$, $\gamma_{\{k\}}(G \square H) \ge \gamma(G)\gamma(H)$. The constant $1$ is sharp.
- **Capacity-three hypergraph transversal bound (Theorem 1.2; Lean 4.37.0).** Every finite set $U$ covered by blocks satisfies $7\tau \le 2(|U| + \nu_3)$, attained on the triangle.
- **Universal $k = 2$ bound in Lean 4 (Theorems 1.3 and 1.4).** Lean 4.37.0 proves $\gamma_{\{2\}}(G \square H) \ge \frac{289}{384}\gamma(G)\gamma(H)$ for all finite simple graphs, and exact factor $1$ whenever either factor has normalized capacity-$60$ packing ratio $u \le 1/5$.
- **Unconditional $223/250$ bound for $k = 2$ (Theorem 1.5; written proof and exact certificates).** Combining a packed-free exchange lemma with slope-three and slope-four miss bounds yields $\gamma_{\{2\}}(G \square H) \ge \frac{223}{250}\gamma(G)\gamma(H) = 0.892 \gamma(G)\gamma(H)$ for all finite simple graphs, improving the earlier $0.878$ bound. The exact rational certificate (`cert/cert_892.json`) is checked independently by two zero-shared-code exact-integer verifiers in C++20 and Python. Whether factor $1$ holds at $k = 2$ remains open.

## Reproducing the checks

```sh
# Run the Python-only exact-integer certificate verifiers and YAML checks:
./verify_all.sh --python-only

# Run both the C++20 and Python k = 2 exact-integer certificate verifiers:
./verify_all.sh

# Run both the certificate suite and the Lean 4.37.0 verification:
./verify_all.sh --lean --threads 8
```

## Layout

- [`paper/`](paper/): Manuscript (`paper.tex` and `paper.pdf`).
- [`lean/`](lean/): Lean 4.37.0 formalization (`Vizing`, `PalomarChallenge.lean`, `PalomarSolution.lean`, `Audit.lean`, and kernel audit tools).
- [`cert/`](cert/): Exact rational certificate (`cert_892.json`), independent C++20 and Python verifiers (`verify_bhk2_exact.cpp`, `verify_bhk2_upgrade.py`), corruption controls (`controls.py`), slope-$13/5$ Bernstein check (`verify_slope_13_5.py`), and a remark replay (`extra_89202.cpp`).

## About

**Scope.** Lean 4.37.0 verifies $\gamma_{\{k\}}(G \square H) \ge \gamma(G)\gamma(H)$ for all $k \ge 3$, the transversal bound $7\tau \le 2(|U| + \nu_3)$, the $k = 2$ universal factor $289/384$, and exact factor $1$ when $u_G \le 1/5$ or $u_H \le 1/5$, using only Lean's standard axioms. The $223/250$ bound for $k = 2$ rests on the written combinatorial reduction in Appendix A of `paper/paper.pdf` together with exact-integer replay of `cert/cert_892.json`.

**Authorship and AI disclosure.** I set the mathematical goals and directed the research. AI systems contributed substantially to proof discovery, exposition, certificate generation, verification scripts, and Lean code. I have not checked every line of the Lean scripts, certificate tables, or written proofs by hand, and the written proof in Appendix A has not yet undergone external human peer review. I take responsibility for the claims and welcome corrections at [james.kurz@gmail.com](mailto:james.kurz@gmail.com).

**License and citation.** Code, certificates, and Lean files are released under the [MIT License](LICENSE). The manuscript is released under [CC BY 4.0](paper/LICENSE.md). Citation metadata is in [CITATION.cff](CITATION.cff). Archival records: [Zenodo Concept DOI 10.5281/zenodo.25571314](https://doi.org/10.5281/zenodo.25571314) (`v1.0.0`: [25571315](https://doi.org/10.5281/zenodo.25571315), `v2.0.0`: [25581436](https://doi.org/10.5281/zenodo.25581436)), [Hexagon 2612.06760](https://hexagonmath.org/2612.06760), and [Palomar PALOMAR-2026-12-24-000157](https://palomar-registry.org/entry?id=PALOMAR-2026-12-24-000157&version=1).
