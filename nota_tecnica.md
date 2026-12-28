# An Explicit Pure Binary Quantum Stabilizer Code `[[99, 67, 7]]_2`

**Author:** Salvador Torres Gomis  
**ORCID:** [0009-0005-7941-3127](https://orcid.org/0009-0005-7941-3127)  
**Affiliation:** Independent Researcher, Alicante, Spain  
**Contact:** `contact@stgomis.com` · GitHub: `https://github.com/Sasatds`  
**Date:** December 28, 2026  

---

## Abstract

We present an explicit pure binary stabilizer quantum error-correcting code with parameters `[[99, 67, 7]]_2`, encoding $k = 67$ logical qubits into $n = 99$ physical qubits with exact minimum distance $d = 7$ (rate $k/n \approx 0.6768$). The code is defined by a $32 \times 198$ binary symplectic generator matrix $H = [H_X \mid H_Z]$ of full $\mathbb{F}_2$-rank $r = 32$ satisfying $H_X H_Z^T + H_Z H_X^T = 0 \pmod 2$. Using an exhaustive Meet-in-the-Middle (MITM) enumeration over all $\sum_{w=0}^{3} \binom{99}{w} 3^w = 4{,}278{,}880$ phase-free Pauli operators of weight at most 3, we prove that all $4{,}278{,}880$ syndromes are pairwise distinct, establishing that the symplectic dual $S^{\perp_s}$ contains no nonzero element of weight $\le 6$ (hence the code is **pure** with $d \ge 7$). We also exhibit an explicit weight-7 Pauli operator in $N(S) \setminus S$, proving $d = 7$ exactly. As of December 28, 2026, this raises the best known lower bound for $(n, k) = (99, 67)$ on Markus Grassl's `codetables.de` (and across the combined 2026 public literature) from $d = 6$ to $d = 7$. The generator matrix, witness, and a zero-dependency standalone Python verifier (runtime $< 5$ s on standard CPU) are distributed alongside this note.

---

## 1. Mathematical Result

Let $\mathcal{P}_n / \{\pm 1, \pm i\} \cong \mathbb{F}_2^{2n}$ be the phase-free $n$-qubit Pauli group equipped with the standard binary symplectic form
$$\omega\bigl((x, z), (x', z')\bigr) = x \cdot z' + z \cdot x' \pmod 2,$$
and symplectic weight $\mathrm{wt}_s(x, z) = |\{i \in \{0, \dots, n-1\} : (x_i, z_i) \neq (0, 0)\}|$.

**Theorem 1.** *There exists a pure binary stabilizer quantum error-correcting code with parameters `[[99, 67, 7]]_2`.*

*Proof.* The code is given explicitly by the 32 rows of the binary symplectic matrix $H = [H_X \mid H_Z] \in \mathbb{F}_2^{32 \times 198}$ stored in `cand_n99_k67_d7.txt` (SHA-256: `b4dde66aedd72e9b714b218b1ce14d72322737707bb6bdd5e2f87671c2fc9b8c`). Direct computation verifies:

1. **Isotropy (commutation):** $H_X H_Z^T + H_Z H_X^T = 0 \pmod 2$ across all $\binom{32}{2} = 496$ generator pairs. Since the 32 rows are linearly independent over $\mathbb{F}_2$, choosing Hermitian Pauli representatives with $+1$ phases yields an abelian stabilizer subgroup $S \subset \mathcal{P}_{99}$ with $-I \notin S$.
2. **Dimension:** Gaussian elimination over $\mathbb{F}_2$ gives $\mathrm{rank}_{\mathbb{F}_2}(H) = 32$, hence $k = n - r = 99 - 32 = 67$.
3. **Exhaustive lower bound ($d \ge 7$) and purity:** Let $B_3 = \{v \in \mathbb{F}_2^{198} : \mathrm{wt}_s(v) \le 3\}$ and let $\sigma(v) = (\omega(v, g_0), \dots, \omega(v, g_{31})) \in \mathbb{F}_2^{32}$ be the syndrome map. Then
   $$|B_3| = \sum_{w=0}^{3} \binom{99}{w} 3^w = 1 + 297 + 43{,}659 + 4{,}234{,}923 = 4{,}278{,}880.$$
   Exhaustive enumeration confirms that $\sigma$ is **injective** on $B_3$ (zero syndrome collisions among all $4{,}278{,}880$ operators). Suppose for contradiction that there exists $0 \neq v \in S^{\perp_s}$ with $\mathrm{wt}_s(v) \le 6$. Partitioning $\mathrm{supp}(v)$ into two disjoint subsets of size at most 3 decomposes $v = a + b$ with $a, b \in B_3$ and $a \neq b$. Linearity of $\sigma$ gives $0 = \sigma(v) = \sigma(a) + \sigma(b)$, so $\sigma(a) = \sigma(b)$, contradicting injectivity on $B_3$. Hence $\min\{\mathrm{wt}_s(v) : 0 \neq v \in S^{\perp_s}\} \ge 7$, which proves both $d \ge 7$ and **purity** (no non-identity stabilizer element has weight $\le 6$).
4. **Exactness ($d = 7$):** Consider the weight-7 Pauli operator
   $$P_7 = \text{`IXIIIIIZIIIIIIIIIIIIIIIIIIIIIIIIIIIZIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIZIIIIIIIIIIIIIIIIYYIIIIIIIIIXIIII`}$$
   (non-identity positions: $X_1, Z_7, Z_{35}, Z_{66}, Y_{83}, Y_{84}, X_{94}$ in 0-indexed coordinates). Direct computation shows $\mathrm{wt}_s(P_7) = 7$, $\sigma(P_7) = 0$ ($P_7 \in N(S)$), and $P_7 \notin \mathrm{rowspace}_{\mathbb{F}_2}(H)$ ($P_7 \notin S$). Therefore $d \le 7$, and combining with $d \ge 7$ yields **$d = 7$ exact**. $\square$

---

## 2. Construction Method

The code was discovered via a computational search over **expurgated random stabilizer subcodes** with **syndrome-class rank-1/rank-2 repair**, inspired by recent random-expurgation and syndrome-repair approaches to stabilizer codes. Starting from a random commuting parent stabilizer code of parameters `[[99, 77, \cdot]]_2` ($r_0 = 22$ checks), we enumerated all surviving low-weight normalizer errors of weight $\le 6$ (parent error count $M = 199{,}448$) and searched for $q = 10$ additional commuting checks inside the parent's symplectic dual ($r = r_0 + q = 32$) via greedy hitting-set initialization followed by incremental rank-1 and 2-step syndrome-class repair ($G' = G + v w^T$ with lookahead depth 24). The search was executed on a standard 8-core CPU (finding the zero-error solution in 53.8 seconds across 34 parent codes). Software development and verification tooling were prepared with computational/AI assistance under the author's direction, and every mathematical claim was independently certified by exact deterministic programs.

---

## 3. Independent Multi-Verifier Certification

To eliminate implementation-specific bugs, `cand_n99_k67_d7.txt` was verified independently by **five distinct programs** (zero shared code across verification families):

| # | Verifier | Language / Source | Result | Runtime |
|---:|---|---|---|---|
| 1 | `certificar_d.cpp` | C++20 (author) | `rank=32, k=67, collisions=0, paulis=4278880, PASS` | 3.34 s |
| 2 | `validar_codigo.py` | Python 3 (author) | `rank=32, k=67, collisions=0, witness=valid, PASS` | 62.78 s |
| 3 | `verify_mitm.c` | C (external, unmodified, Marchesi repo) | `rank=32/32, visited=4278880/4278880, bad=0, pure=True, PASS` | 0.19 s |
| 4 | `verify_minimal.py` | Python 3 (<80 lines, independent) | `comm_fails=0, rank=32, k=67, witness=valid, PASS` | 0.02 s |
| 5 | `verify_standalone.py` | Python 3 stdlib (distributed with artifact) | `visited=4278880/4278880, collisions=0, witness=valid, PASS` | 3.40 s |

In addition, both the mathematical proof and the source code of `validar_codigo.py` and `certificar_d.cpp` underwent an independent adversarial audit (including checking the $r = 32$ exact 32-bit syndrome packing boundary and Gaussian elimination conventions), confirming no defect affecting the `[[99, 67, 7]]_2` certificate.

---

## 4. Comparison with the Known Frontier and Propagation Analysis

*Dated frontier claim (as of December 28, 2026):* We checked Markus Grassl's `codetables.de` (snapshot December 28, 2026) together with the public 2026 stabilizer-code literature and repositories (Girard, Marchesi, Zining Li, Casey Lee Race v2.0, Quantavane, Zeel Patel, and recent Aqora/arXiv/Zenodo/GitHub releases).

- **Direct improvement:** At $(n, k) = (99, 67)$, `codetables.de` lists $6 \le d \le 10$ (derived from `[[99, 66, 7]]_2` via `[[98, 67, 6]]_2`), and no public 2026 source achieves $d \ge 7$. Our pure `[[99, 67, 7]]_2` raises the lower bound from **6 to 7**.
- **Non-dominance under standard propagation rules:** Exhaustive checks over the combined frontier confirm that no known code implies `[[99, 67, 7]]_2` via:
  - Lengthening and subcodes ($n' \le 99, k' \ge 67, d' \ge 7$): 0 matches.
  - Pure puncturing (`[[n', k', d']] -> [[n'-s, k'+s, d'-s]]`) combined with lengthening/subcodes: 0 matches (the nearest $d = 8$ entries are `[[102, 66, 8]]_2` and `[[104, 67, 8]]_2`, which puncture to $n = 101$ and $n = 103$, respectively).
  - General puncturing (`[[n', k', d']] -> [[n'-s, k', d'-s]]`) combined with lengthening/subcodes: 0 matches.
  - Direct sums ($n_1 + n_2 \le 99, k_1 + k_2 \ge 67, d_1, d_2 \ge 7$): 0 matches.
- **Downstream propagation:** On `codetables.de` alone (which currently lists $d = 6$ for `(100, 67)`), lengthening `[[99, 67, 7]]_2` also yields a (non-pure) `[[100, 67, 7]]_2` code; however, `[[100, 67, 7]]_2` has already been reported independently by Girard (2026). Thus, across the combined December 2026 frontier, `[[99, 67, 7]]_2` strictly improves the single entry $(99, 67)$ (requiring one fewer physical qubit than Girard's `[[100, 67, 7]]_2`).

---

## 5. Artifact Integrity and Reproducibility

- Generator matrix file: `cand_n99_k67_d7.txt`
- SHA-256: `b4dde66aedd72e9b714b218b1ce14d72322737707bb6bdd5e2f87671c2fc9b8c`
- Verification command: `python3 verify_standalone.py cand_n99_k67_d7.txt`

## References

1. M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de/` (accessed December 28, 2026).
2. A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *Quantum Error Correction via Codes over GF(4)*, IEEE Trans. Inform. Theory 44(4), 1369–1387 (1998).
3. D. Gottesman, *Stabilizer Codes and Quantum Error Correction*, Ph.D. thesis, Caltech (1997).
