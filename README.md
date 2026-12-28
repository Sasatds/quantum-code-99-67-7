# Pure Binary Quantum Stabilizer Code `[[99, 67, 7]]_2`

Explicit construction and exhaustive exact verification of a **pure binary stabilizer quantum error-correcting code** with parameters **`[[99, 67, 7]]_2`** ($n = 99$ physical qubits, $k = 67$ logical qubits, $r = 32$ independent stabilizer generators, exact minimum distance $d = 7$).

- **Author:** Salvador Torres Gomis ([ORCID 0009-0005-7941-3127](https://orcid.org/0009-0005-7941-3127)) (Alicante, Spain; `contact@stgomis.com`)
- **Date:** December 28, 2026
- **Generator file SHA-256:** `b4dde66aedd72e9b714b218b1ce14d72322737707bb6bdd5e2f87671c2fc9b8c`
- **Zenodo DOI:** [10.5281/zenodo.25718951](https://doi.org/10.5281/zenodo.25718951)

## Summary of Result

| Parameter | Value |
|---|---|
| Code parameters | `[[99, 67, 7]]_2` (pure) |
| Physical qubits ($n$) | 99 |
| Logical qubits ($k$) | 67 (rate $k/n = 67/99 \approx 0.6768$) |
| Stabilizer rank ($r$) | 32 (full $\mathbb{F}_2$-rank, 0 redundant rows) |
| Minimum distance ($d$) | **7 (exact)** |
| Purity | **Pure** ($\min\{\mathrm{wt}(P) : P \in N(S) \setminus \{I\}\} = 7$) |
| Exhaustive MITM ball ($w \le 3$) | 4,278,880 Pauli operators, **0 syndrome collisions** |
| Weight-7 logical witness ($P_7 \in N(S) \setminus S$) | `IXIIIIIZIIIIIIIIIIIIIIIIIIIIIIIIIIIZIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIZIIIIIIIIIIIIIIIIYYIIIIIIIIIXIIII` |
| Previous best lower bound (`codetables.de`, Dec 28, 2026) | $d = 6$ (upper bound 10) |

## Instant Independent Verification (< 5 seconds, Python 3 stdlib only)

```bash
python3 verify_standalone.py cand_n99_k67_d7.txt
```

Expected output:
```text
PASS: Pure binary stabilizer code [[99, 67, 7]]_2 certified
  File SHA-256 : b4dde66aedd72e9b714b218b1ce14d72322737707bb6bdd5e2f87671c2fc9b8c
  Parameters   : n=99, r=32, rank=32, k=67, commuting=True
  MITM (w<=3)  : visited=4278880/4278880, collisions=0 (pure, d>=7) in ~3.4s
  Witness (w=7): weight=7, in_normalizer=True, in_stabilizer=False => d=7 exact
```

## Repository Contents

- `cand_n99_k67_d7.txt` — 32 binary symplectic stabilizer generators in `X_bits|Z_bits` format (99 bits each).
- `verify_standalone.py` — Zero-dependency pure Python 3 exact verifier (commutation, $\mathbb{F}_2$ rank, exhaustive MITM over all 4,278,880 weight-$\le 3$ Paulis, and weight-7 logical witness).
- `verify_minimal.py` — Minimalist (< 80 lines) independent verifier for commutation, rank, and witness.
- `cert_n99_k67_d7.json` — Machine-readable certificate from our independent validation pipeline.
- `nota_tecnica.md` — Technical note detailing the construction method, exact proof of purity and distance $d=7$, propagation analysis, and independent cross-verification.
- `LICENSE` — MIT License covering the verification scripts.

## Verification Provenance

The code was verified independently by **five separate implementations** (our C++20 MITM certifier, our Python validator, Marchesi's unmodified external C verifier `verify_mitm.c`, `verify_minimal.py`, and `verify_standalone.py`) and audited adversarially for mathematical and software soundness.

## License

- **Software / verifier code** (`verify_standalone.py`, `verify_minimal.py`): [MIT License](LICENSE). Copyright (c) 2026 Salvador Torres Gomis.
- **Documentation and data** (`README.md`, `nota_tecnica.md`, `cand_n99_k67_d7.txt`, `cert_n99_k67_d7.json`): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), matching the [Zenodo deposit](https://doi.org/10.5281/zenodo.25718951).
