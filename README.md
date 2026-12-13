# High-Distance ($d^{\perp} \in \{9, 11\}$) Quaternary Hermitian Self-Orthogonal Codes Improving Open CRSS Stabilizer Bounds

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25148829.svg)](https://doi.org/10.5281/zenodo.25148829)

This release presents **two new explicit $\mathbb{F}_4$-linear Hermitian self-orthogonal codes** $C \subseteq C^{\perp_H}$ over $\mathbb{F}_4 = \mathbb{F}_2[\omega]/(\omega^2 + \omega + 1)$ — a `[56, 22]_4` code with exact Hermitian dual distance **$d(C^{\perp_H}) = 11$** and a `[99, 22]_4` code with exact Hermitian dual distance **$d(C^{\perp_H}) = 9$** — whose Calderbank–Rains–Shor–Sloane (CRSS) binary stabilizer corollaries `[[56, 12, 11]]_2` and `[[99, 55, 9]]_2` strictly improve **both** Markus Grassl's live online tables (`codetables.de`, accessed 2026-12-13) **and** Marin Girard's November 2026 table update (`arXiv:2611.08744`, including all 1,873 raised entries).

In particular, `[[56, 12, 11]]_2` is an **isolated** improvement over both diagonal neighbors (`[[55, 11]]_2` and `[[57, 13]]_2` remain at lower bound `10`), sits four qubits below the shortest $d = 11$ code (`n = 60`) in Girard (2026), and by standard stabilizer lengthening $[[n, k, d]]_2 \to [[n+1, k, \ge d]]_2$ immediately raises two additional open entries (`[[57, 12, >=11]]_2` and `[[58, 12, >=11]]_2`), bringing total open-table impact to **4 entries** (2 primary + 2 propagation). Every code is supplied in both compact quasi-cyclic polynomial form and explicit $m \times n$ generator matrix form in [`codes/`](codes/) and [`codes/index.json`](codes/index.json), together with explicit minimum-weight dual witness codewords $v^* \in C^{\perp_H} \setminus C$, a zero-dependency Python verifier ([`verify_hso_codes.py`](verify_hso_codes.py)), a standalone exact C++20 parity-check verifier ([`verify_dperp_exact.cpp`](verify_dperp_exact.cpp)), and an independent Magma CAS script ([`verify_magma.m`](verify_magma.m)).

## Mathematical Setting

Let $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ with $\omega^2 + \omega + 1 = 0$ and Frobenius conjugation $\bar{x} = x^2$. The Hermitian inner product on $\mathbb{F}_4^n$ is

$$\langle u, v \rangle_H = \sum_{j=0}^{n-1} u_j \bar{v}_j = \sum_{j=0}^{n-1} u_j v_j^2.$$

A linear $[n, m]_4$ code $C$ with full-rank generator matrix $G \in \mathbb{F}_4^{m \times n}$ is **Hermitian self-orthogonal** ($C \subseteq C^{\perp_H}$) if and only if $G G^\dagger = 0_{m \times m}$, where $(G^\dagger)_{j,i} = G_{i,j}^2$. By Theorem 2 of Calderbank, Rains, Shor, and Sloane (1998), any $\mathbb{F}_4$-linear Hermitian self-orthogonal $[n, m]_4$ code $C$ with $d(C^{\perp_H}) = d^\perp$ yields a **pure** binary stabilizer code with parameters $[[n, n - 2m, d^\perp]]_2$. Moreover, because every codeword $c \in C \subseteq C^{\perp_H}$ satisfies $\langle c, c \rangle_H = \operatorname{wt}(c) \bmod 2 = 0$, every codeword of $C$ has **even** Hamming weight; whenever $d(C^{\perp_H})$ is odd (as holds for both $d^\perp = 11$ and $d^\perp = 9$ below), strict purity $d(C) \ge d(C^{\perp_H}) + 1 > d(C^{\perp_H})$ holds unconditionally.

## Summary of New Verified Records

All metrics below are generated directly from [`codes/index.json`](codes/index.json) and verified independently by [`verify_hso_codes.py`](verify_hso_codes.py) and [`verify_dperp_exact.cpp`](verify_dperp_exact.cpp).

| Code ID | Primal HSO $C$ | Hermitian Dual $C^{\perp_H}$ | CRSS Corollary | Live `codetables.de` Prior Bound | Girard (Nov 2026) | Gain |
|---|---|---|---|---|---|---|
| `hso_56_22_dperp11` | `[56, 22]_4` ($d \ge 12$) | `[56, 34, 11]_4` | `[[56, 12, 11]]_2` | `10–16` | None (open) | `+1` |
| `hso_99_22_dperp9` | `[99, 22]_4` ($d \ge 10$) | `[99, 77, 9]_4` | `[[99, 55, 9]]_2` | `8–14` | None (open) | `+1` |

### Prior-Art Comparison and Propagation Corollaries

- **Primary baseline:** Markus Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`https://www.codetables.de/QECC/`, accessed 2026-12-13).
- **2026 literature cross-check:** Checked against all 192 explicit codes and 1,873 raised table entries reported in Marin Girard, *Random encoders and expurgation improve 1,873 entries of the Grassl qubit code tables* (`arXiv:2611.08744`, November 2026). Neither `[[56, 12, 11]]_2` (nor its lengthenings `[[57, 12, >=11]]_2`, `[[58, 12, >=11]]_2`) nor `[[99, 55, 9]]_2` is reached by Girard (2026), whose shortest $d = 11$ code has length $n = 60$.
- **Isolated improvement & lengthening corollaries for `[[56, 12, 11]]_2`:** Both neighboring diagonal entries `[[55, 11]]_2` (`10–16`) and `[[57, 13]]_2` (`10–16`) remain at lower bound `10` on both `codetables.de` and Girard (2026). Applying stabilizer lengthening $[[n, k, d]]_2 \to [[n+1, k, \ge d]]_2$ (Theorem 6 of Calderbank–Rains–Shor–Sloane, 1998) immediately yields two additional net-new lower-bound improvements: `[[57, 12, >=11]]_2` (prior `10–16`) and `[[58, 12, >=11]]_2` (prior `10–17`).
- **Neighboring entries for `[[99, 55, 9]]_2`:** On `codetables.de`, the diagonal entries `[[98, 54, 9]]_2` and `[[100, 56, 9]]_2` exist while `[[99, 55]]_2` remained at lower bound `8` (`8–14`) because stabilizer shortening does not hold unconditionally.
- **Disjoint from prior releases:** Disjoint from releases `133`, `137`, and `146`, all of which had $d(C^{\perp_H}) \le 8$.
- **No global-optimality claim:** Both newly achieved dual distances strictly improve the best-known lower bounds while remaining below the published upper bounds (`codetables.de`).

## Explicit Code Specifications

### `hso_56_22_dperp11` — `[56, 22]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 11`)

- **Structure:** 2-generator bordered quasi-cyclic (l=5, m0=11, border_rows=0, border_cols=1, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{22 \times 22}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 22$
- **Hermitian dual minimum distance:** $d(C^{\perp_H}) = 11$ (strictly pure by parity: $d(C) \ge 12 > 11$)
- **CRSS stabilizer corollary:** pure `[[56, 12, 11]]_2` code (improves `codetables.de` lower bound `10` to `11`; upper bound `16`)
- **Matrix file:** [`codes/hso_56_22_dperp11.txt`](codes/hso_56_22_dperp11.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{11} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 0$
  - $a_{2}(x) = 1 + w*x + x^2 + w^2*x^3 + x^4 + w*x^5 + w*x^6 + w^2*x^7 + w*x^9 + w*x^10$
  - $a_{3}(x) = w^2 + w*x + x^2 + w*x^3 + w^2*x^4 + w^2*x^5 + w*x^6 + w*x^7 + x^8 + x^10$
  - $a_{4}(x) = w + w^2*x^2 + w^2*x^3 + w^2*x^4 + x^6 + x^7 + w*x^8 + w^2*x^9$
  - $b_{0}(x) = 0$
  - $b_{1}(x) = 1$
  - $b_{2}(x) = w + w^2*x^2 + w^2*x^3 + w^2*x^4 + w*x^5 + w*x^6 + w*x^7 + w^2*x^9 + x^10$
  - $b_{3}(x) = w + x + w^2*x^2 + w^2*x^4 + x^5 + x^6 + x^7 + w^2*x^8 + w^2*x^9 + w^2*x^10$
  - $b_{4}(x) = 1 + w*x + x^3 + x^5 + w*x^6 + w^2*x^7 + w*x^8 + w^2*x^9 + w^2*x^10$
  - Border column #1 (col `55`): generator-block scalars `[1, 1]` (each repeated $11$ times)
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `11`): `(0: 1), (1: 1), (8: 1), (12: 1), (13: w), (20: 1), (24: w^2), (28: w^2), (34: w^2), (41: 1), (47: w)`

### `hso_99_22_dperp9` — `[99, 22]_4` Hermitian Self-Orthogonal Code (`d(C^{\perp_H}) = 9`)

- **Structure:** 2-generator quasi-cyclic (l=9, m0=11, border_rows=0, border_cols=0, twist=1)
- **Hermitian self-orthogonality:** $G G^\dagger = 0_{22 \times 22}$, $\operatorname{rank}_{\mathbb{F}_4}(G) = 22$
- **Hermitian dual minimum distance:** $d(C^{\perp_H}) = 9$ (strictly pure by parity: $d(C) \ge 10 > 9$)
- **CRSS stabilizer corollary:** pure `[[99, 55, 9]]_2` code (improves `codetables.de` lower bound `8` to `9`; upper bound `14`)
- **Matrix file:** [`codes/hso_99_22_dperp9.txt`](codes/hso_99_22_dperp9.txt)
- **Generator polynomials over $\mathbb{F}_4[x]/(x^{11} - 1)$:**
  - $a_{0}(x) = 1$
  - $a_{1}(x) = 0$
  - $a_{2}(x) = w^2 + w^2*x + w*x^2 + w^2*x^3 + w*x^4 + w^2*x^6 + w*x^7 + w*x^8 + w^2*x^9 + x^10$
  - $a_{3}(x) = w^2 + w^2*x + x^3 + w*x^4 + x^5 + w^2*x^6 + w^2*x^7 + x^9$
  - $a_{4}(x) = w^2 + x + w^2*x^2 + x^4 + w^2*x^5 + w*x^6 + x^7 + w*x^8 + x^9 + w*x^10$
  - $a_{5}(x) = 1 + x + w^2*x^3 + w*x^5 + w^2*x^6 + x^8 + w^2*x^9$
  - $a_{6}(x) = w^2*x^3 + x^4 + w*x^5 + x^6 + w*x^8 + w^2*x^9 + w*x^10$
  - $a_{7}(x) = w^2 + w^2*x + w^2*x^3 + w*x^5 + w*x^6 + w*x^7 + x^8 + w^2*x^10$
  - $a_{8}(x) = w^2 + x + w*x^2 + w^2*x^3 + x^4 + w*x^5 + w^2*x^7 + x^8 + w*x^9$
  - $b_{0}(x) = 0$
  - $b_{1}(x) = 1$
  - $b_{2}(x) = w^2 + x^2 + x^3 + w*x^4 + w*x^5 + x^6 + w^2*x^8 + w^2*x^9 + w^2*x^10$
  - $b_{3}(x) = w^2 + w*x^2 + w*x^3 + w^2*x^6 + w*x^7 + w*x^9 + w*x^10$
  - $b_{4}(x) = 1 + w*x + w^2*x^2 + w*x^4 + x^6 + w*x^7 + w*x^8 + w*x^9 + x^10$
  - $b_{5}(x) = 1 + w*x + w*x^2 + w^2*x^6 + w*x^7 + w^2*x^8 + x^10$
  - $b_{6}(x) = 1 + w^2*x + w*x^2 + x^3 + x^4 + w^2*x^6 + w*x^7 + x^8 + w*x^9 + w*x^10$
  - $b_{7}(x) = 1 + x + w^2*x^2 + x^4 + x^6 + x^7 + w*x^8$
  - $b_{8}(x) = 1 + w*x + w*x^2 + w*x^3 + w^2*x^5 + w^2*x^6 + x^7 + w^2*x^8 + w*x^9 + w^2*x^10$
- **Explicit minimum-weight dual codeword** $v^* \in C^{\perp_H} \setminus C$ (weight `9`): `(12: w), (17: 1), (25: w), (33: w^2), (39: 1), (51: w), (77: 1), (79: 1), (98: w)`

## Independent Verification

### 1. Zero-Dependency Python Algebraic & Witness Verification (<1s)

```bash
python3 verify_hso_codes.py
```

### 2. Exact Exhaustive C++20 Parity-Check Dual-Distance Certification (~6s)

```bash
g++ -O3 -fopenmp -std=c++20 verify_dperp_exact.cpp -o verify_dperp_exact
./verify_dperp_exact codes/hso_56_22_dperp11.txt 11 5 1 11
./verify_dperp_exact codes/hso_99_22_dperp9.txt 11 9 0 9
```

### 3. Independent Magma CAS Verification

```bash
magma verify_magma.m
```

### 4. File Integrity

```bash
sha256sum -c SHA256SUMS
```

## References

1. A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *"Quantum error correction via codes over GF(4)"*, IEEE Transactions on Information Theory, vol. 44, no. 4, pp. 1369–1387, 1998.
2. M. Grassl, *"Bounds on the minimum distance of linear codes and quantum codes"*, Online available at `https://www.codetables.de`, accessed 2026-12-13.
3. M. Girard, *"Random encoders and expurgation improve 1,873 entries of the Grassl qubit code tables"*, `arXiv:2611.08744`, November 2026.
4. L. Lu, C. Guan, R. Li, and Y. Ren, *"Quasi-cyclic Hermitian construction of binary quantum codes"*, `arXiv:2210.04487`, 2022.
5. M. F. Ezerman, M. Grassl, S. Ling, F. Özbudak, and B. Özkaya, *"Characterization of Nearly Self-Orthogonal Quasi-Twisted Codes and Related Quantum Codes"*, `arXiv:2405.15057`, 2024.
6. M. Gao, Y. Sun, T. Yan, and C. Zhao, *"Construction of Self-Orthogonal Quasi-Cyclic Codes and Their Application to Quantum Error-Correcting Codes"*, `arXiv:2507.17319`, 2025.

## License

MIT License — see [`LICENSE`](LICENSE).
