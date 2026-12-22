# Algebraic Cryptanalysis of Reduced-Round Poseidon2-64 in Compression and Sponge Modes

**Author:** Alex Lee (Independent Researcher, `alex@hushantech.com`)  
**Date:** December 22, 2026  
**Code and Witnesses:** https://github.com/kingsgold/poseidon64-reduced-round-cryptanalysis

## Abstract

We analyze the algebraic security of reduced-round Poseidon2 over the 64-bit Goldilocks prime $p = 2^{64} - 2^{32} + 1$ with state width $t = 8$ and S-box $x^7$ in feed-forward compression mode and rate-4, capacity-4 sponge mode. On the input side in compression mode, the Kronecker structure of the external linear layer enables fixing four input words to eliminate feed-forward and linearize the first full round, while dual-row linear projections preserve up to seven degrees of freedom and skip two initial full rounds for $R_F \ge 4$. On the output side, we show that $\lambda = -2^{55} \bmod p$ satisfies $\lambda^7 \equiv -2 \pmod p$, reducing the final full round to a linear constraint for homogeneous output targets in both compression mode and arbitrary-IV sponge mode. For $R_F = 2$, combining both reductions yields a reduced degree-reverse-lexicographic Gröbner basis directly in $O(R_P^3)$ time, verified full-rank across all $R_P \le 22$. Coupled with a deferred-flush sparse Wiedemann FGLM solver satisfying a proven multiplication bound, this breaks 256-bit collision resistance below $2^{128}$ field multiplications up to $R_P \le 16$ in compression mode and $R_P \le 11$ (single-block) or $R_P \le 15$ (two-block) in sponge mode, leaving full-round Poseidon2-64 ($R_F = 8, R_P = 22$) unbroken. Thirty-seven reduced-round witnesses and public verification code are provided.

**Keywords:** Poseidon2, Goldilocks field, algebraic cryptanalysis, Gröbner basis, sparse Wiedemann FGLM, compression mode, sponge mode.

---

## 1. Specification & Complexity Basis

- **Prime:** $p = 2^{64} - 2^{32} + 1 = \texttt{0xffffffff00000001} = 18446744069414584321$, $t = 8$, $d = 7$, full rounds $(R_F, R_P) = (8, 22)$.
- **External matrix:** $M_E = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix} \otimes M_4$, with exact inverse $M_4^{-1} = \frac{1}{8}\begin{pmatrix}-1&3&-6&7\\1&-1&4&-5\\-6&7&-1&3\\4&-5&1&-1\end{pmatrix}$ (all 69 square submatrices nonzero over $\mathbb{F}_p$).
- **Internal matrix:** $M_I = \mathrm{diag}(\mu) + J_8$ with official diagonal constants `0xa98811a1fed4e3a5`, `0x1cc48b54f377e2a0`, `0xe40cd4f6c5609a26`, `0x11de79ebca97a4a3`, `0x9177c73d8b7e929c`, `0x2a6fe8085797e791`, `0x3de6e93329f8d5ad`, `0x3f7af9125da962fe`.
- **Schedules:** 80-bit self-shrinking Grain LFSR (`field=1, sbox=0, n_bits=64, t=8`), `official_slice` (`RC8[0..r_f-1]`, `RC8[4..4+R_P-1]`, `RC8[30-r_f..29]`), and Survey §1.1 `SHAKE128` decoded **little-endian** modulo $p$.
- **Hash-call equivalent:** Normalized by $H(R_F, R_P) = 32 R_F + 12 R_P$ multiplications per call (`280` at $(2, 18)$, `328` at $(2, 22)$, `520` at $(8, 22)$).

## 2. Main Theorems (Sequential Numbering)

1. **Theorem 1 (Round-0 Linearization):** Fixing $x_A^* = \frac{1}{3} M_4^{-1}(c^{(0)}_B - 2 c^{(0)}_A)$ eliminates all feed-forward lanes and gives $s^{(1)} = (130 W, 257 W)$.
2. **Theorem 2 (Dual-Row Decoupling):** For $h \in \{1, 2, 3, 4\}$, $\eta^{(k)} = 3 \cdot \mathrm{row}_k(M_4)$ preserves an $(8 - h)$-dimensional affine manifold $\mathcal{M}_h$.
3. **Theorem 3 (Cascaded Two-Full-Round Skip for $R_F \ge 4$):** Uniform ratio $-130/257$ skips Rounds 0 and 1 at degree 0, preserving $4 - h$ free linear variables (with $h = 1$ skipping 2 extra partial rounds at $R_F = 4$).
4. **Theorem 4 (Aligned Krylov Basis):** $e_Y \in \ker(e_0^T M_I^{L_{\mathrm{skip}}})$ cuts bivariate $\deg_Y$ by $7\times$ (leaving intrinsic $D_I$ unchanged).
5. **Theorem 5 (Antisymmetric Zero-Sum Subspace, $t = 8k'$):** Holds strictly for $t = 8k'$ ($k' \ge 1$) and $t = 4$ (not $t = 12$); generalizes to affine translates with nonzero round constants.
6. **Theorem 6 (Goldilocks Final-Round Collapse):** $\lambda = -2^{55} \equiv \texttt{0xff7fffff00000001} \pmod p$ satisfies $\lambda^7 \equiv -2 \pmod p$, collapsing the final full round linearly in both compression mode and arbitrary-IV sponge mode.
7. **Theorem 7 (Compression Mode $R_F = 2$ Reduced DRL Basis):** $\Gamma_h$ is invertible for all $R_P \in \{1,\dots,22\}$ ($h = 4$) and $\{2,\dots,22\}$ ($h = 3$), independent of constants and $\alpha_0$. Deferred-flush sparse Wiedemann satisfies $M_{\mathrm{matvec}}(n) \le \frac{n^3 + 43 n^2 + 354 n + 288}{2401} \cdot 7^n$.
8. **Theorem 8 (Sponge Mode $R_F = 2$ Reduced DRL Basis, Any Fixed $\mathrm{IV}$):** $\tilde{\Gamma}_h$ is invertible for all $R_P \in \{0,\dots,22\}$ ($h \in \{3, 4\}$), independent of $\mathrm{IV}$, constants, and $\alpha_0$. At $R_P = 0$, $130 - 257\lambda \equiv \texttt{0x8080000000000082} \not\equiv 0 \pmod p$ yields $O(1)$ univariate decoupling. For $R_P \ge 1$, operator $T_{s_0}$ terminates in $\le 6n - 5$ iterations ($\le 6n - 6$ overflowing sweeps) with proven worst-case bound $(\mathrm{Flush}(h,R_P) + \mathrm{Ov}_1(h,R_P) + (6n-7)\mathrm{Ov}_{\mathrm{sweep}}(h,R_P)) \cdot 7^{n-2}$.

## 3. Empirical Sparse Wiedemann Benchmarks (AMD Ryzen 5 3550H, GCC 11.4.0 `-O2`)

### Compression Mode (Theorem 7)
| $n$ | $D_I = 7^n$ | Naive | Deferred | Bound | Minpoly Muls | $2 C_{\mathrm{opt}} D_I$ | Time (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 2 | 2 | 2.00 | 26 | 126 | 0.0000 |
| 2 | 49 | 24 | 24 | 24.00 | 4,142 | 7,154 | 0.0002 |
| 3 | 343 | 260 | 252 | 252.00 | 370,280 | 408,170 | 0.0057 |
| 4 | 2,401 | 2,660 | 2,456 | 2,456.00 | 22,904,254 | 23,323,314 | 0.3380 |
| 5 | 16,807 | 26,166 | 22,806 | 22,806.00 | 1,327,235,666 | 1,331,551,382 | 21.7141 |

### Sponge Mode (Theorem 8)
- $(h=3, R_P=1, n=4, D_I=2401)$: `78,596` muls (`32.73 D_I` vs bound `1,036,595`; `19` sweeps; full minpoly `385,576,654` muls in `12.31`s).
- $(h=3, R_P=2, n=5, D_I=16807)$: `604,611` muls (`35.97 D_I` vs bound `10,349,682`; `20` sweeps; `0.018`s/matvec).
- $(h=4, R_P=1, n=5, D_I=16807)$: `1,242,346` muls (`73.92 D_I` vs bound `16,983,302`; `25` sweeps; `0.0339`s/matvec).

## 4. Unified $< 2^{128}$ Attack Reach (37 Verified Witnesses: 30 Compression + 7 Sponge)

| Mode and Property | $R_F$ | Best Reach ($R_P$, rounds) | $\log_2$ Cost | RAM / Note |
|---|---:|---|---|---|
| Comp. 256-bit col. ($h=3$) | 2 | $R_P \le 16$ (18r) / 17 / 18 | $\rho$ `122.38`, tbl `126.85`, heq `125.79` | `394.8` TiB at $R_P=16$ |
| Comp. fixed-$x_A^*$ ($h=4$) | 2 | $R_P \le 21$ (23r) / 22 (heq) | col `125.36`, heq `122.75` | $5.7\times 10^7$ TiB |
| Sponge 256-bit col. ($h=3$) | 2 | $R_P \le 11$ (13r) / 12 / 13 | worst `125.34`, emp. `127.14`, heq `125.10` | `86.0` TiB at $R_P=11$ |
| Sponge 2-blk at $0^4$ ($h=4$) | 2 | $R_P \le 15$ (17r) / 16 / 17--18 | worst `123.16`, emp. `124.46`, heq `127.76` | Prob. 1 (2.503 distinct / 3.784 shared) |
| Comp. 256-bit col. | 4 | $R_P \le 8$ (12r) / 9 (13r) | `124.10` / `127.12` | Heuristic (2026/1905) |
| Sponge 256-bit col. | 4 | $R_P \le 6$ (10r) / 7 (11r) | `124.10` / `127.12` | Heuristic (2026/1905) |
| Comp. 256-bit col. | 6 | $R_P \le 5$ (11r) | `127.14` | Heuristic (2026/1905) |
| Sponge 256-bit col. | 6 | $R_P \le 3$ (9r) | `125.33` | Heuristic (2026/1905) |
| Comp. 256-bit col. | 8 | $R_P \le 1$ (9r) / 2 (10r) | `123.53` / `126.89` | Heuristic (2026/1905) |
| Sponge 256-bit col. | 8 | $R_P = 0$ (8 full rds) | `126.55` | Heuristic (2026/1905) |
| Comp. 128-bit preimage | 8 | $R_P \le 13$ (21r) / 14 (22r) | `124.43` / `125.31` | Heuristic (2026/1905) |

Under the conservative memory-weighted proxy ($\mathrm{muls}\cdot D_I^{1/3}$), Theorem 7 ($h=3$) remains below $2^{128}$ through $R_P = 14$ (`122.99`). Full-round Poseidon2-64 $(R_F = 8, R_P = 22)$ remains **unbroken**.

See `eprint_paper_r04.tex` for full proofs, the 23-row determinant table (Appendix A), and three printed concrete witnesses (Appendix B).
