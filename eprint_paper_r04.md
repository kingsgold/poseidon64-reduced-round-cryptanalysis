# Algebraic Mode-Specific Collapses and Zero-Cost DRL Gröbner Bases for Reduced-Round Poseidon-64 (Poseidon2-Goldilocks)

**Author:** Alex Lee (`alex@hushantech.com`)  
**Date:** December 20, 2026  

---

## Abstract

We present new algebraic cryptanalysis against reduced-round **Poseidon-64**, defined as the official Poseidon2 permutation over the 64-bit Goldilocks prime $p = 2^{64} - 2^{32} + 1$ with state width $t = 8$, S-box $S(x) = x^7 \bmod p$, and full round count $(R_F, R_P) = (8, 22)$, in both Compression Mode ($H_{\mathrm{comp}}(x) = \mathrm{Trunc}_\ell(P(x) + x)$) and Sponge Mode ($r = 4, c = 4$, arbitrary fixed $\mathrm{IV}$).

On the front end, we show that Poseidon2's block-circulant external matrix $M_E = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix} \otimes M_4$ admits two structural collapses: (1) a fixed top-half constant $x_A^* = \frac{1}{3} M_4^{-1}(c^{(0)}_B - 2 c^{(0)}_A)$ eliminates all 256 bits of feed-forward and skips Round 0 at degree 0; and (2) dual-row linear functionals $\eta^{(k)} = 3 \cdot \mathrm{row}_k(M_4)$ preserve up to 7 free linear variables after Round 0 and cascade a degree-0 skip across the first two full rounds for symmetric $R_F \in \{4, 6, 8\}$. On the back end, we prove that the Goldilocks root $\lambda = (-2)^{1/7} = -2^{55} \pmod p$ collapses the entire final full round into a linear relation for both Compression Mode and arbitrary-IV Sponge Mode.

Combining the front-end and back-end collapses at $R_F = 2$ yields **zero-cost reduced degree-reverse-lexicographic (DRL) Gröbner bases** verified full-rank across all official $R_P \in \{1,\dots,22\}$ in Compression Mode (Theorem F\*) and all $R_P \in \{0,\dots,22\}$ in Sponge Mode (Theorem G), paired with an exact Deferred-Flush Sparse Wiedemann FGLM solver satisfying the proven dense matvec bound $M_{\mathrm{matvec}}(n) \le \frac{n^3 + 43n^2 + 354n + 288}{2401} \cdot 7^n$. Without invoking any Gröbner-basis precomputation assumption ($< 2^{128}$ field operations, including Horner root recovery), we obtain unconditional 256-bit collision breaks up to $R_P \le 16$ (18 rounds, $2^{122.38}$ Pollard-$\rho$ raw muls; 19 rounds at $2^{126.85}$ in table birthday; 20 rounds at $2^{125.79}$ in hash-call equivalents) in Compression Mode, fixed-target $x_A^*$ collisions up to $R_P \le 21\text{–}22$ (23–24 rounds, 26.4% per random instance), and arbitrary-IV Sponge Mode 256-bit collisions up to $R_P \le 11\text{–}13$ (1-block) and $R_P \le 15\text{–}18$ (2-block, 100% per instance at `[0,0,0,0]`). Under the heuristic resultant scaling of Bak–Hostettler (ePrint `2026/1905`), symmetric $R_F \in \{4, 6, 8\}$ reaches up to $R_P \le 9$ ($R_F=4$), $R_P \le 5$ ($R_F=6$), and $R_P \le 2$ (full $R_F=8$) for Compression collisions, and $R_P = 0$ at full $R_F = 8$ for Sponge collisions. **Full-round official Poseidon2-64 $(R_F=8, R_P=22)$ remains unbroken.**

All results are substantiated by **37 concrete cold-verified Goldilocks attack witnesses** (30 Compression and 7 Sponge, reaching 12 total rounds $R_F=2, R_P=10$ for 64-bit projections, 9 total rounds $R_F=4, R_P=5$, 8 total rounds $R_F=2, R_P=6$ for 192-bit projections, 7 total rounds $R_F=2, R_P=5$ for full 256-bit $x_A^*$ preimages, 6 total rounds for full 256-bit compression collisions, and 2–3 rounds in Sponge Mode), independently checked by a zero-shared-code ISO C99 verifier (`c_verifier/verify_poseidon64_c99.c`) and a pure-Python verifier in a single empty-environment command.

**Keywords:** Poseidon2, Poseidon-64, Goldilocks field, algebraic cryptanalysis, Sparse Wiedemann FGLM, reduced Gröbner basis, Sponge mode, Compression mode.

---

## 1. Introduction

Poseidon2 `[poseidon2]` is an arithmetization-oriented cryptographic permutation widely deployed in zero-knowledge proof systems over 64-bit and 31-bit prime fields. In the Ethereum Foundation / Poseidon Initiative *Attack Reward Program 2026* (Prize Problem Ledger PPL-157 `[ppl157, poseidoninit]`), **Poseidon-64** refers specifically to Poseidon2 instantiated over the Goldilocks prime
$$p = 2^{64} - 2^{32} + 1 = \texttt{0xffffffff00000001} = 18446744069414584321, \tag{1}$$
with state width $t = 8$ (designated for 2-to-1 compression and rate-4 sponge hashing in the official HorizenLabs specification `[horizenlabs]`), power S-box $S(x) = x^7 \bmod p$ ($d = 7$ is the minimal odd invertible exponent since $3, 5 \mid p-1$), and full round counts $(R_F, R_P) = (8, 22)$ (30 rounds total). This target is strictly distinct from Poseidon-31 over 31-bit primes. Under the program rules, reduced-round cryptanalytic breaks are benchmarked below $2^{128}$ work against:
1. **256-bit Collision Resistance** ($\ell = 4$ field elements at $t=8$, generic birthday bound $2^{128}$);
2. **128-bit Preimage Resistance** ($\ell = 2$ field elements at $t=8$, generic bound $2^{128}$).

The official Nov 2024 Poseidon Cryptanalysis Survey `[survey2024]` provided no concrete reduced-round attack table for Poseidon2-64 beyond generic CICO and univariate interpolation estimates. Subsequent 2025–2026 cryptanalyses—including linear subspace Gröbner attacks (`2025/954`), Graeffe+NTT polynomial lower bounds (`2025/1916`), resultant-based CICO bounty solvers on Poseidon-256 and Poseidon2-31m/k (leaving Poseidon2-64 open) (`2026/150`), mode-specific round-skipping exploiting Kronecker external matrices in Poseidon2(b) (`2026/306`), cubic ($d=3$) degree annihilation on Poseidon (`2026/1254`), linear/subspace trail bounds (`2026/967`, `2026/1692`, `2026/1792`), structured bivariate resultants (`2026/1905`), and Dixon–Bézout resultant refinements (`2026/3174`)—sharpened CICO and algebraic cryptanalysis. However, prior work did not deliver a dedicated Goldilocks Poseidon2-64 ($t=8, d=7$) final-round $\lambda = -2^{55}$ collapse valid for arbitrary-IV Sponge Mode, zero-cost reduced DRL Gröbner bases proven full-rank across all official $R_P \le 22$ with exact Deferred-Flush Sparse Wiedemann matvec bounds, or cold-verified Goldilocks witnesses through 12 rounds.

### 1.1 Contributions

We exploit both front-end and back-end algebraic structure of Poseidon2-64 in Compression and Sponge modes:

- **Front-End Compression Collapses (Section 3):**
  In Theorem 3.1 (Theorem 1), fixing $x_A^* = \frac{1}{3} M_4^{-1}(c^{(0)}_B - 2 c^{(0)}_A)$ eliminates all 4 feed-forward lanes and collapses Round 0 to degree 0 ($s^{(1)} = (130W, 257W)$). In Theorem 3.2 (Theorem A), dual-row output projections $\eta^{(k)} = 3 \cdot \mathrm{row}_k(M_4)$ skip prepended $M_E$ and Round 0 while preserving an $(8-m)$-dimensional affine subspace ($m=1 \Rightarrow 7$ linear DoFs; $m=2 \Rightarrow 6$ DoFs). In Theorem 3.3 (Theorem B), the uniform block ratio $-\frac{130}{257}$ cascades a second degree-0 full-round skip across Round 1 for symmetric $R_F \in \{4, 6, 8\}$. Theorems 3.4 and 3.5 (Theorems C and D) establish an aligned Krylov basis ($7\times$ reduction in Sylvester degree $\deg_Y$) and a universal antisymmetric zero-sum subspace collapse $W_- \subset Z_0$.

- **Back-End Goldilocks $\lambda = -2^{55}$ Collapse (Section 4):**
  In Theorem 4.1 (Theorem E), we prove $\lambda = (-2)^{1/7} = -2^{55} = \texttt{0xff7fffff00000001} \pmod p$ satisfies $\lambda^7 \equiv -2 \pmod p$, allowing $\tilde{\eta}^{(k)} = \mathrm{row}_k(M_4^{-1})$ to collapse the entire final full round $R-1$ to the linear equation $u^{(R-1)}_{4+k} - \lambda u^{(R-1)}_k = 0$. Unlike feed-forward tricks, Theorem E applies unconditionally in **Sponge Mode for any fixed $\mathrm{IV}$**.

- **Zero-Cost Reduced DRL Gröbner Bases & Deferred-Flush Sparse Wiedemann FGLM (Section 5):**
  At $R_F = 2$, front-end and back-end collapses eliminate both full rounds ($R_F^{\mathrm{eff}} = 0$). By Buchberger's First Criterion, the inverted system $\{g_r\}_{r=0}^{n-1}$ with coprime leading terms $x_r^7$ is *already* a reduced DRL Gröbner basis of dimension $D_I = 7^n$ at $O(n^3)$ cost (zero F4/F5 cost).
  - *Theorem F\* (Compression Mode):* Invertible across all official $R_P = 1..22$ ($m=4$) and $R_P = 2..22$ ($m=3$). Deferred-Flush Sparse Wiedemann FGLM (remediating an undercounted unoptimized sweep bound in our earlier draft) satisfies the proven dense matvec upper bound $M_{\mathrm{matvec}}(n) \le \frac{n^3 + 43n^2 + 354n + 288}{2401} \cdot 7^n$ (matching measured C99 dense counts `2, 24, 252, 2456, 22806` for $n=1..5$ identically). Including Horner eigenvector recovery and asymptotic Half-GCD Berlekamp–Massey, unconditional 256-bit Compression collisions ($m=3$) reach $R_P \le 16$ (18 rounds, $2^{122.38}$ Pollard-$\rho$ raw muls), $R_P \le 17$ (19 rounds, $2^{126.85}$ table birthday raw muls), and $R_P \le 18$ (20 rounds, $2^{125.79}$ hash-call equivalents). Fixed-target $x_A^*$ collisions ($m=4$, strictly fixed-target rather than arbitrary-target preimage) reach $R_P \le 21$ (23 rounds raw) and $R_P \le 22$ (24 rounds full $R_P$, hash-equiv).
  - *Theorem G (Sponge Mode, Any Fixed $\mathrm{IV}$):* Verified full-rank across all 23 official $R_P = 0..22$ for both $m=3$ and $m=4$, with $O(1)$ univariate decoupling at $R_P = 0$ and $\le 6n-5$ sweep termination. Varying the first message block generates $2^{256}$ independent capacity states, yielding 100%-probability 2-block zero-preimages and collisions at `[0,0,0,0]` up to $R_P \le 15$ (17 rounds, $2^{123.16}$ proven-worst raw) and $R_P \le 16$ (18 rounds, $2^{124.46}$ empirically calibrated raw; $R_P \le 17\text{–}18$ hash-equiv). Unconditional single-block $m=3$ Sponge collisions reach $R_P \le 11\text{–}13$ (13–15 rounds).

- **37 Cold-Verified Witnesses & Independent Dual-Verifier Package (Section 6):**
  We supply 37 verified witness JSON files across Grain LFSR, official `RC8` slicing, and Survey §1.1 SHAKE128 constants, dual-verified inside `r04/release/` under `env -i` by both a zero-shared-code ISO C99 verifier (`c_verifier/verify_poseidon64_c99.c`) and a frozen pure-Python verifier.

> **Scope Boundary and Full-Round Security:** Full-round official Poseidon2-64 $(R_F=8, R_P=22)$ remains **unbroken**. Symmetric-$R_F \in \{4, 6, 8\}$ reaches rely on the structured resultant scaling hypothesis of Bak–Hostettler (`2026/1905`), and high-$R_P$ $R_F=2$ FGLM attacks require $O(n \cdot 7^n)$ field elements of RAM (Section 7.2). Both are reported explicitly alongside raw multiplication counts, hash-call equivalents, and ePrint `2025/1916`-style memory-weighted proxies.

---

## 2. Preliminaries

### 2.1 Poseidon2-64 Specification

Let $p = 2^{64} - 2^{32} + 1$. Since $p - 1 = 2^{32}(2^{32}-1)$ is divisible by $3$ and $5$, whereas $\gcd(7, p-1) = 1$, $S(x) = x^7 \bmod p$ is the minimal invertible odd-power S-box over $\mathbb{F}_p$, with $7^{-1} \bmod (p-1) = 10540996611094048183$.

For state width $t = 8$ ($x = (x_A, x_B) \in \mathbb{F}_p^4 \times \mathbb{F}_p^4$) and $R = R_F + R_P$ rounds with even $R_F = 2 r_f$:
1. **Prepended External Layer:** $s^{(0)} \leftarrow M_E x$, where
   $$M_E = \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix} \otimes M_4, \qquad M_4 = \begin{pmatrix} 5 & 7 & 1 & 3 \\ 4 & 6 & 1 & 1 \\ 1 & 3 & 5 & 7 \\ 1 & 1 & 4 & 6 \end{pmatrix}, \tag{2}$$
   with inverse $M_E^{-1} = \frac{1}{3} \begin{pmatrix} 2 & -1 \\ -1 & 2 \end{pmatrix} \otimes M_4^{-1}$.
2. **First $r_f = R_F/2$ External Rounds ($r = 0, \dots, r_f-1$):** $u^{(r)} = s^{(r)} + c^{(r)}$, $z^{(r)}_i = (u^{(r)}_i)^7$, $s^{(r+1)} = M_E z^{(r)}$.
3. **$R_P$ Partial Rounds ($r = r_f, \dots, r_f + R_P - 1$):** $u^{(r)}_0 = s^{(r)}_0 + c^{(r)}_0$, $z^{(r)}_0 = (u^{(r)}_0)^7$, $z^{(r)}_i = s^{(r)}_i$ ($i \ge 1$), and $s^{(r+1)} = M_I z^{(r)}$, where $M_I = \mathrm{diag}(\mu) + J_8$ ($\mu_i = \texttt{MAT\_DIAG8\_M\_1}[i] \bmod p$, nonzero, distinct on $i \ge 1$, full Krylov rank 8).
4. **Final $r_f = R_F/2$ External Rounds ($r = r_f + R_P, \dots, R-1$):** $u^{(r)} = s^{(r)} + c^{(r)}$, $z^{(r)}_i = (u^{(r)}_i)^7$, $s^{(r+1)} = M_E z^{(r)}$, and $y = P(x) = s^{(R)} = (y_A, y_B)$.

**Round Constants:** Official Poseidon2-64 uses an 80-bit Grain LFSR (`grain_lfsr`) parameterized by $(t, R_F, R_P)$. We also test slices of the official $(8, 22)$ table `RC8` (`official_slice`) and Survey §1.1 parametrized SHAKE128 constants (`shake128`: `SHAKE128("Poseidon2|18446744069414584321|8|RF|RP|official|7|idx|r|k")[0:16] mod p`).

### 2.2 Hash Modes & Complexity Metrics

- **Compression Mode:** $H_{\mathrm{comp}}(x) = \mathrm{Trunc}_\ell(P(x) + x) \in \mathbb{F}_p^\ell$ for $x \in \mathbb{F}_p^8$, $\ell \in \{2, 4\}$.
- **Sponge Mode:** Rate $r = 4$, capacity $c = 4$, arbitrary fixed $\mathrm{IV} \in \mathbb{F}_p^4$, absorbing blocks $m^{(0)}, \dots, m^{(L-1)} \in \mathbb{F}_p^4$ via $\sigma \leftarrow P(\sigma + (m^{(b)}, 0^4))$ from $\sigma_0 = (0^4, \mathrm{IV})$, outputting $\mathrm{Trunc}_\ell(\sigma)$.
- **Metrics:** We report **raw $\mathbb{F}_p$ multiplications** (`raw`) alongside **hash-call equivalents** (`heq`), normalizing raw field multiplications by the reduced-round Poseidon2-64 ($t=8$) compression multiplication count $H(R_F, R_P) = 32 R_F + 12 R_P$ per call (e.g., $280$ muls or $-8.13$ bits at $(2,18)$ and $328$ muls or $-8.36$ bits at $(2,22)$, vs.\ $520$ muls or $-9.02$ bits for full $(8,22)$). Comparisons below $2^{128}$ require raw muls $< 2^{128}$ first and show `heq` separately.

---

## 3. Front-End Structural Collapses in Compression Mode

Let $x = (x_A, x_B)$ with $x_A, x_B \in \mathbb{F}_p^4$. After prepended $M_E$ and Round 0 constant addition:
$$u^{(0)}_A = M_4(2 x_A + x_B) + c^{(0)}_A, \qquad u^{(0)}_B = M_4(x_A + 2 x_B) + c^{(0)}_B. \tag{3}$$
Eliminating $x_B$ yields the *dual-row feed-forward identity*:
$$3 M_4 x_A = (2 u^{(0)}_A - u^{(0)}_B) - (2 c^{(0)}_A - c^{(0)}_B). \tag{4}$$

### Theorem 3.1 (Theorem 1 — Zero-Degree Round-0 and Full Feed-Forward Elimination)
Fix $x_A^* := \frac{1}{3} M_4^{-1}(c^{(0)}_B - 2 c^{(0)}_A) \in \mathbb{F}_p^4$. Then:
1. Every feed-forward word $x_0,\dots,x_3$ in $H_{\mathrm{comp}}(x_A^*, x_B) = \mathrm{Trunc}_\ell(y_A + x_A^*)$ is constant;
2. Equation (4) enforces $u^{(0)}_B = 2 u^{(0)}_A$, so $z^{(0)}_B = (u^{(0)}_B)^7 = 128\, z^{(0)}_A$;
3. Setting $W := M_4 z^{(0)}_A \in \mathbb{F}_p^4$ gives $s^{(1)} = (130W, 257W)$, uniquely inverting back to $x_B = M_4^{-1}((M_4^{-1} W)^{1/7} - c^{(0)}_A) - 2 x_A^*$.

*Proof:* Substituting $x_A = x_A^*$ cancels the constant in (4), forcing $u^{(0)}_B = 2 u^{(0)}_A$ and $z^{(0)}_B = 128 z^{(0)}_A$. Applying $M_E$ yields $(2 + 128) M_4 z^{(0)}_A = 130W$ and $(1 + 256) M_4 z^{(0)}_A = 257W$. Bijectivity follows from $\det M_4 \not\equiv 0 \pmod p$ and $\gcd(7, p-1) = 1$. $\square$

### Theorem 3.2 (Theorem A — Dual-Row Feed-Forward Decoupling)
Define $\eta^{(k)} := 3 \cdot \mathrm{row}_k(M_4) \in \mathbb{F}_p^4$ ($0 \le k < 4$). Imposing $m \in \{1,2,3,4\}$ constraints $u^{(0)}_{4+k} = 2 u^{(0)}_k$ ($0 \le k < m$) makes $\eta^{(k)} \cdot x_A = -(2 c^{(0)}_k - c^{(0)}_{4+k})$ constant while preserving an $(8-m)$-dimensional affine subspace $\mathcal{M}_m \subset \mathbb{F}_p^8$ of Round-1 states $s^{(1)} = M_E z^{(0)}$ ($m=1 \Rightarrow 7$ DoFs, skipping $1$ full + $6$ partial = $7$ rounds at $R_F=2$; $m=2 \Rightarrow 6$ DoFs, skipping $5$ rounds).

*Proof:* Directly read coordinate $k$ of (4); the remaining $8-m$ coordinates of $u^{(0)}$ range freely over $\mathbb{F}_p$ and pull back uniquely via 7th roots and $M_E^{-1}$. $\square$

### Theorem 3.3 (Theorem B — Cascaded Two-Full-Round Skip for $R_F \ge 4$)
The normals $q^{(k)} = \mathrm{row}_{4+k}(M_E^{-1}) - 128 \cdot \mathrm{row}_k(M_E^{-1})$ of $\mathcal{M}_m$ satisfy the uniform block ratio
$$q^{(k)}_{4+i} = -\frac{130}{257}\, q^{(k)}_i \qquad \forall k \in \{0,\dots,m-1\},\; \forall i \in \{0,1,2,3\}. \tag{8}$$
Setting $u^{(1)}_{4+i} = \kappa_1 u^{(1)}_i$ ($\kappa_1 = 257 \cdot 130^{-1} \bmod p$) on $4-m$ free pairs and solving the linear equations $q^{(k)} \cdot s^{(1)} = 0$ on $m$ constant pairs skips **both Round 0 and Round 1 at degree 0**, leaving $4-m$ free linear variables plus $m$ free 64-bit seeds.

*Proof:* With $r^{(k)} := \mathrm{row}_k(M_4^{-1})$, $3 q^{(k)} = (-r^{(k)}, 2r^{(k)}) - 128(2r^{(k)}, -r^{(k)}) = (-257 r^{(k)}, 130 r^{(k)})$, yielding (8). Substituting $u^{(1)}_{4+i} = \kappa_1 u^{(1)}_i$ cancels $q^{(k)}_i u^{(1)}_i + q^{(k)}_{4+i} u^{(1)}_{4+i} = 0$ identically, leaving only a constant condition in $c^{(1)}$ absorbed by the $m$ constant pairs. $\square$

### Theorem 3.4 & 3.5 (Theorems C & D — Aligned Krylov Basis & Antisymmetric Zero-Sum Collapse)
- **Theorem C (Aligned Krylov Basis):** Choosing $e_Y \in \ker(e_0^T M_I^L)$ makes $Y$ enter non-linearly one partial round later than $X$, giving $\deg_Y = \deg_X / 7 = 7^{R_P^{\mathrm{eff}} - 1 + r_{f,1}}$ and exact resultant degree $D_I = 7^{2 R_F^{\mathrm{eff}} + R_P^{\mathrm{eff}}}$ ($7\times$ reduction over Bézout).
- **Theorem D (Antisymmetric Zero-Sum Collapse):** $W_- = \{(W, -W)\} \subset Z_0 = \{\sum v_i = 0\}$ is invariant under $M_E$ and $S(x) = x^7$, collapsing the first two partial-round linearization constraints into $W_0 = 0$.

---

## 4. Back-End Goldilocks $\lambda = -2^{55}$ Final-Round Collapse

### Theorem 4.1 (Theorem E — Goldilocks Final-Round Zero-Degree Collapse)
In Goldilocks $\mathbb{F}_p$ ($p = 2^{64} - 2^{32} + 1$), define $\lambda := -2^{55} \equiv p - 2^{55} = \texttt{0xff7fffff00000001} \pmod p$. Then:
1. $\lambda^7 \equiv -2 \pmod p$ (unique $7$-th root of $-2$ in $\mathbb{F}_p$).
2. For $\tilde{\eta}^{(k)} := \mathrm{row}_k(M_4^{-1})$, $\tilde{\eta}^{(k)} \cdot y_A = \gamma_k \iff 2(u^{(R-1)}_k)^7 + (u^{(R-1)}_{4+k})^7 = \gamma_k$. For any homogeneous constraint ($\gamma_k = 0$), this collapses from degree 7 to the **exact degree-1 linear equation**
   $$u^{(R-1)}_{4+k} - \lambda\, u^{(R-1)}_k = 0. \tag{12}$$

*Proof:* In $\mathbb{F}_p$, $2^{64} \equiv 2^{32}-1 \implies 2^{96} = 2^{64}-2^{32} \equiv -1 \implies 2^{192} \equiv 1 \implies 2^{384} \equiv 1 \pmod p$. Hence $\lambda^7 = (-2^{55})^7 = -2^{385} = -2 \cdot 2^{384} \equiv -2 \pmod p$. Moreover $M_4^{-1} y_A = 2 z^{(R-1)}_A + z^{(R-1)}_B$, so $\tilde{\eta}^{(k)} \cdot y_A = 0 \iff (u^{(R-1)}_{4+k})^7 = -2 (u^{(R-1)}_k)^7 = (\lambda u^{(R-1)}_k)^7 \iff u^{(R-1)}_{4+k} = \lambda u^{(R-1)}_k$. $\square$

Because $\tilde{\eta}^{(k)}$ acts on $y_A$ independently of any feed-forward or $\mathrm{IV}$, Theorem E applies unconditionally in **Sponge Mode for any fixed $\mathrm{IV} \in \mathbb{F}_p^4$**.

---

## 5. Zero-Cost Reduced DRL Gröbner Bases & Deferred-Flush Sparse Wiedemann FGLM

### 5.1 Theorem F\* — $R_F = 2$ Compression Mode ($m \in \{3, 4\}$)

At $R_F = 2$ ($r_f = 1$), fixing $x_A = x_A^*$ gives $s^{(1)} = (130W, 257W)$ for $W \in \mathbb{F}_p^4$. Propagating active partial-round variables $s_q := u^{(1+q)}_0$ ($z_q = s_q^7$) linearly through $M_I$ and applying $m \in \{3, 4\}$ back-end equations on $H_{\mathrm{comp}}(x_A^*, x_B) = \mathrm{Trunc}_\ell(y_A + x_A^*)$ ($\tilde{\eta}^{(k)} \cdot (y_A + x_A^*) = \tilde{\eta}^{(k)} \cdot x_A^* \iff \tilde{\eta}^{(k)} \cdot y_A = 0 \iff u^{(R-1)}_{4+k} - \lambda u^{(R-1)}_k = 0$) yields:
- **$m = 4$ ($1 \le R_P \le 22$, $n = R_P$):** Eliminating $W \in \mathbb{F}_p^4$ gives $n = R_P$ equations fixing all 4 words to $H_{\mathrm{comp}}(x_A^*, x_B) = x_A^*$.
- **$m = 3$ ($2 \le R_P \le 22$, $n = R_P - 1$, variables re-indexed $s_0,\dots,s_{n-1}$):** Fixing the first partial S-box input to seed $\alpha_0 \in \mathbb{F}_p$ ($z_0 = \alpha_0^7$) and eliminating the remaining 3 $W$-coordinates yields $n = R_P - 1$ equations pinning 3 independent projections of $H_{\mathrm{comp}}(x_A^*, x_B)$, leaving only the 4th coordinate to collide via $2^{32}$ Pollard-$\rho$ seeds.

#### Theorem 5.1 (Theorem F\* — Zero-Cost Reduced DRL GB & Proven Deferred-Flush Matvec Bound)
1. Across all official $R_P = 1..22$ ($m=4$) and $R_P = 2..22$ ($m=3$), the $(m+n)\times(m+n)$ leading system is invertible (verified across all $R_P \le 22$), yielding $g_r(s) = s_r^7 - (c_r + \sum_{j=0}^{n-1} M_{r,j} s_j) = 0$ ($0 \le r < n$).
2. Since $\mathrm{LT}_{\mathrm{DRL}}(g_r) = s_r^7$ are pairwise coprime, $\{g_0,\dots,g_{n-1}\}$ is **already a reduced DRL Gröbner basis** (Buchberger's First Criterion) with $D_I = 7^n$ at $O(n^3)$ cost (zero F4/F5 cost).
3. Deferring non-overflowing terms into `acc[n][7^{n-1}]` and flushing once (`drl_matvec_deferred_f`) satisfies for all $n \ge 1$:
   $$M_{\mathrm{matvec}}(n) \le \frac{n^3 + 43n^2 + 354n + 288}{2401} \cdot 7^n, \qquad C_{\mathrm{opt}}(n) \le \left(1 + \frac{n^3 + 43n^2 + 354n + 288}{2401}\right) \cdot 7^n. \tag{14–15}$$

*Proof summary:* `acc[0]` holds $\le 7^{n-1}$ entries at $\frac{6n+8}{7}$ muls each ($\frac{294n+392}{2401} 7^n$); slices `acc[r]` ($r \ge 1$) hold $\le 7^{n-2}$ entries with $e_0 = 0$ at $\frac{6n+9}{7}$ muls each ($\frac{42n^2+21n-63}{2401} 7^n$), summing to exact dense flush cost $\frac{42n^2 + 315n + 329}{2401} 7^n$ (matching `2, 23, 236, 2261, 20678` for $n=1..5$). Sweep 1 adds $\le \frac{49n-49}{2401} 7^n$, and sweeps $2..n$ satisfy $\mathbb{E}[(z+1)k] = \frac{(n-2)(n+4)}{49}$ over $(n-1)7^{n-2}$ entries, adding $\le \frac{n^3 + n^2 - 10n + 8}{2401} 7^n$. Adding the $+7^n$ dot product gives $C_{\mathrm{opt}}(n)$. $\square$

| $n$ | $D_I = 7^n$ | Unopt. Ref | **Deferred Actual** | **Proven Bound (14)** | Full Minpoly Muls | Bound $2 C_{\mathrm{opt}} D_I$ | Time |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 2 | **2** | 2.00 | 26 | 126 | 0.0000s |
| 2 | 49 | 24 | **24** | 24.00 | 4,142 | 7,154 | 0.0002s |
| 3 | 343 | 260 | **252** | 252.00 | 370,280 | 408,170 | 0.0057s |
| 4 | 2,401 | 2,660 | **2,456** | 2,456.00 | 22,904,254 | 23,323,314 | 0.3380s |
| 5 | 16,807 | 26,166 | **22,806** | 22,806.00 | 1,327,235,666 | 1,331,551,382 | 21.7141s |

> **Caveats & Classification:** (1) Full FGLM includes Horner eigenvector recovery ($+0.632\, C_{\mathrm{opt}} 7^n$ for $m=3$, $+0.896\, C_{\mathrm{opt}} 7^n$ for $m=4$) plus $\tilde{O}(D_I)$ Half-GCD BM and Cantor–Zassenhaus (note our concrete C99 reference benchmark in the companion research repository, `r03/wiedemann_r03.c`, uses quadratic BM at $D_I \le 16807$). (2) Because $x_A^*$ is instance-fixed rather than attacker-chosen, $m=4$ is strictly classified as **fixed-target $x_A^*$ preimage** (63.2% per instance, $\times 1.582$) / **fixed-target collision** (26.4% per instance, $\times 3.784$), while $m=3$ gives **100%-probability unconditional collisions** on every instance.

### 5.2 Theorem G — $R_F = 2$ Sponge Mode for Any Fixed IV

For single-block Sponge input $x = (m, \mathrm{IV})$, setting $v = M_4 m$, $V_i = v_i^7$, and $w = M_4\,\mathrm{IV}$ yields $s^{(1)} = [257 M_4;\, 130 M_4] V + \text{lower-deg}(v)$, whose leading 7th powers are **independent of $\mathrm{IV}$**. Coupling with $R_P$ internal rounds and $m \in \{3, 4\}$ back-end equations (Theorem E) yields $\tilde{\Gamma}_m [V;\, Z] = \mathrm{RHS}_{\deg \le 6}(v, s)$.

#### Theorem 5.2 (Theorem G — Sponge Mode Zero-Cost Reduced DRL GB, Any Fixed $\mathrm{IV}$)
1. $\mathrm{rank}(\tilde{\Gamma}_4) = 4 + R_P$ and $\mathrm{rank}(\tilde{\Gamma}_3) = 3 + R_P$ for **all 23 official $R_P \in \{0,\dots,22\}$** (`data/probe_r03_results.json`), giving a zero-cost reduced DRL Gröbner basis with $D_I = 7^n$ ($n = m + R_P$) at $O(n^3)$ cost.
2. Define the pre-S-box output-difference vector $E := u^{(1)}_B - \lambda u^{(1)}_A \in \mathbb{F}_p^4$. At $R_P = 0$, $M_4^{-1}$ cancels $M_4$ in $[257 M_4;\, 130 M_4] V$, expressing $(M_4^{-1} E)_k$ purely in $v_k$ and decoupling $m = 4$ ($E=0$) into 4 independent univariate degree-7 equations ($O(1)$, $\approx 20{,}000$ muls). Fixing $E_0=E_1=E_2=0$ and setting $E_3 := u^{(1)}_7 - \lambda u^{(1)}_3 = \delta_3 \in \mathbb{F}_p$ ($2^{64}$ pre-S-box seeds, so $M_4^{-1} E = \delta_3\,\mathrm{col}_3(M_4^{-1})$) likewise decouples $m = 3$ while zeroing 3 output coordinates.
3. **100%-Probability 2-Block Zero-Preimage & Collision ($m=4$, Any Fixed $\mathrm{IV}$):** Varying block 1 ($m_1 \in \mathbb{F}_p^4$) yields $2^{256}$ capacity states $\mathrm{IV}_{\mathrm{eff}}$, giving 63.2% preimage ($\times 1.582$ expected solves) and 26.4% 2-block collision at `[0,0,0,0]` ($\times 3.784$ expected solves) on any fixed instance and $\mathrm{IV}$.
4. `drl_matvec_deferred_g` terminates in $\le 6n - 5$ iterations ($\le 6n - 6$ overflowing sweeps).

**Empirical Calibration (`empirical_complexity_r03.json`):**
- `(m=3, RP=1, n=4, D_I=2401)`: `78,596` muls (`32.73 * D_I` vs `1,036,595` bound; `19` sweeps; minpoly solved in `12.31s`).
- `(m=3, RP=2, n=5, D_I=16807)`: `604,611` muls (`35.97 * D_I` vs `10,349,682` bound; `20` sweeps; `0.018s`/matvec $\implies \sim 605$s minpoly est.).
- `(m=4, RP=1, n=5, D_I=16807)`: `1,242,346` muls (`73.92 * D_I` vs `16,983,302` bound; `25` sweeps; `0.0339s`/matvec $\implies \sim 1,140$s minpoly est.).
*(Because the two $D_I = 16,807$ Sponge solves exceed the 85s guarded single-core budget, concrete Theorem G witnesses cover `RP=0` and `RP=1`.)*

---

## 6. Cold-Verified Goldilocks Attack Witnesses (37/37 PASS)

All **37 witnesses** (`30 Compression + 7 Sponge`; `27 grain_lfsr`, `7 official_slice`, `3 shake128`) reside in `witnesses/` and pass independent bit-exact dual verification under `c_verifier/verify_poseidon64_c99.c` and `py_verifier/verify_poseidon64.py` (here $D_I$ denotes multivariate/bivariate ideal degree and $D_1$ denotes 1-hyperplane univariate degree):

| Mode | Target Property | Rounds | `rc_mode` | Count | Representative Prefix / Deg. |
|---|---|---|---|---:|---|
| Comp. | **FULL 256-bit Preimage (`x_A*`)** | $R_F=2, R_P=5$ (**7r**) | `official_slice`, `shake128 i=1` | 2 | $D_I=16807$ (`r03/witness_rf2_rp5_*`) |
| Comp. | FULL 256-bit Preimage (`x_A*`) | $R_F=2, R_P=2..4$ (4–6r) | `grain_lfsr`, `official_slice` | 4 | $D_I=49..2401$ (`r02/witness_rf2_rp*`) |
| Comp. | **FULL 256-bit Collision (`x_A*`)** | $R_F=2, R_P=4$ (**6r**) | `official_slice`, `shake128 i=1` | 2 | $D_I=2401$ (`r02/witness_rf2_rp4_*`) |
| Comp. | FULL 256-bit Collision (`x_A*`) | $R_F=2, R_P=2,3$ (4–5r) | `official_slice`, `shake128 i=0` | 3 | $D_I=49, 343$ (`r02/witness_rf2_rp*`) |
| Comp. | **192-bit 3-Hyp Collision ($m=3$)** | $R_F=2, R_P=6$ (**8r**) | `grain_lfsr` | 1 | $D_I=16807$ (`r03/witness_rf2_rp6_*`) |
| Comp. | 192-bit 3-Hyp Collision ($m=3$) | $R_F=2, R_P=2..5$ (4–7r) | `grain_lfsr` | 4 | $D_I=7..2401$ (`r02/witness_rf2_rp*`) |
| Comp. | Official 128-bit Preimage/Collision | $R_F=2, R_P=2,3$ (4–5r) | `grain_lfsr` | 4 | $D_I=49, 343$ (`r01/witness_rf2_rp*`) |
| Comp. | 128-bit 2-Hyp | $R_F=2, R_P=4,5$ (6–7r) | `grain_lfsr` | 2 | $D_I=49, 343$ (`r01/witness_rf2_rp*`) |
| Comp. | **Symmetric 128-bit 2-Hyp** | $R_F=4, R_P=0$ (4r) | `grain_lfsr` | 1 | Exact $D_I=2401$ (`r02/witness_rf4_rp0_*`) |
| Comp. | **64-bit 1-Hyp ($R_F=2$ / $R_F=4$)** | $R_P=8..10$ (**12r**) / $R_P=2..5$ (**9r**) | `grain_lfsr` | 7 | Up to $D_1=16807$ (`r01/r02`) |
| Sponge | **FULL 256-bit Zero-Preimage ($\mathrm{IV}=0$)** | $R_F=2, R_P=0$ (2r, 1-blk) | `grain_lfsr` | 1 | $O(1)$ dec. (`r03/witness_sponge_*`) |
| Sponge | **FULL 256-bit Zero-Collision ($\mathrm{IV}=0$)** | $R_F=2, R_P=0$ (2r, 2-blk) | `grain_lfsr` | 1 | $O(1)$ dec. (`r03/witness_sponge_*`) |
| Sponge | **192-bit 3-Hyp ($\mathrm{IV}=0, m=3$)** | $R_F=2, R_P=1$ (**3r**) | `grain_lfsr` | 1 | $D_I=2401$ (`r03/witness_sponge_*`) |
| Sponge | 128-bit 2-Hyp ($\mathrm{IV}=0$) | $R_F=2, R_P=0,1$ (2–3r) | `grain_lfsr` | 2 | $D_I=49, 343$ (`r02/witness_sponge_*`) |
| Sponge | Symmetric 64-bit 1-Hyp ($\mathrm{IV}=0$) | $R_F=4, R_P=0,1$ (4–5r) | `grain_lfsr` | 2 | $D_1=343, 2401$ (`r02/witness_sponge_*`) |

---

## 7. Unified Complexity Comparison, Memory Analysis, and Positioning

### 7.1 Unified $< 2^{128}$ Attack Reach (`data/complexity_r03.json`)

*(Note: `heq` divides raw multiplications by the reduced-round hash cost $32 R_F + 12 R_P$ muls/call; symmetric $R_F \ge 4$ uses `2026/1905` scaling.)*

**Analytical Complexity Models and Survey 2024 Baseline:**
- *Nov 2024 Survey Univariate Interpolation Baseline `[survey2024]`:* Field-op cost $C_{\mathrm{interp}}(D) = D (\log_2 D)^2 \log_2(D p)$ (`data/complexity_comparison.json`). Under 1-hyperplane birthday collision search ($2^{96} \cdot C_{\mathrm{interp}} < 2^{128}$), naive Survey interpolation reaches only $R_P \le 4$ (6r) at $R_F=2$, $R_P \le 2$ (6r) at $R_F=4$, $R_P=0$ (6r) at $R_F=6$, and none at $R_F=8$; even our 1-hyperplane Theorems A–B alone extend this to $R_P \le 11$ (13r at $R_F=2$), $R_P \le 6$ (10r at $R_F=4$), and $R_P \le 2$ (8r at $R_F=6$), while at $R_F=2$ Theorem F\* ($m=3$) surpasses the Survey baseline by $+12$ to $+14$ partial rounds (and fixed-target $m=4$ by $+17$ to $+18$), and Theorem G by $+7$ to $+9$ (1-block $m=3$) and $+11$ to $+14$ (2-block $m=4$).
- *Theorem F\* ($R_F=2$ Compression):* Per-solve cost $(2 + \alpha)\, C_{\mathrm{opt}}(n)\, 7^n$ with $C_{\mathrm{opt}}(n)$ from (15) and Horner recovery factor $\alpha = 0.6321$ ($m=3$ and single-root $m=4$ preimage) or $0.8963$ ($m=4$ collision), multiplied by Pollard-$\rho$ factor $3.1 \cdot 2^{32} \approx 2^{33.63}$ (or table birthday $\sqrt{\pi/2} \cdot 2^{32} \approx 2^{32.33}$) for $m=3$, and by $(1 - 2e^{-1})^{-1} \approx 3.784$ ($+1.92$ bits) for expected $m=4$ fixed-$x_A^*$ collisions.
- *Theorem G ($R_F=2$ Sponge, Any Fixed $\mathrm{IV}$):* $O(1)$ univariate decoupling at $R_P=0$ ($4 \times 5{,}000 = 20{,}000$ muls); for $R_P \ge 1$, per-solve cost $(2 + \alpha)\, C_{\mathrm{opt}}(n)\, 7^n$ using either the proven worst-case matvec bound ($\le 6n - 5$ sweeps, full-bucket overflow/flush) or the conservative empirically calibrated envelope $(1 + 4.2 m^2 + 3.5 m R_P + 0.5 R_P^2) \cdot 7^n$ (upper-bounding all C99 measurements `33.73`, `36.97`, and `74.92` muls/$D_I$, matvec + 1 dot product), multiplied by $2^{33.63}$ Pollard-$\rho$ ($m=3$) or $\times 1.582$ / $\times 3.784$ 2-block multipliers ($m=4$).
- *Symmetric $R_F \in \{4,6,8\}$ (Structured Bivariate Resultant Heuristic `[eprint2026_1905]`):* $C_{\mathrm{res}}(D_I, \deg_Y; \omega) = D_I \cdot (\deg_Y)^{1 - 1/\omega} \cdot (\log_2 D_I)^2$ (also used for the $R_F=2$ CICO-2 baseline) with $D_I = 7^{2 R_F^{\mathrm{eff}} + R_P^{\mathrm{eff}}}$ and $\deg_Y = 7^{\max(0,\, R_F^{\mathrm{eff}} + R_P^{\mathrm{eff}} - \mathbf{1}_{\mathrm{Krylov}})}$, where $\mathbf{1}_{\mathrm{Krylov}} = 1$ for $R_F=2$ (Theorems 1/A) and $R_F=4$ (Theorem B) Compression rows and $0$ otherwise, multiplied by $2^{64}$ for 256-bit collisions (and $1$ for 128-bit preimage), evaluated at Strassen ($\omega = 2.807$) and theoretical Coppersmith–Winograd ($\omega = 2.3728$).

| Mode & Property ($< 2^{128}$) | $R_F$ | 2026 CICO-2 | **Our Best Reach (r01–r03)** | Assumption / Model ($\log_2$ cost) |
|---|---:|---|---|---|
| Comp. 256-bit Col. ($m=3$) | 2 | $R_P \le 8$ (10r) | **$R_P \le 16$ (18r) / 17 (19r) / 18 (20r)** | **Thm F\* UNCONDITIONAL** ($\rho$-raw 122.38, tbl 126.85, heq 125.79) |
| Comp. Fixed-$x_A^*$ ($m=4$) | 2 | $R_P \le 8$ (10r) | **$R_P \le 21$ (23r raw) / 22 (24r heq)** | **Thm F\* fixed-$x_A^*$ ONLY** (26.4% col raw 125.36, heq 122.75) |
| Sponge 256-bit Col. ($m=3$) | 2 | $R_P \le 8$ (10r) | **$R_P \le 11$ (13r worst) / 12 (14r) / 13 (15r heq)** | **Thm G UNCOND.** (worst 125.34, emp. raw 127.14, emp. heq 125.10) |
| Sponge 2-Blk Col. at `0` ($m=4$) | 2 | $R_P \le 8$ (10r) | **$R_P \le 15$ (17r worst) / 16 (18r) / 17–18 (heq)** | **Thm G 100% prob** (worst 123.16, emp. raw 124.46, emp. heq 127.76) |
| Comp. 256-bit Collision | 4 | $R_P \le 5$ (9r) | **$R_P \le 8$ (12r, $\omega=2.807$) / 9 (13r, $\omega=2.373$)** | Thm B + Krylov (`2026/1905` heuristic, 124.10 / 127.12) |
| Sponge 256-bit Collision | 4 | $R_P \le 5$ (9r) | **$R_P \le 6$ (10r, $\omega=2.807$) / 7 (11r, $\omega=2.373$)** | Thm E (`2026/1905` heuristic, 124.10 / 127.12) |
| Comp. 256-bit Collision | 6 | $R_P \le 1$ (7r) / 2 (8r) | **$R_P \le 5$ (11r)** | Thm B (`2026/1905` heuristic, 127.14) |
| Sponge 256-bit Collision | 6 | $R_P \le 1$ (7r) / 2 (8r) | **$R_P \le 3$ (9r)** | Thm E (`2026/1905` heuristic, 125.33) |
| Comp. 256-bit Collision | **8** | None | **$R_P \le 1$ (9r, $\omega=2.807$) / 2 (10r, $\omega=2.373$)** | Thm B (`2026/1905` heuristic, 123.53 / 126.89) |
| Sponge 256-bit Collision | **8** | None | **$R_P = 0$ (8 full rounds, 126.55)** | Thm E (`2026/1905` heuristic) |
| Comp. 128-bit Preimage | **8** | $R_P \le 12$ (20r) | **$R_P \le 13$ (21r) / 14 (22/30r)** | Thm 1 (`2026/1905` heuristic, 124.43 / 125.31) |

### 7.2 Memory Footprint & ePrint `2025/1916` Memory-Weighted Caveats

Outer birthday search via Pollard-$\rho$ runs in $O(1)$ RAM, while inner Wiedemann vectors require $O(n \cdot 7^n)$ words for Theorem F\* ($\approx 394.8$ TiB at $R_P=16$ $m=3$; $2867.1$ TiB at $R_P=17$; $20794.9$ TiB at $R_P=18$) and $O((6m+R_P) 7^{n-1})$ words for Theorem G ($\approx 86.0$ TiB at $R_P=11$ $m=3$; $616.8$ TiB at $R_P=12$). Under a `2025/1916`-style RAM-weighted proxy ($\mathrm{muls}\cdot D_I^{1/3}$), Theorem F\* $m=3$ stays $< 2^{128}$ through $R_P = 14$ (16 rounds, `122.99`) vs `129.71` at $R_P=15$ and `136.42` at $R_P=16$.

### 7.3 Positioning vs. Prior Cryptanalysis & Countermeasures

- **vs. Nov 2024 Survey & Bak–Hostettler (`2026/1905`):** Strictly improves reduced-round reach across all $R_F \in \{2,4,6,8\}$ in both Compression and arbitrary-IV Sponge modes, with zero F4/F5 assumption for $R_F = 2$.
- **Credit & Differentiation vs. Merz–Rodríguez García (`2026/306`, *Skipping Class*), Bak et al. (`2026/150`), and Sanso–Vitto (`2026/1254`):** We explicitly credit Merz–Rodríguez García (`2026/306`) for pioneering round-skipping and direct mode-specific preimage/collision modeling exploiting Kronecker-structured external matrices $M_E = P \otimes M_4$ in Poseidon2(b). Beyond `[survey2024, eprint2026_150, eprint2026_306, eprint2026_1254, eprint2026_1905]`, our work contributes five concrete Poseidon2-64 advances:
  1. Goldilocks-specific back-end collapse $\lambda = (-2)^{1/7} = -2^{55} \pmod p$ eliminating the final full round via $\tilde{\eta}^{(k)} = \mathrm{row}_k(M_4^{-1})$ in both Compression Mode and **arbitrary-IV Sponge Mode** (Theorem E);
  2. explicit $t=8$ cascaded two-full-round skip via uniform ratio $-130/257$ (Theorem B), $7\times$ aligned Krylov $\deg_Y$ reduction (Theorem C), and antisymmetric zero-sum collapse (Theorem D) on non-weak official $M_I$;
  3. zero-cost reduced DRL Gröbner bases verified full-rank across all official $R_P \le 22$ in both Compression (Theorem F\*) and arbitrary-IV Sponge (Theorem G) at $R_F = 2$, removing F4/F5 assumptions;
  4. exact Deferred-Flush Sparse Wiedemann matvec bound (14) matched to exact integer equality in C99 (`2, 24, 252, 2456, 22806`), with full Horner recovery and explicit memory / `2025/1916` proxies; and
  5. 37 cold-verified Goldilocks witnesses across all three constant schedules (`grain_lfsr`, `official_slice`, Survey `shake128`), complementing `2026/150` (which claimed Poseidon-256 and Poseidon2-31m/k resultant CICO bounties while leaving Poseidon2-64 open) and `2026/1254` (cubic $d=3$ degree annihilation on Poseidon).
- **Mitigations:** Replacing $M_E = (I_2 + J_2)\otimes M_4$ with a full $8\times 8$ Cauchy/MDS external matrix (or breaking identical inter-block ratios across halves $A$ and $B$) prevents both Theorems A/B and Theorem E, while preserving full $R_F \ge 8$ retains the safety margin at $R_P = 22$.

---

## Appendix A. Reproducibility

In `r04/release/`, execute:
```bash
env -i /usr/bin/python3 verify_all.py
```
This compiles `c_verifier/verify_poseidon64_c99.c` with `-std=c99 -O2 -Wall -Wextra -Werror -pedantic`, runs the C99 self-test (Goldilocks math, SHAKE128 KAT, Grain LFSR vs `RC8`/`RC12`, HorizenLabs `KAT12`, $P^{-1}(P(x))=x$, and 23 negative tests), dual-verifies all 37/37 witnesses and 14 live mutated witnesses across C99 and pure Python, and validates `eprint_paper_r04.tex` syntax and table consistency.

---

## References

- `[eprint2026_150]` A. Bak, A. Bariant, A. Boeuf, M. Hostettler, and G. Jazeron, *Claiming bounties on small scale Poseidon and Poseidon2 instances using resultant-based algebraic attacks*, IACR Cryptology ePrint Archive `2026/150`, 2026.
- `[eprint2026_1905]` A. Bak and M. Hostettler, *A Better Bivariate Resultant Attack on Round-Reduced Poseidon*, IACR Cryptology ePrint Archive `2026/1905`, 2026.
- `[eprint2026_1692]` A. S. Bhati, S. Tariq, and T. Ashur, *How to Attack Poseidon via Smart Subspace Restriction*, IACR Cryptology ePrint Archive `2026/1692`, 2026.
- `[fglm1993]` J.-C. Faugère, P. M. Gianni, D. Lazard, and T. Mora, *Efficient Computation of Zero-Dimensional Gröbner Bases by Change of Ordering*, Journal of Symbolic Computation, 16(4):329–344, 1993.
- `[poseidon2]` L. Grassi, D. Khovratovich, and M. Schofnegger, *Poseidon2: A Faster Version of the Poseidon Hash Function*, in *Progress in Cryptology – AFRICACRYPT 2023*, LNCS 14064, Springer, pp. 177–203, 2023 (IACR Cryptology ePrint Archive `2023/323`).
- `[eprint2025_954]` L. Grassi, K. Koschatko, and C. Rechberger, *Poseidon and Neptune: Gröbner Basis Cryptanalysis Exploiting Subspace Trails*, IACR Trans. Symmetric Cryptol. 2025(2):34–86, 2025 (IACR Cryptology ePrint Archive `2025/954`).
- `[survey2024]` L. Grassi, C. Rechberger, M. Schofnegger, and D. Khovratovich, *Survey of attacks on Poseidon and Poseidon2*, Poseidon Initiative Technical Report, Nov. 2024.
- `[horizenlabs]` HorizenLabs, Official Poseidon2 Reference Implementation and Parameter Generator (`poseidon2_rust_params.sage`, `poseidon2.rs`), `https://github.com/HorizenLabs/poseidon2`.
- `[eprint2026_1792]` E. Li, F. Liu, and G. Wang, *Beyond Linear Subspace Trails: Nonlinear Subspaces for Gröbner Basis Attacks on Poseidon/Poseidon2 and Neptune*, IACR Cryptology ePrint Archive `2026/1792`, 2026.
- `[eprint2026_967]` E. Li and G. Wang, *Revisiting Linear Subspace Trails in Poseidon*, IACR Cryptology ePrint Archive `2026/967`, 2026.
- `[eprint2026_306]` S.-P. Merz and À. Rodríguez García, *Skipping Class: Algebraic Attacks exploiting weak matrices and operation modes of Poseidon2(b)*, IACR Cryptology ePrint Archive `2026/306`, 2026.
- `[poseidoninit]` Poseidon Initiative / Ethereum Foundation, Attack Reward Program 2026, `https://www.poseidon-initiative.info/` (verified open Dec. 20, 2026).
- `[bundleddata]` PPL-157 Release Dataset, Empirical Benchmarks and Witness Verification Datasets (`data/*.json`, `witnesses/*.json`), bundled in `r04/release/`, Dec. 2026.
- `[ppl157]` Prize Problem Ledger, PPL 157: Reduced-Round Attack on Poseidon-64, `https://prizeproblems.org/problems/157/` (verified open Dec. 20, 2026).
- `[eprint2026_1254]` A. Sanso and G. Vitto, *Top Gun: Degree Annihilation Attacks on Poseidon*, IACR Cryptology ePrint Archive `2026/1254`, 2026.
- `[eprint2026_3174]` H. Suo, S. Chen, G. Liu, and M. Wang, *Improved Dixon Resultants: Applications to Poseidon*, IACR Cryptology ePrint Archive `2026/3174`, 2026.
- `[vow1999]` P. C. van Oorschot and M. J. Wiener, *Parallel Collision Search with Cryptanalytic Applications*, Journal of Cryptology, 12(1):1–28, 1999.
- `[wiedemann1986]` D. H. Wiedemann, *Solving Sparse Linear Equations Over Finite Fields*, IEEE Transactions on Information Theory, 32(1):54–62, 1986.
- `[eprint2025_1916]` Z. Zhao, A. Sanso, G. Vitto, and J. Ding, *Graeffe-Based Attacks on Poseidon and NTT Lower Bounds*, IACR Cryptology ePrint Archive `2025/1916`, 2025.
