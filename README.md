# PPL-157 — Poseidon-64 Reduced-Round Cryptanalysis Release (`r04/release`)

**Author:** Alex Lee (`alex@hushantech.com`)  
**Date:** December 20, 2026 (submission-ready draft; 19 verified references)  
**Target:** Poseidon-64 (Poseidon2 over Goldilocks $p = 2^{64} - 2^{32} + 1$, $t = 8$, $d = 7$, official full rounds $(R_F, R_P) = (8, 22)$, Compression Mode & arbitrary-IV Sponge Mode).  
**Program:** Ethereum Foundation / Poseidon Initiative — Attack Reward Program 2026 (`https://prizeproblems.org/problems/157/`, `https://www.poseidon-initiative.info/`, deadline `2026-12-31`).

---

## One-Command Empty-Environment Cold Verification

From inside `r04/release/` (or via path from any directory), requiring only `/usr/bin/gcc` and standard-library Python 3 (no `.venv`, no third-party libraries, no network access, no environment variables):

```bash
env -i /usr/bin/python3 verify_all.py
```

Or with explicit minimal `PATH`:

```bash
env -i PATH=/usr/bin:/bin python3 verify_all.py
```

Use `--json` for machine-readable output:

```bash
env -i /usr/bin/python3 verify_all.py --json
```

### What `verify_all.py` Checks Automatically
1. **Strict ISO C99 Zero-Shared-Code Verifier (`c_verifier/verify_poseidon64_c99.c`):**
   - Compiles cleanly with `-std=c99 -O2 -Wall -Wextra -Werror -pedantic` (zero GNU `__uint128_t` extensions, zero external libraries; includes standalone Keccak-f[1600]/SHAKE128, 80-bit Grain LFSR, Gaussian elimination mod $p$, weak internal-matrix checks, permutation inversion, and strict JSON parser).
   - Runs `--self-test` under `env={}` (Goldilocks boundary arithmetic, NIST FIPS 202 SHAKE128 KAT, HorizenLabs `KAT12`, exact `RC8`/`RC12` Grain LFSR reproduction, $P^{-1}(P(x)) = x$ on `(8, 22)`, positive Compression/Sponge/CICO checks, and **23 negative mutation rejections**).
2. **Pure-Python Reference Verifier (`py_verifier/verify_poseidon64.py`):**
   - Runs `--self-test` under `env={}` (including **18 negative mutation checks**).
3. **37/37 Positive Witnesses Dual-Verified Bit-for-Bit:**
   - Runs BOTH the C99 binary and the pure-Python verifier under `env={}` on all **37 witnesses** (`witnesses/manifest.json`), verifying `"verified": true` and bit-exact digest agreement across both independent implementations.
4. **14 Live Mutated-Witness Negative CLI Tests:**
   - Mutates real bundled witnesses (1-bit flips, identical pairs, `x[0]=p`, `x[0]=-1`, `x[0]=true`, truncated vectors, odd `r_f`, mismatched SHAKE128 `instance_idx`, linearly dependent `eta`, weak zero-diagonal `M_I`) and asserts rejection by BOTH CLIs.
5. **LaTeX Syntax & Paper-Data Consistency:**
   - Runs a deterministic comment-aware LaTeX parser over `eprint_paper_r04.tex` (pure ASCII, balanced braces/math/environments, `\label`/`\ref`, `\bibitem`/`\cite`, exact per-row `tabular` column counts) and cross-checks headline numbers in both `eprint_paper_r04.tex` and `eprint_paper_r04.md` against `data/*.json`.

### Manual Standalone C99 Verifier Commands

```bash
gcc -std=c99 -O2 -Wall -Wextra -Werror -pedantic c_verifier/verify_poseidon64_c99.c -o ./verify_poseidon64_c99
./verify_poseidon64_c99 --self-test
./verify_poseidon64_c99 --witness witnesses/r03/witness_rf2_rp6_3hyperplane_192bit.json
```

---

## Release Directory Layout

| Path | Purpose |
|---|---|
| [`README.md`](README.md) | This standalone reviewer and reproduction guide |
| [`eprint_paper_r04.tex`](eprint_paper_r04.tex) | Single-file self-contained IACR ePrint LaTeX manuscript (19 verified inline references, standard packages; ready for direct Overleaf / TeX Live 2-pass PDF build) |
| [`eprint_paper_r04.md`](eprint_paper_r04.md) | Synchronized Markdown companion of the ePrint manuscript |
| [`verify_all.py`](verify_all.py) | One-command `env -i` end-to-end verification script (stdlib Python 3 only) |
| [`c_verifier/verify_poseidon64_c99.c`](c_verifier/verify_poseidon64_c99.c) | Zero-shared-code standalone ISO C99 verifier |
| [`py_verifier/`](py_verifier/) | Frozen pure-Python reference verifier and official HorizenLabs constants |
| [`witnesses/`](witnesses/) | 37 verified witness JSONs (`r01/`: 12, `r02/`: 19, `r03/`: 6) + `manifest.json` |
| [`data/`](data/) | Empirical C99 mul benchmarks, Kronecker/Sylvester probe outputs, and `< 2^128` reach tables |

---

## LaTeX Compilation Note (`pdflatex`)

`pdflatex`, `xelatex`, `chktex`, and `lacheck` are **not installed** on a minimal headless Linux environment. Accordingly, PDF compilation was not executed locally; syntactic, structural, delimiter, `tabular`, `\label`/`\ref`, `\bibitem`/`\cite`, and pure-ASCII correctness of `eprint_paper_r04.tex` are validated via the strict static LaTeX checker in `verify_all.py` and independent read-only audit. On any standard TeX Live system (or Overleaf / ePrint server), compile cleanly with two passes (no external `.bib` needed):

```bash
pdflatex eprint_paper_r04.tex && pdflatex eprint_paper_r04.tex
```

---

## Explicit Scope & Scientific Caveats

1. **Full Official Poseidon2-64 `(RF=8, RP=22)` Remains Unbroken:** All results address reduced-round variants per Attack Reward Program 2026 rules.
2. **Fixed-Target Scope for $m = 4$ Compression Mode:** Theorem F\* with $m=4$ ($R_P \le 21\text{–}22$) targets only the instance-fixed vector $x_A^* = \frac{1}{3} M_4^{-1}(c^{(0)}_B - 2c^{(0)}_A)$ ($\approx 63.2\%$ preimage / $\approx 26.4\%$ collision per random instance), whereas Theorem F\* with $m=3$ ($R_P \le 16\text{–}18$) and 2-block Theorem G ($R_P \le 15\text{–}18$ at `[0,0,0,0]`) give **100%-probability unconditional 256-bit collisions**.
3. **Memory Footprint:** Inner Deferred-Flush Sparse Wiedemann vectors require $O(n \cdot 7^n)$ Goldilocks elements ($\approx 394.8$ TiB at $R_P=16, m=3$ Compression; $\approx 86.0$ TiB at $R_P=11, m=3$ Sponge); `data/complexity_r03.json` separates raw ops, hash-call equivalents, working RAM, and `2025/1916`-style RAM-weighted proxies ($R_P \le 14$).
4. **Symmetric $R_F \in \{4, 6, 8\}$ Scaling:** Higher-$R_F$ bounds rely on Bak–Hostettler (`2026/1905`) structured bivariate resultant scaling (degrees empirically checked up to `RF=4, RP=0,1` and `RF=6, RP=0`).
