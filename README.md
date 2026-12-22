# Algebraic Cryptanalysis of Reduced-Round Poseidon2-64 in Compression and Sponge Modes

**Author:** Alex Lee (`alex@hushantech.com`, Independent Researcher)  
**Date:** December 22, 2026  
**Repository:** https://github.com/kingsgold/poseidon64-reduced-round-cryptanalysis  
**Target:** Reduced-round Poseidon2-64 over the Goldilocks prime $p = 2^{64} - 2^{32} + 1$ ($t = 8$, $d = 7$, full rounds $(R_F, R_P) = (8, 22)$) in compression mode and arbitrary-IV sponge mode.

## Quick Verification

Requires only `gcc` (or `cc`) and standard-library Python 3 (no external packages or network access):

```bash
python3 verify_all.py
```

Or with a minimal environment:

```bash
env -i /usr/bin/python3 verify_all.py
```

### Checks Performed by `verify_all.py`
1. Compiles `c_verifier/verify_poseidon64_c99.c` with `-std=c99 -O2 -Wall -Wextra -Werror -pedantic` and runs `--self-test` (including 23 negative mutation checks).
2. Runs `py_verifier/verify_poseidon64.py --self-test` (including 18 negative mutation checks).
3. Independently verifies all 37 witnesses (`witnesses/manifest.json`: 30 compression, 7 sponge) in both C99 and Python with bit-exact digest agreement.
4. Mutates real witnesses into 14 invalid test cases and confirms rejection by both verifiers.
5. Validates LaTeX syntax, references, citations, tabular column counts, and paper-to-JSON numerical consistency across `eprint_paper_r04.tex` and `eprint_paper_r04.md`.

## Directory Layout

| Path | Description |
|---|---|
| `eprint_paper_r04.tex` | Self-contained IACR ePrint LaTeX manuscript |
| `eprint_paper_r04.md` | Synchronized Markdown summary |
| `verify_all.py` | End-to-end verification driver (stdlib Python 3) |
| `c_verifier/verify_poseidon64_c99.c` | Standalone ISO C99 verifier |
| `py_verifier/` | Pure-Python reference verifier and Goldilocks constants |
| `witnesses/` | 37 verified witness JSON files and `manifest.json` |
| `data/` | Sparse Wiedemann benchmarks, algebraic probes, and complexity tables |

## Compiling the PDF

The manuscript is self-contained (standard packages, inline bibliography):

```bash
pdflatex eprint_paper_r04.tex && pdflatex eprint_paper_r04.tex
```

Tectonic 0.17.0 (`tectonic eprint_paper_r04.tex`) also compiles cleanly without extra configuration.

## Scope Notes

- Full-round Poseidon2-64 $(R_F = 8, R_P = 22)$ remains unbroken.
- Compression $h = 4$ ($R_P \le 21$--$22$) targets only the instance-fixed vector $x_A^*$, whereas $h = 3$ ($R_P \le 16$--$18$) and two-block sponge $h = 4$ ($R_P \le 15$--$18$ at `[0,0,0,0]`) give unconditional 256-bit collisions.
- High-$R_P$ sparse Wiedemann runs require $O(n \cdot 7^{n-1})$ words of RAM (reported alongside raw multiplications, hash-call equivalents, and `2025/1916`-style RAM-weighted proxies in `data/complexity_r03.json`).
- Symmetric $R_F \in \{4, 6, 8\}$ bounds use Bak--Hostettler (`ePrint 2026/1905`) structured bivariate resultant scaling.
