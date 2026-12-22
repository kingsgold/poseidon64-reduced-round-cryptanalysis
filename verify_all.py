#!/usr/bin/env python3
"""Standalone env -i verification driver for the PPL-157 Poseidon-64 ePrint release package.

Designed to execute with zero external Python packages, zero repository parent imports,
and an empty environment:
    env -i /usr/bin/python3 verify_all.py

Checks performed:
  1. Strict ISO C99 compilation (-std=c99 -O2 -Wall -Wextra -Werror -pedantic) of
     c_verifier/verify_poseidon64_c99.c and C99 --self-test execution (env={}).
  2. Pure-Python reference verifier --self-test execution (env={}).
  3. Dual-implementation bit-exact verification of all 37/37 witnesses in witnesses/
     (comparing C99 digests against Python digests on every single witness).
  4. Live adversarial rejection of 14 mutated/malformed witnesses on BOTH C99 and Python CLIs.
  5. Deterministic comment-aware LaTeX syntax, delimiter, tabular column count, label/ref,
     bibitem/cite, and paper-to-JSON-data consistency validation on eprint_paper_r04.tex/.md.
  6. Release directory hygiene check (zero files > 2 MiB).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

RELEASE_DIR = Path(__file__).resolve().parent
P_GOLDILOCKS = (1 << 64) - (1 << 32) + 1

ALLOWED_PACKAGES = {
    "fontenc",
    "lmodern",
    "microtype",
    "xurl",
    "geometry",
    "amsmath",
    "amssymb",
    "amsthm",
    "booktabs",
    "array",
    "xcolor",
    "hyperref",
}

MATH_ENVS = {
    "equation",
    "equation*",
    "align",
    "align*",
    "gather",
    "gather*",
    "multline",
    "multline*",
    "pmatrix",
    "bmatrix",
    "vmatrix",
    "cases",
    "array",
}

ALIGN_ENVS = {"tabular", "array", "pmatrix", "bmatrix", "vmatrix", "cases", "align", "align*"}


def find_c_compiler() -> str:
    for cand in (shutil.which("gcc"), "/usr/bin/gcc", shutil.which("cc"), "/usr/bin/cc"):
        if cand and Path(cand).exists():
            return cand
    raise RuntimeError("No C compiler (gcc/cc) found; install gcc or run with standard system paths.")


def strip_latex_comments_and_mask_verbatim(text: str, errors: list[str] | None = None) -> tuple[str, list[str]]:
    """Strip full-line % comments, flag inline unescaped % prose truncation, and mask verbatim blocks."""
    lines = text.splitlines()
    masked_lines: list[str] = []
    in_verbatim = False
    for lineno, line in enumerate(lines, 1):
        if in_verbatim:
            if r"\end{verbatim}" in line:
                in_verbatim = False
                masked_lines.append("")
            else:
                masked_lines.append("")
            continue
        if r"\begin{verbatim}" in line:
            in_verbatim = True
            masked_lines.append("")
            continue
        # Scan for unescaped %
        out_chars: list[str] = []
        i = 0
        while i < len(line):
            ch = line[i]
            if ch == "\\" and i + 1 < len(line):
                out_chars.append(ch)
                out_chars.append(line[i + 1])
                i += 2
                continue
            if ch == "%":
                if errors is not None and line[:i].strip() != "":
                    errors.append(
                        f"Line {lineno}: unescaped inline '%' after prose/math (use '\\%' if percent sign intended)"
                    )
                break
            out_chars.append(ch)
            i += 1
        masked_lines.append("".join(out_chars))
    return "\n".join(masked_lines), masked_lines


def count_tabular_columns(spec: str) -> int:
    """Count declared columns in a LaTeX tabular column specification like '@{}llllrl@{}'."""
    s = spec
    # Strip @{...}
    while "@{" in s:
        idx = s.index("@{")
        depth = 0
        j = idx + 1
        while j < len(s):
            if s[j] == "{":
                depth += 1
            elif s[j] == "}":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        s = s[:idx] + s[j + 1 :]
    # Expand simple *{N}{body}
    s = re.sub(r"\*\{(\d+)\}\{([^}]*)\}", lambda m: int(m.group(1)) * m.group(2), s)
    # Count column specifiers l, c, r, p{...}, m{...}, b{...}
    # Strip {width} args after p/m/b
    s = re.sub(r"([pmb])\{[^}]*\}", r"\1", s)
    return sum(1 for ch in s if ch in ("l", "c", "r", "p", "m", "b", "X"))


def validate_latex_file(tex_path: Path) -> dict[str, Any]:
    raw_bytes = tex_path.read_bytes()
    non_ascii = [(idx, b) for idx, b in enumerate(raw_bytes) if b >= 128]
    if non_ascii:
        raise ValueError(f"{tex_path.name} contains non-ASCII byte at offset {non_ascii[0][0]}")

    text = raw_bytes.decode("ascii")
    errors: list[str] = []

    if re.search(r"\b(TODO|FIXME|XXX|TBD)\b", text):
        errors.append("Found unresolved TODO/FIXME/XXX/TBD placeholder")

    # Reject Markdown inline-code backticks in LaTeX (allow TeX curly quotes `` or single `)
    clean, lines = strip_latex_comments_and_mask_verbatim(text, errors=errors)
    if re.search(r"`[A-Za-z0-9_./*\\-]{2,}`", clean):
        m = re.search(r"`[A-Za-z0-9_./*\\-]{2,}`", clean)
        errors.append(f"Found Markdown-style inline code backticks in LaTeX: {m.group(0) if m else ''}")

    for req in (r"\documentclass", r"\begin{document}", r"\end{document}", r"\begin{abstract}", r"\end{abstract}", r"\begin{thebibliography}", r"\end{thebibliography}"):
        if req not in clean:
            errors.append(f"Missing required LaTeX construct: {req}")

    # Package whitelist
    for m in re.finditer(r"\\usepackage(?:\[[^\]]*\])?\{([^}]+)\}", clean):
        for pkg in m.group(1).split(","):
            pkg_s = pkg.strip()
            if pkg_s not in ALLOWED_PACKAGES:
                errors.append(f"Disallowed or non-standard LaTeX package: {pkg_s}")

    # Balanced braces (respecting \{ and \})
    brace_depth = 0
    for lineno, line in enumerate(lines, 1):
        i = 0
        while i < len(line):
            ch = line[i]
            if ch == "\\" and i + 1 < len(line):
                i += 2
                continue
            if ch == "{":
                brace_depth += 1
            elif ch == "}":
                brace_depth -= 1
                if brace_depth < 0:
                    errors.append(f"Unmatched '}}' at line {lineno}")
                    brace_depth = 0
            i += 1
    if brace_depth != 0:
        errors.append(f"Unclosed '{{' braces remaining at EOF (depth={brace_depth})")

    # Environment stack + math/alignment state + tabular column checks
    env_stack: list[tuple[str, int, int]] = []  # (env_name, lineno, tabular_ncols)
    inline_math = False
    bracket_math = False
    paren_math = False

    def in_math() -> bool:
        return inline_math or bracket_math or paren_math or any(e[0] in MATH_ENVS for e in env_stack)

    def in_align() -> bool:
        return any(e[0] in ALIGN_ENVS for e in env_stack)

    # Exempt argument ranges for \label, \ref, \eqref, \cite, \bibitem, \url, \href
    exempt_cmd_re = re.compile(r"\\(?:label|ref|eqref|cite|bibitem|url|href)\{[^}]*\}")

    def extract_braced(s: str, start: int) -> tuple[str, int] | None:
        if start >= len(s) or s[start] != "{":
            return None
        depth = 0
        j = start
        while j < len(s):
            if s[j] == "\\" and j + 1 < len(s):
                j += 2
                continue
            if s[j] == "{":
                depth += 1
            elif s[j] == "}":
                depth -= 1
                if depth == 0:
                    return s[start + 1 : j], j + 1
            j += 1
        return None

    for lineno, line in enumerate(lines, 1):
        # Skip \newcommand macro definitions for math-mode _/^ checking (already brace-checked above)
        is_newcommand = line.lstrip().startswith(r"\newcommand{")

        # Replace exempt commands with spaces for _ / ^ / & scanning
        scan_line = exempt_cmd_re.sub(" ", line)

        # Scan character by character on scan_line with inline \begin{...} / \end{...} tracking
        i = 0
        while i < len(scan_line):
            if scan_line.startswith(r"\begin{", i):
                res_b = extract_braced(scan_line, i + 6)
                if res_b is not None:
                    env_name, nxt_i = res_b
                    ncols = 0
                    if env_name == "tabular":
                        res_spec = extract_braced(scan_line, nxt_i)
                        if res_spec is None:
                            errors.append(f"Line {lineno}: \\begin{{tabular}} missing braced column spec")
                        else:
                            spec_str, nxt_i = res_spec
                            ncols = count_tabular_columns(spec_str)
                            if ncols < 1:
                                errors.append(f"Line {lineno}: could not parse tabular column count in '{spec_str}'")
                    env_stack.append((env_name, lineno, ncols))
                    i = nxt_i
                    continue
            if scan_line.startswith(r"\end{", i):
                res_e = extract_braced(scan_line, i + 4)
                if res_e is not None:
                    env_name, nxt_i = res_e
                    if not env_stack or env_stack[-1][0] != env_name:
                        top = env_stack[-1][0] if env_stack else "<empty>"
                        errors.append(f"Line {lineno}: \\end{{{env_name}}} does not match open \\begin{{{top}}}")
                    else:
                        env_stack.pop()
                    i = nxt_i
                    continue

            ch = scan_line[i]
            if ch == "\\" and i + 1 < len(scan_line):
                nxt = scan_line[i + 1]
                if nxt == "[":
                    if bracket_math:
                        errors.append(f"Line {lineno}: nested '\\['")
                    bracket_math = True
                    i += 2
                    continue
                if nxt == "]":
                    if not bracket_math:
                        errors.append(f"Line {lineno}: unmatched '\\]'")
                    bracket_math = False
                    i += 2
                    continue
                if nxt == "(":
                    if paren_math:
                        errors.append(f"Line {lineno}: nested '\\('")
                    paren_math = True
                    i += 2
                    continue
                if nxt == ")":
                    if not paren_math:
                        errors.append(f"Line {lineno}: unmatched '\\)'")
                    paren_math = False
                    i += 2
                    continue
                i += 2
                continue
            if ch == "$":
                if i + 1 < len(scan_line) and scan_line[i + 1] == "$":
                    errors.append(f"Line {lineno}: avoid raw '$$' display math in LaTeX")
                    i += 2
                    continue
                inline_math = not inline_math
            elif ch in ("_", "^") and not is_newcommand:
                if not in_math():
                    ctx = scan_line[max(0, i - 15) : min(len(scan_line), i + 15)]
                    errors.append(f"Line {lineno}: unescaped '{ch}' outside math mode near '{ctx.strip()}'")
            elif ch == "&":
                if not in_align():
                    ctx = scan_line[max(0, i - 15) : min(len(scan_line), i + 15)]
                    errors.append(f"Line {lineno}: unescaped '&' outside tabular/align near '{ctx.strip()}'")
            i += 1

    # Full block-based tabular row & column validation (handles single-line, multi-line, nested matrix, and multiple \\ per line)
    scan_clean = exempt_cmd_re.sub(" ", clean)
    pos = 0
    while True:
        idx_b = scan_clean.find(r"\begin{tabular}", pos)
        if idx_b < 0:
            break
        res_spec = extract_braced(scan_clean, idx_b + len(r"\begin{tabular}"))
        if res_spec is None:
            pos = idx_b + len(r"\begin{tabular}")
            continue
        spec_str, body_start = res_spec
        ncols = count_tabular_columns(spec_str)
        # Find matching \end{tabular} respecting nested tabulars if any
        idx_e = scan_clean.find(r"\end{tabular}", body_start)
        if idx_e < 0:
            break
        body = scan_clean[body_start:idx_e]
        pos = idx_e + len(r"\end{tabular}")

        # Split body into logical rows at depth 0 (nested \begin...\end ignored for \\ and &)
        rows: list[tuple[str, int]] = []
        row_chars: list[str] = []
        row_amps = 0
        nested_depth = 0
        k = 0
        while k < len(body):
            if body.startswith(r"\begin{", k):
                rb = extract_braced(body, k + 6)
                if rb is not None:
                    nested_depth += 1
                    row_chars.append(body[k : rb[1]])
                    k = rb[1]
                    continue
            if body.startswith(r"\end{", k):
                re_env = extract_braced(body, k + 4)
                if re_env is not None:
                    nested_depth = max(0, nested_depth - 1)
                    row_chars.append(body[k : re_env[1]])
                    k = re_env[1]
                    continue
            if body[k] == "\\" and k + 1 < len(body):
                if body[k + 1] == "\\" and nested_depth == 0:
                    rows.append(("".join(row_chars), row_amps))
                    row_chars = []
                    row_amps = 0
                    k += 2
                    if k < len(body) and body[k] == "[":
                        end_br = body.find("]", k)
                        if end_br != -1:
                            k = end_br + 1
                    continue
                row_chars.append(body[k : k + 2])
                k += 2
                continue
            if body[k] == "&" and nested_depth == 0:
                row_amps += 1
            row_chars.append(body[k])
            k += 1

        tail_str = re.sub(r"\\(?:toprule|midrule|bottomrule|hline)|\\cline\{[^}]*\}", "", "".join(row_chars)).strip()
        if tail_str:
            errors.append(f"Tabular ending before offset {pos} has trailing content without '\\\\': {tail_str[:60]}")

        for r_txt, amps in rows:
            clean_row = re.sub(r"\\(?:toprule|midrule|bottomrule|hline)|\\cline\{[^}]*\}", "", r_txt).strip()
            if not clean_row:
                continue
            if ncols > 0 and amps != ncols - 1:
                errors.append(
                    f"Tabular row has {amps + 1} columns (expected {ncols}): {clean_row[:80]}"
                )

    if env_stack:
        errors.append(f"Unclosed environments remaining: {env_stack}")
    if inline_math:
        errors.append("Unclosed inline math '$'")
    if bracket_math:
        errors.append("Unclosed display math '\\['")
    if paren_math:
        errors.append("Unclosed inline math '\\('")

    # \left / \right balance
    n_left = len(re.findall(r"\\left(?![A-Za-z])", clean))
    n_right = len(re.findall(r"\\right(?![A-Za-z])", clean))
    if n_left != n_right:
        errors.append(f"Unbalanced \\left ({n_left}) vs \\right ({n_right})")

    # Labels & refs
    labels = re.findall(r"\\label\{([^}]+)\}", clean)
    if len(labels) != len(set(labels)):
        errors.append("Duplicate \\label definitions found")
    label_set = set(labels)
    refs = re.findall(r"\\(?:eq)?ref\{([^}]+)\}", clean)
    missing_refs = sorted(set(refs) - label_set)
    if missing_refs:
        errors.append(f"Undefined \\ref/\\eqref targets: {missing_refs}")

    # Citations & bibitems
    bibitems = re.findall(r"\\bibitem\{([^}]+)\}", clean)
    if len(bibitems) != len(set(bibitems)):
        errors.append("Duplicate \\bibitem entries found")
    bib_set = set(bibitems)
    cites: set[str] = set()
    for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", clean):
        for k in m.group(1).split(","):
            cites.add(k.strip())
    missing_cites = sorted(cites - bib_set)
    uncited_bibs = sorted(bib_set - cites)
    if missing_cites:
        errors.append(f"Undefined \\cite keys: {missing_cites}")
    if uncited_bibs:
        errors.append(f"Uncited \\bibitem entries: {uncited_bibs}")

    if errors:
        raise ValueError("LaTeX validation failed:\n  - " + "\n  - ".join(errors))

    return {
        "pure_ascii": True,
        "lines": len(lines),
        "labels_count": len(labels),
        "refs_resolved": len(set(refs)),
        "bibitems_count": len(bibitems),
        "cites_resolved": len(cites),
        "errors": [],
    }


def verify_paper_consistency() -> dict[str, Any]:
    tex_text = (RELEASE_DIR / "eprint_paper_r04.tex").read_text(encoding="ascii")
    md_text = (RELEASE_DIR / "eprint_paper_r04.md").read_text(encoding="utf-8")
    comp = json.loads((RELEASE_DIR / "data" / "complexity_r03.json").read_text(encoding="utf-8"))
    emp = json.loads((RELEASE_DIR / "data" / "empirical_complexity_r03.json").read_text(encoding="utf-8"))
    manifest = json.loads((RELEASE_DIR / "witnesses" / "manifest.json").read_text(encoding="utf-8"))

    required_tokens = [
        str(manifest["total_witnesses"]),  # "37"
        str(comp["theorem_f_star_compression_rf2"]["m3_unconditional_256bit_collision"]["log2_rho_raw_at_max"]),       # "122.38"
        str(comp["theorem_f_star_compression_rf2"]["m3_unconditional_256bit_collision"]["log2_table_raw_at_max"]),     # "126.85"
        str(comp["theorem_f_star_compression_rf2"]["m3_unconditional_256bit_collision"]["log2_rho_heq_at_max"]),       # "125.79"
        str(comp["theorem_f_star_compression_rf2"]["m4_fixed_target_xA_star_ONLY"]["log2_expected_col_raw_at_max"]),   # "125.36"
        str(comp["theorem_f_star_compression_rf2"]["m4_fixed_target_xA_star_ONLY"]["log2_expected_col_heq_at_max"]),   # "122.75"
        str(comp["theorem_g_sponge_rf2_any_iv"]["m3_unconditional_256bit_sponge_collision"]["log2_proven_worst_raw_at_max"]),  # "125.34"
        str(comp["theorem_g_sponge_rf2_any_iv"]["m3_unconditional_256bit_sponge_collision"]["log2_empirical_raw_at_max"]),     # "127.14"
        "123.16",
        "124.46",
        "127.76",
        "125.10",
        "124.10",
        "127.12",
        "127.14",
        "125.33",
        "123.53",
        "126.89",
        "126.55",
        "124.43",
        "125.31",
        "32 R_F + 12 R_P",
        "280",
        "2401",
        "22,806",
        "0xff7fffff00000001",
        "394.8",
        "86.0",
        "122.99",
        "unbroken",
    ]
    for stale in ("200 field multiplications", "200 muls/hash", r"\log_2 200"):
        if stale in tex_text or stale in md_text:
            raise ValueError(f"Stale heq divisor '{stale}' still present in paper (.tex or .md)")

    tex_norm = tex_text.replace("{,}", ",")
    # Verify exact Theorem F* and Theorem G empirical & bound mul counts appear in both .tex and .md
    for row in emp["theorem_f_benchmarks"]:
        for key in ("r03_deferred_matvec_muls", "full_minpoly_proven_bound"):
            val = int(row[key])
            val_comma = f"{val:,}"
            if (val_comma not in tex_norm and str(val) not in tex_norm) or (val_comma not in md_text and str(val) not in md_text):
                raise ValueError(f"Theorem F* benchmark {key}={val_comma} missing from paper (.tex or .md)")
    for row in emp["theorem_g_benchmarks"]:
        for key in ("dense_matvec_muls", "proven_matvec_worst_bound"):
            val = int(row[key])
            val_comma = f"{val:,}"
            if (val_comma not in tex_norm and str(val) not in tex_norm) or (val_comma not in md_text and str(val) not in md_text):
                raise ValueError(f"Theorem G benchmark {key}={val_comma} missing from paper (.tex or .md)")

    for tok in required_tokens:
        if tok not in tex_norm:
            raise ValueError(f"Required verified value '{tok}' missing from eprint_paper_r04.tex")
        if tok not in md_text:
            raise ValueError(f"Required verified value '{tok}' missing from eprint_paper_r04.md")

    # Verify compression=30 and sponge=7 totals in manifest match paper claims
    comp_cnt = sum(v for k, v in manifest["counts_by_kind"].items() if k.startswith("compression_"))
    sp_cnt = sum(v for k, v in manifest["counts_by_kind"].items() if k.startswith("sponge_"))
    if comp_cnt != 30 or sp_cnt != 7:
        raise ValueError(f"Unexpected witness split comp={comp_cnt}, sponge={sp_cnt}")

    return {"checked_tokens": len(required_tokens), "compression_witnesses": comp_cnt, "sponge_witnesses": sp_cnt}


def extract_digest_signature(verifier_out: dict[str, Any]) -> dict[str, Any]:
    """Normalize digest fields emitted by both C99 and Python verifiers for bit-exact comparison."""
    if "h1" in verifier_out and "h2" in verifier_out:
        return {"h1": verifier_out["h1"], "h2": verifier_out["h2"]}
    if "digest" in verifier_out:
        return {"digest": verifier_out["digest"]}
    raise ValueError(f"No digest fields found in verifier output: {verifier_out}")


def build_mutated_negative_cases(tmp_dir: Path) -> list[tuple[str, Path]]:
    """Construct 14 adversarial mutated witness JSON files from genuine release witnesses."""
    w_col = json.loads((RELEASE_DIR / "witnesses" / "r02" / "witness_rf2_rp4_rc8slice_FULL_256bit_collision.json").read_text(encoding="utf-8"))
    w_pre = json.loads((RELEASE_DIR / "witnesses" / "r03" / "witness_rf2_rp5_survey_i1_FULL_256bit_preimage.json").read_text(encoding="utf-8"))
    w_lin = json.loads((RELEASE_DIR / "witnesses" / "r03" / "witness_rf2_rp6_3hyperplane_192bit.json").read_text(encoding="utf-8"))
    w_sp_lin = json.loads((RELEASE_DIR / "witnesses" / "r03" / "witness_sponge_rf2_rp1_IV0_3hyperplane_192bit.json").read_text(encoding="utf-8"))
    w_sp_pre = json.loads((RELEASE_DIR / "witnesses" / "r03" / "witness_sponge_rf2_rp0_IV0_FULL_256bit_zero_preimage.json").read_text(encoding="utf-8"))
    w_sp_mb = json.loads((RELEASE_DIR / "witnesses" / "r03" / "witness_sponge_rf2_rp0_IV0_2block_FULL_256bit_collision.json").read_text(encoding="utf-8"))

    mutations: list[tuple[str, dict[str, Any]]] = []

    m1 = json.loads(json.dumps(w_col))
    m1["x1"][0] ^= 1
    mutations.append(("N_live_01_bitflip_collision_x1", m1))

    m2 = json.loads(json.dumps(w_pre))
    m2["target"][0] ^= 1
    mutations.append(("N_live_02_bitflip_preimage_target", m2))

    m3 = json.loads(json.dumps(w_col))
    m3["x2"] = list(m3["x1"])
    mutations.append(("N_live_03_identical_x1_x2", m3))

    m4 = json.loads(json.dumps(w_pre))
    m4["x"][0] = P_GOLDILOCKS
    mutations.append(("N_live_04_field_elem_equals_P", m4))

    m5 = json.loads(json.dumps(w_pre))
    m5["x"][2] = -1
    mutations.append(("N_live_05_negative_field_elem", m5))

    m6 = json.loads(json.dumps(w_pre))
    m6["x"][3] = True
    mutations.append(("N_live_06_boolean_field_elem", m6))

    m7 = json.loads(json.dumps(w_pre))
    m7["x"] = m7["x"][:7]
    mutations.append(("N_live_07_truncated_input_len7", m7))

    m8 = json.loads(json.dumps(w_pre))
    m8["r_f"] = 3
    mutations.append(("N_live_08_odd_rf", m8))

    m9 = json.loads(json.dumps(w_pre))
    m9["instance_idx"] = 0  # Genuine witness was solved for instance_idx = 1
    mutations.append(("N_live_09_wrong_shake128_instance_idx", m9))

    m10 = json.loads(json.dumps(w_lin))
    m10["eta"][1] = [(2 * v) % P_GOLDILOCKS for v in m10["eta"][0]]
    m10["target"][1] = (2 * m10["target"][0]) % P_GOLDILOCKS
    mutations.append(("N_live_10_dependent_eta_rows", m10))

    m11 = json.loads(json.dumps(w_sp_lin))
    m11["m2"] = list(m11["m1"])
    mutations.append(("N_live_11_trivial_sponge_m1_eq_m2", m11))

    m12 = json.loads(json.dumps(w_sp_mb))
    m12["blocks2"] = json.loads(json.dumps(m12["blocks1"]))
    mutations.append(("N_live_12_trivial_sponge_multiblock_eq", m12))

    m13 = json.loads(json.dumps(w_sp_pre))
    m13["target"][3] ^= 1
    mutations.append(("N_live_13_bitflip_sponge_preimage_target", m13))

    m14 = json.loads(json.dumps(w_pre))
    # Weak custom diag_m_1 (zero at lane 4, require_official_matrix=False)
    weak_diag = [12216033376705242021, 2072934925475504800, 16432743296706583078, 1287600597097751715, 0, 3057917794534811537, 4460508886913832365, 4574242228824269566]
    m14["diag_m_1"] = weak_diag
    m14["require_official_matrix"] = False
    mutations.append(("N_live_14_weak_zero_diag_rejected", m14))

    out: list[tuple[str, Path]] = []
    for name, obj in mutations:
        p = tmp_dir / f"{name}.json"
        p.write_text(json.dumps(obj), encoding="utf-8")
        out.append((name, p))
    return out


def run_all_checks() -> dict[str, Any]:
    t0 = time.monotonic()
    cc = find_c_compiler()
    c_src = RELEASE_DIR / "c_verifier" / "verify_poseidon64_c99.c"
    py_ver = RELEASE_DIR / "py_verifier" / "verify_poseidon64.py"
    manifest_path = RELEASE_DIR / "witnesses" / "manifest.json"

    compile_env = {"PATH": os.environ.get("PATH") or "/usr/bin:/bin"}
    empty_env: dict[str, str] = {}

    results: dict[str, Any] = {
        "release_dir": str(RELEASE_DIR),
        "env_i_compatible": True,
        "compiler": cc,
        "python_executable": sys.executable,
    }

    with tempfile.TemporaryDirectory() as tmp_str:
        tmp_dir = Path(tmp_str)
        c_exe = tmp_dir / "verify_poseidon64_c99"

        # 1. Compile standalone C99 verifier strictly under -std=c99 -Wall -Wextra -Werror -pedantic
        r_cc = subprocess.run(
            [cc, "-std=c99", "-O2", "-Wall", "-Wextra", "-Werror", "-pedantic", str(c_src), "-o", str(c_exe)],
            env=compile_env,
            capture_output=True,
            text=True,
        )
        if r_cc.returncode != 0 or r_cc.stderr.strip() != "":
            raise RuntimeError(f"C99 compile failed (rc={r_cc.returncode}): {r_cc.stderr}")
        results["c99_compile_clean_zero_warnings"] = True

        # 2. C99 self-test under completely empty environment
        r_c_st = subprocess.run([str(c_exe), "--self-test"], env=empty_env, capture_output=True, text=True)
        if r_c_st.returncode != 0 or "ALL C99 SELF-TESTS PASSED" not in r_c_st.stdout:
            raise RuntimeError(f"C99 --self-test failed (rc={r_c_st.returncode}):\n{r_c_st.stdout}\n{r_c_st.stderr}")
        c_pass_lines = sum(1 for ln in r_c_st.stdout.splitlines() if ln.startswith("[PASS]"))
        if c_pass_lines < 41 or "23 negative mutation checks" not in r_c_st.stdout:
            raise RuntimeError(f"Unexpected C99 --self-test coverage: {c_pass_lines} PASS lines")
        results["c99_self_test_passed"] = True
        results["c99_self_test_assertions"] = c_pass_lines

        # 3. Python reference verifier self-test under completely empty environment
        r_py_st = subprocess.run([sys.executable, str(py_ver), "--self-test"], env=empty_env, capture_output=True, text=True)
        if r_py_st.returncode != 0 or "ALL SELF-TESTS PASSED" not in r_py_st.stdout:
            raise RuntimeError(f"Python --self-test failed (rc={r_py_st.returncode}):\n{r_py_st.stdout}\n{r_py_st.stderr}")
        py_pass_lines = sum(1 for ln in r_py_st.stdout.splitlines() if ln.startswith("[PASS]"))
        results["python_self_test_passed"] = True
        results["python_self_test_assertions"] = py_pass_lines

        # 4. Dual verification of all 37 witnesses + manifest cross-check
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest_paths = sorted(RELEASE_DIR / entry["path"] for entry in manifest["witnesses"])
        glob_paths = sorted((RELEASE_DIR / "witnesses").glob("r0*/*.json"))
        if manifest_paths != glob_paths or len(glob_paths) != 37:
            raise RuntimeError(
                f"Witness inventory mismatch: manifest={len(manifest_paths)}, glob={len(glob_paths)} (expected 37)"
            )

        dual_verified = 0
        for wf in glob_paths:
            rc_p = subprocess.run([str(c_exe), "--witness", str(wf)], env=empty_env, capture_output=True, text=True)
            rp_p = subprocess.run([sys.executable, str(py_ver), "--witness", str(wf)], env=empty_env, capture_output=True, text=True)
            if rc_p.returncode != 0:
                raise RuntimeError(f"C99 rejected valid witness {wf}: {rc_p.stdout} {rc_p.stderr}")
            if rp_p.returncode != 0:
                raise RuntimeError(f"Python rejected valid witness {wf}: {rp_p.stdout} {rp_p.stderr}")
            c_obj = json.loads(rc_p.stdout)
            p_obj = json.loads(rp_p.stdout)
            if c_obj.get("verified") is not True or p_obj.get("verified") is not True:
                raise RuntimeError(f"Unverified output for {wf}: c={c_obj}, py={p_obj}")
            sig_c = extract_digest_signature(c_obj)
            sig_p = extract_digest_signature(p_obj["details"])
            if sig_c != sig_p:
                raise RuntimeError(f"C99/Python digest mismatch on {wf}: c={sig_c} vs py={sig_p}")
            dual_verified += 1
        results["witnesses_dual_verified_bit_exact"] = dual_verified

        # 5. Live mutated-witness negative suite on BOTH C99 and Python CLIs
        muts = build_mutated_negative_cases(tmp_dir)
        mut_rejected = 0
        for name, mpath in muts:
            rc_m = subprocess.run([str(c_exe), "--witness", str(mpath)], env=empty_env, capture_output=True, text=True)
            rp_m = subprocess.run([sys.executable, str(py_ver), "--witness", str(mpath)], env=empty_env, capture_output=True, text=True)
            if rc_m.returncode == 0 or json.loads(rc_m.stdout).get("verified") is not False:
                raise RuntimeError(f"C99 FAILED to reject mutated witness {name}: {rc_m.stdout}")
            if rp_m.returncode == 0 or json.loads(rp_m.stdout).get("verified") is not False:
                raise RuntimeError(f"Python FAILED to reject mutated witness {name}: {rp_m.stdout}")
            mut_rejected += 1
        results["live_negative_mutations_dual_rejected"] = mut_rejected

    # 6. LaTeX syntax validation & paper-to-data consistency
    results["latex_validation"] = validate_latex_file(RELEASE_DIR / "eprint_paper_r04.tex")
    results["paper_data_consistency"] = verify_paper_consistency()

    # 7. Hygiene check inside r04/release
    oversize = [
        str(p.relative_to(RELEASE_DIR))
        for p in RELEASE_DIR.rglob("*")
        if p.is_file() and p.stat().st_size > 2 * 1024 * 1024
    ]
    if oversize:
        raise RuntimeError(f"Oversized files (>2 MiB) in release dir: {oversize}")
    results["files_gt_2MiB"] = []
    results["pdflatex_installed_on_host"] = shutil.which("pdflatex") is not None
    results["elapsed_sec"] = round(time.monotonic() - t0, 3)
    results["all_passed"] = True
    return results


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Standalone env -i verifier for PPL-157 Poseidon-64 r04 release.")
    parser.add_argument("--json", action="store_true", help="Emit structured JSON output only.")
    args = parser.parse_args(argv)

    try:
        res = run_all_checks()
    except Exception as exc:
        err_obj = {"all_passed": False, "error": str(exc)}
        if args.json:
            print(json.dumps(err_obj, indent=2))
        else:
            print(f"[FAIL] {exc}", file=sys.stderr)
        return 1

    if args.json:
        print(json.dumps(res, indent=2))
    else:
        print(f"[PASS] C99 compile (-std=c99 -Wall -Wextra -Werror -pedantic): zero warnings")
        print(f"[PASS] C99 --self-test (env={{}}): {res['c99_self_test_assertions']} assertions passed")
        print(f"[PASS] Python --self-test (env={{}}): {res['python_self_test_assertions']} assertions passed")
        print(f"[PASS] Dual-verified witnesses (C99 == Python bit-exact): {res['witnesses_dual_verified_bit_exact']}/37")
        print(f"[PASS] Live mutated negative witnesses rejected by BOTH C99 and Python: {res['live_negative_mutations_dual_rejected']}/14")
        lv = res["latex_validation"]
        print(
            f"[PASS] LaTeX static syntax/ref/cite/tabular check: {lv['lines']} lines, "
            f"{lv['labels_count']} labels, {lv['bibitems_count']} bibitems, pure ASCII"
        )
        print(f"[PASS] Paper .tex/.md numerical consistency vs bundled JSON data")
        print(f"[PASS] Hygiene: 0 files > 2 MiB (elapsed {res['elapsed_sec']}s)")
        print("ALL RELEASE VERIFICATION CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
