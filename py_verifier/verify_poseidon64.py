#!/usr/bin/env python3
"""Deterministic, zero-mock verifier for Poseidon-64 (Poseidon2 over Goldilocks, d=7).

Implements exact HorizenLabs Poseidon2-Goldilocks permutation (t=8 primary, t=12 for official KAT),
Grain LFSR round-constant generation matching poseidon2_rust_params.sage, Survey Sec 1.1 SHAKE128
parametrization, linear-layer weakness checks, and strict witness validation for:
  - compression_collision (256-bit ell=4 / 128-bit ell=2)
  - compression_preimage  (128-bit ell=2 / 256-bit ell=4)
  - sponge_collision      (rate r, capacity c, output ell)
  - sponge_preimage       (rate r, capacity c, output ell)
  - cico                  (k-element input/output constraints)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

try:
    from verifier.official_goldilocks_constants import (
        GOLDILOCKS_P,
        KAT12_INPUT,
        KAT12_OUTPUT,
        M4,
        MAT_DIAG8_M_1,
        MAT_DIAG12_M_1,
        OFFICIAL_RF,
        OFFICIAL_RP,
        POSEIDON2_D,
        RC8,
        RC12,
    )
except ImportError:
    from official_goldilocks_constants import (
        GOLDILOCKS_P,
        KAT12_INPUT,
        KAT12_OUTPUT,
        M4,
        MAT_DIAG8_M_1,
        MAT_DIAG12_M_1,
        OFFICIAL_RF,
        OFFICIAL_RP,
        POSEIDON2_D,
        RC8,
        RC12,
    )

P = GOLDILOCKS_P
D = POSEIDON2_D
# Precompute 7^{-1} mod (P - 1) for exact permutation inversion checks
D_INV = pow(D, -1, P - 1)


def is_valid_field_elem(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool) and 0 <= val < P


def validate_field_vec(vec: Any, expected_len: int, name: str) -> list[int]:
    if not isinstance(vec, (list, tuple)):
        raise ValueError(f"{name} must be a list/tuple, got {type(vec).__name__}")
    if len(vec) != expected_len:
        raise ValueError(f"{name} length mismatch: expected {expected_len}, got {len(vec)}")
    out: list[int] = []
    for idx, elem in enumerate(vec):
        if not is_valid_field_elem(elem):
            raise ValueError(
                f"{name}[{idx}]={elem!r} is not a valid Goldilocks field element in [0, {P})"
            )
        out.append(int(elem))
    return out


def is_prime_deterministic_64(n: int) -> bool:
    """Deterministic Miller-Rabin primality test valid for all n < 2^64."""
    if n < 2:
        return False
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for sp in small_primes:
        if n == sp:
            return True
        if n % sp == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def mat_mul_vec(mat: Sequence[Sequence[int]], vec: Sequence[int]) -> list[int]:
    t = len(mat)
    assert len(vec) == t
    return [sum(mat[i][j] * vec[j] for j in range(t)) % P for i in range(t)]


def mat_mul(a: Sequence[Sequence[int]], b: Sequence[Sequence[int]]) -> list[list[int]]:
    n = len(a)
    m = len(b[0])
    k = len(b)
    return [
        [sum(a[i][r] * b[r][j] for r in range(k)) % P for j in range(m)]
        for i in range(n)
    ]


def mat_rank_and_inv(mat: Sequence[Sequence[int]]) -> tuple[int, list[list[int]] | None]:
    """Compute rank over F_P and inverse if full rank."""
    n = len(mat)
    aug = [
        [mat[i][j] % P for j in range(n)] + [1 if i == j else 0 for j in range(n)]
        for i in range(n)
    ]
    rank = 0
    for col in range(n):
        pivot = None
        for r in range(rank, n):
            if aug[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        aug[rank], aug[pivot] = aug[pivot], aug[rank]
        inv_p = pow(aug[rank][col], P - 2, P)
        aug[rank] = [(v * inv_p) % P for v in aug[rank]]
        for r in range(n):
            if r != rank and aug[r][col] != 0:
                factor = aug[r][col]
                aug[r] = [(aug[r][c] - factor * aug[rank][c]) % P for c in range(2 * n)]
        rank += 1
    if rank < n:
        return rank, None
    return n, [row[n:] for row in aug]


def build_external_matrix(t: int) -> list[list[int]]:
    if t == 4:
        return [[M4[i][j] % P for j in range(4)] for i in range(4)]
    if t % 4 != 0 or t < 4:
        raise ValueError(f"Unsupported Poseidon2 Goldilocks state width t={t}")
    blocks = t // 4
    mat = [[0] * t for _ in range(t)]
    for bi in range(blocks):
        for bj in range(blocks):
            scale = 2 if bi == bj else 1
            for i in range(4):
                for j in range(4):
                    mat[4 * bi + i][4 * bj + j] = (scale * M4[i][j]) % P
    return mat


def build_internal_matrix(diag_m_1: Sequence[int]) -> list[list[int]]:
    t = len(diag_m_1)
    mat = [[1] * t for _ in range(t)]
    for i in range(t):
        mat[i][i] = (diag_m_1[i] + 1) % P
    return mat


def check_internal_matrix_security(diag_m_1: Sequence[int], t: int) -> tuple[bool, str]:
    """Reject singular or weak internal matrices with infinite subspace trails."""
    if len(diag_m_1) != t:
        return False, f"diag_m_1 length {len(diag_m_1)} != t={t}"
    for idx, v in enumerate(diag_m_1):
        if not is_valid_field_elem(v):
            return False, f"diag_m_1[{idx}]={v!r} out of field"
        if v == 0:
            return False, f"Weak internal matrix: diag_m_1[{idx}] == 0"

    # For M_I = diag(mu) + J, repeated entries in mu[1:] yield e_i - e_j in ker(e_0^T)
    # as an eigenvector of M_I, immediately producing an infinitely long invariant subspace trail.
    tail = list(diag_m_1[1:])
    if len(set(tail)) != len(tail):
        return False, "Weak internal matrix: duplicate entries in diag_m_1[1:] induce infinite invariant subspace trail"

    mat_i = build_internal_matrix(diag_m_1)
    rank, _ = mat_rank_and_inv(mat_i)
    if rank != t:
        return False, f"Weak internal matrix: singular (rank={rank} < {t})"

    # Check observability / Krylov full rank of rows [e_0^T, e_0^T M_I, ..., e_0^T M_I^{t-1}]
    # Full rank guarantees no non-trivial subspace stays in {x_0 = 0} forever under M_I.
    rows: list[list[int]] = []
    cur = [1] + [0] * (t - 1)
    for _ in range(t):
        rows.append(cur)
        # cur_next = cur @ M_I (M_I is symmetric!)
        s = sum(cur) % P
        cur = [(s + cur[j] * diag_m_1[j]) % P for j in range(t)]
    krylov_rank, _ = mat_rank_and_inv(rows)
    if krylov_rank != t:
        return False, f"Weak internal matrix: Krylov observability rank={krylov_rank} < {t}"

    # Also check M_I^r does not drop observability / create periodic subspace trails for small r <= 2t
    mat_pow = [row[:] for row in mat_i]
    for power in range(2, 2 * t + 1):
        mat_pow = mat_mul(mat_pow, mat_i)
        # If M_I^r is scalar on {x_0 = 0} or diagonal-like
        if all(mat_pow[0][j] == 0 for j in range(1, t)):
            return False, f"Weak internal matrix: M_I^{power} decouples lane 0 (periodic subspace trail)"

    return True, "ok"


def matmul_m4_inplace(state: list[int]) -> None:
    t4 = len(state) // 4
    for i in range(t4):
        s = 4 * i
        x0, x1, x2, x3 = state[s], state[s + 1], state[s + 2], state[s + 3]
        t0 = (x0 + x1) % P
        t1 = (x2 + x3) % P
        t2 = (2 * x1 + t1) % P
        t3 = (2 * x3 + t0) % P
        t4_v = (4 * t1 + t3) % P
        t5 = (4 * t0 + t2) % P
        t6 = (t3 + t5) % P
        t7 = (t2 + t4_v) % P
        state[s] = t6
        state[s + 1] = t5
        state[s + 2] = t7
        state[s + 3] = t4_v


def matmul_external_inplace(state: list[int]) -> None:
    t = len(state)
    matmul_m4_inplace(state)
    if t > 4:
        t4 = t // 4
        stored = [0, 0, 0, 0]
        for l in range(4):
            acc = state[l]
            for j in range(1, t4):
                acc += state[4 * j + l]
            stored[l] = acc % P
        for i in range(t):
            state[i] = (state[i] + stored[i & 3]) % P


def matmul_internal_inplace(state: list[int], diag_m_1: Sequence[int]) -> None:
    s = sum(state) % P
    for i in range(len(state)):
        state[i] = (state[i] * diag_m_1[i] + s) % P


def sbox_pow7(x: int) -> int:
    x2 = (x * x) % P
    x4 = (x2 * x2) % P
    return (x4 * x2 % P) * x % P


def generate_grain_lfsr_constants(
    t: int,
    r_f: int,
    r_p: int,
    field: int = 1,
    sbox: int = 0,
    n_bits: int = 64,
    prime: int = P,
) -> list[list[int]]:
    """Exact Python translation of HorizenLabs poseidon2_rust_params.sage Grain LFSR."""
    if r_f < 0 or r_f % 2 != 0:
        raise ValueError(f"r_f must be a non-negative even integer, got {r_f}")
    if r_p < 0:
        raise ValueError(f"r_p must be non-negative, got {r_p}")

    bits: list[int] = [
        int(b)
        for b in (
            bin(field)[2:].zfill(2)
            + bin(sbox)[2:].zfill(4)
            + bin(n_bits)[2:].zfill(12)
            + bin(t)[2:].zfill(12)
            + bin(r_f)[2:].zfill(10)
            + bin(r_p)[2:].zfill(10)
        )
    ] + [1] * 30
    assert len(bits) == 80

    def step() -> int:
        nb = bits[62] ^ bits[51] ^ bits[38] ^ bits[23] ^ bits[13] ^ bits[0]
        bits.pop(0)
        bits.append(nb)
        return nb

    for _ in range(160):
        step()

    def next_bit() -> int:
        nb = step()
        while nb == 0:
            step()
            nb = step()
        return step()

    def rand_elem() -> int:
        while True:
            val = 0
            for _ in range(n_bits):
                val = (val << 1) | next_bit()
            if val < prime:
                return val

    rf_half = r_f // 2
    rounds: list[list[int]] = []
    for _ in range(rf_half):
        rounds.append([rand_elem() for _ in range(t)])
    for _ in range(r_p):
        rounds.append([rand_elem()] + [0] * (t - 1))
    for _ in range(rf_half):
        rounds.append([rand_elem() for _ in range(t)])
    return rounds


def generate_shake128_constants(
    t: int,
    r_f: int,
    r_p: int,
    instance_idx: int = 0,
) -> list[list[int]]:
    """Official Survey Sec. 1.1 parametrized round constants via SHAKE128."""
    if r_f < 0 or r_f % 2 != 0 or r_p < 0:
        raise ValueError(f"Invalid rounds r_f={r_f}, r_p={r_p}")
    rf_half = r_f // 2
    rounds: list[list[int]] = []
    total_r = r_f + r_p
    for r in range(total_r):
        is_partial = rf_half <= r < rf_half + r_p
        row = []
        for k in range(t):
            if is_partial and k > 0:
                row.append(0)
            else:
                msg = f"Poseidon2|{P}|{t}|{r_f}|{r_p}|official|{D}|{instance_idx}|{r}|{k}".encode("ascii")
                digest = hashlib.shake_128(msg).digest(16)
                row.append(int.from_bytes(digest, "little") % P)
        rounds.append(row)
    return rounds


def slice_official_rc8(r_f: int, r_p: int) -> list[list[int]]:
    if r_f < 0 or r_f % 2 != 0 or r_f > OFFICIAL_RF:
        raise ValueError(f"official_slice requires even 0 <= r_f <= {OFFICIAL_RF}, got {r_f}")
    if r_p < 0 or r_p > OFFICIAL_RP:
        raise ValueError(f"official_slice requires 0 <= r_p <= {OFFICIAL_RP}, got {r_p}")
    rf_half = r_f // 2
    head = [list(RC8[i]) for i in range(rf_half)]
    mid = [list(RC8[4 + i]) for i in range(r_p)]
    tail = [list(RC8[4 + OFFICIAL_RP + (4 - rf_half) + i]) for i in range(rf_half)]
    return head + mid + tail


@dataclass(frozen=True)
class Poseidon2Instance:
    t: int
    r_f: int
    r_p: int
    diag_m_1: tuple[int, ...]
    round_constants: tuple[tuple[int, ...], ...]
    rc_mode: str = "grain_lfsr"

    @classmethod
    def official(
        cls,
        t: int = 8,
        r_f: int = OFFICIAL_RF,
        r_p: int = OFFICIAL_RP,
        rc_mode: str = "grain_lfsr",
        instance_idx: int = 0,
        custom_diag_m_1: Sequence[int] | None = None,
        require_official_matrix: bool = True,
    ) -> "Poseidon2Instance":
        if t not in (8, 12):
            raise ValueError(f"Only official Goldilocks t=8 or t=12 supported, got t={t}")
        if r_f < 0 or r_f % 2 != 0:
            raise ValueError(f"r_f must be a non-negative even integer, got {r_f}")
        if r_p < 0:
            raise ValueError(f"r_p must be non-negative, got {r_p}")

        official_diag = MAT_DIAG8_M_1 if t == 8 else MAT_DIAG12_M_1
        if custom_diag_m_1 is None:
            diag = tuple(official_diag)
        else:
            diag = tuple(validate_field_vec(custom_diag_m_1, t, "diag_m_1"))
            if require_official_matrix and diag != tuple(official_diag):
                raise ValueError("Non-official internal matrix diagonal rejected under require_official_matrix=True")

        ok_mat, reason = check_internal_matrix_security(diag, t)
        if not ok_mat:
            raise ValueError(f"Internal matrix check failed: {reason}")

        if rc_mode == "grain_lfsr":
            rc = generate_grain_lfsr_constants(t, r_f, r_p)
        elif rc_mode == "official_slice":
            if t != 8:
                raise ValueError("official_slice is only defined for t=8")
            rc = slice_official_rc8(r_f, r_p)
        elif rc_mode == "shake128":
            rc = generate_shake128_constants(t, r_f, r_p, instance_idx=instance_idx)
        else:
            raise ValueError(f"Unknown rc_mode={rc_mode!r}")

        return cls(
            t=t,
            r_f=r_f,
            r_p=r_p,
            diag_m_1=diag,
            round_constants=tuple(tuple(row) for row in rc),
            rc_mode=rc_mode,
        )

    def permutation(self, inp: Sequence[int]) -> list[int]:
        state = validate_field_vec(inp, self.t, "input")
        rf_half = self.r_f // 2
        matmul_external_inplace(state)
        r = 0
        for _ in range(rf_half):
            rc = self.round_constants[r]
            for i in range(self.t):
                state[i] = sbox_pow7((state[i] + rc[i]) % P)
            matmul_external_inplace(state)
            r += 1
        for _ in range(self.r_p):
            state[0] = sbox_pow7((state[0] + self.round_constants[r][0]) % P)
            matmul_internal_inplace(state, self.diag_m_1)
            r += 1
        for _ in range(rf_half):
            rc = self.round_constants[r]
            for i in range(self.t):
                state[i] = sbox_pow7((state[i] + rc[i]) % P)
            matmul_external_inplace(state)
            r += 1
        return state

    def permutation_inverse(self, out: Sequence[int]) -> list[int]:
        state = validate_field_vec(out, self.t, "output")
        rf_half = self.r_f // 2
        _, me_inv = mat_rank_and_inv(build_external_matrix(self.t))
        _, mi_inv = mat_rank_and_inv(build_internal_matrix(self.diag_m_1))
        assert me_inv is not None and mi_inv is not None

        r = self.r_f + self.r_p - 1
        for _ in range(rf_half):
            state = mat_mul_vec(me_inv, state)
            rc = self.round_constants[r]
            state = [(pow(state[i], D_INV, P) - rc[i]) % P for i in range(self.t)]
            r -= 1
        for _ in range(self.r_p):
            state = mat_mul_vec(mi_inv, state)
            state[0] = (pow(state[0], D_INV, P) - self.round_constants[r][0]) % P
            r -= 1
        for _ in range(rf_half):
            state = mat_mul_vec(me_inv, state)
            rc = self.round_constants[r]
            state = [(pow(state[i], D_INV, P) - rc[i]) % P for i in range(self.t)]
            r -= 1
        state = mat_mul_vec(me_inv, state)
        return state

    def compression_hash(self, inp: Sequence[int], output_len: int = 4) -> list[int]:
        if not (1 <= output_len <= self.t):
            raise ValueError(f"output_len must be in [1, {self.t}], got {output_len}")
        x = validate_field_vec(inp, self.t, "input")
        y = self.permutation(x)
        return [(y[i] + x[i]) % P for i in range(output_len)]

    def sponge_hash_single_block(
        self,
        msg: Sequence[int],
        iv: Sequence[int],
        output_len: int = 4,
    ) -> list[int]:
        if len(msg) + len(iv) != self.t:
            raise ValueError(f"len(msg)+len(iv) must equal t={self.t}")
        if not (1 <= output_len <= len(msg)):
            raise ValueError(f"output_len must be in [1, rate={len(msg)}], got {output_len}")
        m = validate_field_vec(msg, len(msg), "msg")
        c = validate_field_vec(iv, len(iv), "iv")
        y = self.permutation(m + c)
        return y[:output_len]

    def sponge_hash_blocks(
        self,
        blocks: Sequence[Sequence[int]],
        iv: Sequence[int],
        output_len: int = 4,
    ) -> list[int]:
        if not isinstance(blocks, (list, tuple)) or len(blocks) == 0:
            raise ValueError("blocks must be a non-empty list/tuple of rate-sized blocks")
        if not isinstance(iv, (list, tuple)):
            raise ValueError(f"iv must be a list/tuple, got {type(iv).__name__}")
        rate = self.t - len(iv)
        if rate < 1 or len(iv) < 1:
            raise ValueError(
                f"rate = t - len(iv) and len(iv) must both be >= 1, got t={self.t}, len(iv)={len(iv)}"
            )
        if not (1 <= output_len <= rate):
            raise ValueError(f"output_len must be in [1, rate={rate}], got {output_len}")
        c = validate_field_vec(iv, len(iv), "iv")
        state = [0] * rate + c
        for idx, blk in enumerate(blocks):
            m = validate_field_vec(blk, rate, f"blocks[{idx}]")
            for i in range(rate):
                state[i] = (state[i] + m[i]) % P
            state = self.permutation(state)
        return state[:output_len]


def verify_witness(witness: dict[str, Any]) -> tuple[bool, dict[str, Any]]:
    """Deterministically verify a JSON attack witness for Poseidon-64."""
    try:
        kind = witness["kind"]
        t = int(witness.get("t", 8))
        r_f = int(witness["r_f"])
        r_p = int(witness["r_p"])
        rc_mode = str(witness.get("rc_mode", "grain_lfsr"))
        instance_idx = int(witness.get("instance_idx", 0))
        custom_diag = witness.get("diag_m_1")
        require_official = bool(witness.get("require_official_matrix", True))

        inst = Poseidon2Instance.official(
            t=t,
            r_f=r_f,
            r_p=r_p,
            rc_mode=rc_mode,
            instance_idx=instance_idx,
            custom_diag_m_1=custom_diag,
            require_official_matrix=require_official,
        )

        if kind == "compression_collision":
            ell = int(witness.get("output_len", 4))
            x1 = validate_field_vec(witness["x1"], t, "x1")
            x2 = validate_field_vec(witness["x2"], t, "x2")
            if x1 == x2:
                return False, {"error": "Trivial collision rejected: x1 == x2"}
            h1 = inst.compression_hash(x1, output_len=ell)
            h2 = inst.compression_hash(x2, output_len=ell)
            if h1 != h2:
                return False, {"error": "Hash mismatch", "h1": h1, "h2": h2}
            return True, {"kind": kind, "t": t, "r_f": r_f, "r_p": r_p, "output_len": ell, "digest": h1}

        if kind == "compression_preimage":
            ell = int(witness.get("output_len", 2))
            x = validate_field_vec(witness["x"], t, "x")
            target = validate_field_vec(witness["target"], ell, "target")
            h = inst.compression_hash(x, output_len=ell)
            if h != target:
                return False, {"error": "Preimage mismatch", "computed": h, "target": target}
            return True, {"kind": kind, "t": t, "r_f": r_f, "r_p": r_p, "output_len": ell, "digest": h}

        if kind == "sponge_collision":
            rate = int(witness.get("rate", 4))
            ell = int(witness.get("output_len", 4))
            iv = validate_field_vec(witness["iv"], t - rate, "iv")
            m1 = validate_field_vec(witness["m1"], rate, "m1")
            m2 = validate_field_vec(witness["m2"], rate, "m2")
            if m1 == m2:
                return False, {"error": "Trivial sponge collision rejected: m1 == m2"}
            h1 = inst.sponge_hash_single_block(m1, iv, output_len=ell)
            h2 = inst.sponge_hash_single_block(m2, iv, output_len=ell)
            if h1 != h2:
                return False, {"error": "Sponge collision mismatch", "h1": h1, "h2": h2}
            return True, {"kind": kind, "t": t, "r_f": r_f, "r_p": r_p, "output_len": ell, "digest": h1}

        if kind == "sponge_preimage":
            rate = int(witness.get("rate", 4))
            ell = int(witness.get("output_len", 2))
            iv = validate_field_vec(witness["iv"], t - rate, "iv")
            m = validate_field_vec(witness["m"], rate, "m")
            target = validate_field_vec(witness["target"], ell, "target")
            h = inst.sponge_hash_single_block(m, iv, output_len=ell)
            if h != target:
                return False, {"error": "Sponge preimage mismatch", "computed": h, "target": target}
            return True, {"kind": kind, "t": t, "r_f": r_f, "r_p": r_p, "output_len": ell, "digest": h}

        if kind == "sponge_multiblock_collision":
            rate = int(witness.get("rate", 4))
            ell = int(witness.get("output_len", 4))
            if not (1 <= rate < t):
                return False, {"error": f"Invalid sponge rate={rate} for t={t}"}
            iv = validate_field_vec(witness["iv"], t - rate, "iv")
            raw_b1 = witness["blocks1"]
            raw_b2 = witness["blocks2"]
            if not isinstance(raw_b1, (list, tuple)) or len(raw_b1) == 0:
                return False, {"error": "blocks1 must be a non-empty list of blocks"}
            if not isinstance(raw_b2, (list, tuple)) or len(raw_b2) == 0:
                return False, {"error": "blocks2 must be a non-empty list of blocks"}
            b1 = [validate_field_vec(blk, rate, f"blocks1[{idx}]") for idx, blk in enumerate(raw_b1)]
            b2 = [validate_field_vec(blk, rate, f"blocks2[{idx}]") for idx, blk in enumerate(raw_b2)]
            if b1 == b2:
                return False, {"error": "Trivial sponge multiblock collision rejected: blocks1 == blocks2"}
            h1 = inst.sponge_hash_blocks(b1, iv, output_len=ell)
            h2 = inst.sponge_hash_blocks(b2, iv, output_len=ell)
            if h1 != h2:
                return False, {"error": "Sponge multiblock collision mismatch", "h1": h1, "h2": h2}
            return True, {
                "kind": kind,
                "t": t,
                "r_f": r_f,
                "r_p": r_p,
                "rate": rate,
                "num_blocks": [len(b1), len(b2)],
                "output_len": ell,
                "digest": h1,
            }

        if kind == "sponge_multiblock_preimage":
            rate = int(witness.get("rate", 4))
            ell = int(witness.get("output_len", 4))
            if not (1 <= rate < t):
                return False, {"error": f"Invalid sponge rate={rate} for t={t}"}
            iv = validate_field_vec(witness["iv"], t - rate, "iv")
            raw_b = witness["blocks"]
            if not isinstance(raw_b, (list, tuple)) or len(raw_b) == 0:
                return False, {"error": "blocks must be a non-empty list of blocks"}
            blks = [validate_field_vec(blk, rate, f"blocks[{idx}]") for idx, blk in enumerate(raw_b)]
            target = validate_field_vec(witness["target"], ell, "target")
            h = inst.sponge_hash_blocks(blks, iv, output_len=ell)
            if h != target:
                return False, {"error": "Sponge multiblock preimage mismatch", "computed": h, "target": target}
            return True, {
                "kind": kind,
                "t": t,
                "r_f": r_f,
                "r_p": r_p,
                "rate": rate,
                "num_blocks": len(blks),
                "output_len": ell,
                "digest": h,
            }

        if kind == "cico":
            k = int(witness["k"])
            if not (1 <= k < t):
                return False, {"error": f"Invalid CICO k={k} for t={t}"}
            x = validate_field_vec(witness["x"], t, "x")
            in_target = validate_field_vec(witness.get("in_target", [0] * k), k, "in_target")
            out_target = validate_field_vec(witness.get("out_target", [0] * k), k, "out_target")
            io_layout = str(witness.get("io_layout", "suffix"))
            y = inst.permutation(x)
            if io_layout == "suffix":
                ok_in = x[t - k :] == in_target
                ok_out = y[t - k :] == out_target
            elif io_layout == "prefix":
                ok_in = x[:k] == in_target
                ok_out = y[:k] == out_target
            elif io_layout == "sponge":
                ok_in = x[t - k :] == in_target
                ok_out = y[:k] == out_target
            else:
                return False, {"error": f"Unknown io_layout={io_layout!r}"}
            if not (ok_in and ok_out):
                return False, {"error": "CICO constraint failed", "x": x, "y": y}
            return True, {"kind": kind, "t": t, "r_f": r_f, "r_p": r_p, "k": k, "io_layout": io_layout}

        if kind == "compression_linear_projection":
            ell = int(witness.get("output_len", 4))
            eta_rows = witness["eta"]
            if not isinstance(eta_rows, list) or not eta_rows:
                return False, {"error": "eta must be a non-empty list of weight vectors"}
            m = len(eta_rows)
            if m > ell:
                return False, {"error": f"Too many linear projections m={m} > output_len={ell}"}
            validated_eta = [validate_field_vec(row, ell, f"eta[{idx}]") for idx, row in enumerate(eta_rows)]
            # Verify eta rows are linearly independent mod P (reject degenerate/zero projections!)
            # Compute row-rank mod P
            mat = [r[:] for r in validated_eta]
            rank = 0
            for col in range(ell):
                piv = None
                for r in range(rank, m):
                    if mat[r][col] != 0:
                        piv = r
                        break
                if piv is None:
                    continue
                mat[rank], mat[piv] = mat[piv], mat[rank]
                inv_p = pow(mat[rank][col], P - 2, P)
                mat[rank] = [(v * inv_p) % P for v in mat[rank]]
                for r in range(rank + 1, m):
                    if mat[r][col] != 0:
                        f = mat[r][col]
                        mat[r] = [(mat[r][c] - f * mat[rank][c]) % P for c in range(ell)]
                rank += 1
            if rank != m:
                return False, {"error": f"Degenerate/linearly dependent eta rejected (rank={rank} < m={m})"}

            target = validate_field_vec(witness["target"], m, "target")
            x1 = validate_field_vec(witness["x1"], t, "x1")
            x2 = validate_field_vec(witness["x2"], t, "x2")
            if x1 == x2:
                return False, {"error": "Trivial pair rejected: x1 == x2"}
            h1 = inst.compression_hash(x1, output_len=ell)
            h2 = inst.compression_hash(x2, output_len=ell)
            p1 = [sum(validated_eta[k][j] * h1[j] for j in range(ell)) % P for k in range(m)]
            p2 = [sum(validated_eta[k][j] * h2[j] for j in range(ell)) % P for k in range(m)]
            if p1 != target or p2 != target:
                return False, {"error": "Linear projection mismatch", "p1": p1, "p2": p2, "target": target}
            return True, {
                "kind": kind,
                "t": t,
                "r_f": r_f,
                "r_p": r_p,
                "output_len": ell,
                "num_projections": m,
                "projection_bits": 64 * m,
                "h1": h1,
                "h2": h2,
            }

        if kind == "sponge_linear_projection":
            rate = int(witness.get("rate", 4))
            ell = int(witness.get("output_len", 4))
            iv = validate_field_vec(witness["iv"], t - rate, "iv")
            eta_rows = witness["eta"]
            if not isinstance(eta_rows, list) or not eta_rows:
                return False, {"error": "eta must be a non-empty list of weight vectors"}
            m = len(eta_rows)
            if m > ell:
                return False, {"error": f"Too many linear projections m={m} > output_len={ell}"}
            validated_eta = [validate_field_vec(row, ell, f"eta[{idx}]") for idx, row in enumerate(eta_rows)]
            # Check full row rank mod P
            mat = [r[:] for r in validated_eta]
            rank = 0
            for col in range(ell):
                piv = None
                for r in range(rank, m):
                    if mat[r][col] != 0:
                        piv = r
                        break
                if piv is None:
                    continue
                mat[rank], mat[piv] = mat[piv], mat[rank]
                inv_p = pow(mat[rank][col], P - 2, P)
                mat[rank] = [(v * inv_p) % P for v in mat[rank]]
                for r in range(rank + 1, m):
                    if mat[r][col] != 0:
                        f = mat[r][col]
                        mat[r] = [(mat[r][c] - f * mat[rank][c]) % P for c in range(ell)]
                rank += 1
            if rank != m:
                return False, {"error": f"Degenerate/linearly dependent eta rejected (rank={rank} < m={m})"}

            target = validate_field_vec(witness["target"], m, "target")
            m1 = validate_field_vec(witness["m1"], rate, "m1")
            m2 = validate_field_vec(witness["m2"], rate, "m2")
            if m1 == m2:
                return False, {"error": "Trivial sponge pair rejected: m1 == m2"}
            h1 = inst.sponge_hash_single_block(m1, iv, output_len=ell)
            h2 = inst.sponge_hash_single_block(m2, iv, output_len=ell)
            p1 = [sum(validated_eta[k][j] * h1[j] for j in range(ell)) % P for k in range(m)]
            p2 = [sum(validated_eta[k][j] * h2[j] for j in range(ell)) % P for k in range(m)]
            if p1 != target or p2 != target:
                return False, {"error": "Sponge linear projection mismatch", "p1": p1, "p2": p2, "target": target}
            return True, {
                "kind": kind,
                "t": t,
                "r_f": r_f,
                "r_p": r_p,
                "rate": rate,
                "output_len": ell,
                "num_projections": m,
                "projection_bits": 64 * m,
                "h1": h1,
                "h2": h2,
            }

        return False, {"error": f"Unknown witness kind={kind!r}"}
    except Exception as exc:
        return False, {"error": str(exc)}


def run_self_test() -> int:
    failures: list[str] = []

    def check(cond: bool, msg: str) -> None:
        if not cond:
            failures.append(msg)
            print(f"[FAIL] {msg}")
        else:
            print(f"[PASS] {msg}")

    # 1. Field & S-box sanity
    check(P == 0xFFFFFFFF00000001 and is_prime_deterministic_64(P), "Goldilocks p = 2^64 - 2^32 + 1 is prime")
    check(math.gcd(D, P - 1) == 1 and (P - 1) % 3 == 0 and (P - 1) % 5 == 0, "d=7 is minimal invertible odd power map over F_p")
    check((D * D_INV) % (P - 1) == 1, "d_inv exact modular inverse mod (p-1)")

    # 2. Grain LFSR bit-exact match with HorizenLabs RC8 and RC12
    rc8_gen = generate_grain_lfsr_constants(8, OFFICIAL_RF, OFFICIAL_RP)
    check(rc8_gen == [list(r) for r in RC8], "Grain LFSR matches HorizenLabs official RC8 (30x8) bit-for-bit")
    rc12_gen = generate_grain_lfsr_constants(12, OFFICIAL_RF, OFFICIAL_RP)
    check(rc12_gen == [list(r) for r in RC12], "Grain LFSR matches HorizenLabs official RC12 (30x12) bit-for-bit")

    # 3. Official HorizenLabs KAT vector for POSEIDON2_GOLDILOCKS_12_PARAMS
    inst12 = Poseidon2Instance.official(t=12, r_f=8, r_p=22, rc_mode="grain_lfsr")
    kat_actual = inst12.permutation(KAT12_INPUT)
    check(tuple(kat_actual) == KAT12_OUTPUT, "Official HorizenLabs POSEIDON2_GOLDILOCKS_12 KAT matches bit-for-bit")

    # 4. Fast external/internal linear layers match explicit matrix definitions + exact invertibility
    inst8 = Poseidon2Instance.official(t=8, r_f=8, r_p=22, rc_mode="grain_lfsr")
    me8 = build_external_matrix(8)
    mi8 = build_internal_matrix(MAT_DIAG8_M_1)
    test_vec = [1234567890123456789 % P, 42, 0, P - 1, 1 << 32, 0xDEADBEEFCAFEBABE % P, 7, 9999999999]
    s_ext = test_vec[:]
    matmul_external_inplace(s_ext)
    check(s_ext == mat_mul_vec(me8, test_vec), "Fast matmul_external matches explicit tensor matrix (I+J) x M4")
    s_int = test_vec[:]
    matmul_internal_inplace(s_int, MAT_DIAG8_M_1)
    check(s_int == mat_mul_vec(mi8, test_vec), "Fast matmul_internal matches explicit diag(mu) + J")
    y8 = inst8.permutation(test_vec)
    check(inst8.permutation_inverse(y8) == test_vec, "Poseidon2-64 (t=8, RF=8, RP=22) exact permutation inversion P^{-1}(P(x)) == x")

    # 5. Positive witness test on tiny reduced-round instance (RF=2, RP=0)
    inst_tiny = Poseidon2Instance.official(t=8, r_f=2, r_p=0, rc_mode="grain_lfsr")
    sample_x = [1, 2, 3, 4, 5, 6, 7, 8]
    sample_h = inst_tiny.compression_hash(sample_x, output_len=2)
    ok_pos, info_pos = verify_witness({
        "kind": "compression_preimage",
        "t": 8,
        "r_f": 2,
        "r_p": 0,
        "rc_mode": "grain_lfsr",
        "output_len": 2,
        "x": sample_x,
        "target": sample_h,
    })
    check(ok_pos, f"Positive compression_preimage witness accepted ({info_pos})")

    # 5b. Multi-block sponge consistency & positive 2-block preimage check
    sp_iv = [0, 0, 0, 0]
    sp_m1 = [1, 2, 3, 4]
    sp_m2 = [5, 6, 7, 8]
    check(
        inst_tiny.sponge_hash_blocks([sp_m1], sp_iv, output_len=4)
        == inst_tiny.sponge_hash_single_block(sp_m1, sp_iv, output_len=4),
        "Single-block sponge_hash_blocks matches sponge_hash_single_block",
    )
    sp_h2 = inst_tiny.sponge_hash_blocks([sp_m1, sp_m2], sp_iv, output_len=4)
    ok_sp2, info_sp2 = verify_witness({
        "kind": "sponge_multiblock_preimage", "t": 8, "r_f": 2, "r_p": 0, "rate": 4, "output_len": 4,
        "iv": sp_iv, "blocks": [sp_m1, sp_m2], "target": sp_h2,
    })
    check(ok_sp2, f"Positive 2-block sponge_multiblock_preimage witness accepted ({info_sp2})")

    # 6. Negative mutation tests (MUST ALL BE REJECTED!)
    # N1: Identical inputs collision (x1 == x2)
    ok, _ = verify_witness({
        "kind": "compression_collision", "t": 8, "r_f": 2, "r_p": 0, "output_len": 4,
        "x1": sample_x, "x2": sample_x[:],
    })
    check(not ok, "Negative N1: Identical input compression_collision rejected")

    # N2: Out-of-range field element (x_i = P) and negative element (-1) and bool
    bad_x = sample_x[:]
    bad_x[0] = P
    ok, _ = verify_witness({
        "kind": "compression_preimage", "t": 8, "r_f": 2, "r_p": 0, "output_len": 2,
        "x": bad_x, "target": sample_h,
    })
    check(not ok, "Negative N2a: Out-of-range x[0]=P rejected")

    bad_x2 = sample_x[:]
    bad_x2[3] = -1
    ok, _ = verify_witness({
        "kind": "compression_preimage", "t": 8, "r_f": 2, "r_p": 0, "output_len": 2,
        "x": bad_x2, "target": sample_h,
    })
    check(not ok, "Negative N2b: Negative field element rejected")

    bad_x3 = [True] + sample_x[1:]
    ok, _ = verify_witness({
        "kind": "compression_preimage", "t": 8, "r_f": 2, "r_p": 0, "output_len": 2,
        "x": bad_x3, "target": sample_h,
    })
    check(not ok, "Negative N2c: Boolean field element rejected")

    # N3: Weak internal matrix (duplicate diagonal entries mu[1]==mu[2] -> infinite subspace trail)
    weak_diag = list(MAT_DIAG8_M_1)
    weak_diag[2] = weak_diag[1]
    ok, _ = verify_witness({
        "kind": "compression_preimage", "t": 8, "r_f": 2, "r_p": 2, "output_len": 2,
        "x": sample_x, "target": sample_h,
        "diag_m_1": weak_diag, "require_official_matrix": False,
    })
    check(not ok, "Negative N3a: Weak internal matrix with duplicate mu[1]==mu[2] rejected")

    # N3b: Non-official matrix rejected when require_official_matrix=True
    custom_diag = list(MAT_DIAG8_M_1)
    custom_diag[0] = (custom_diag[0] + 1) % P
    ok, _ = verify_witness({
        "kind": "compression_preimage", "t": 8, "r_f": 2, "r_p": 2, "output_len": 2,
        "x": sample_x, "target": sample_h,
        "diag_m_1": custom_diag, "require_official_matrix": True,
    })
    check(not ok, "Negative N3b: Non-official internal matrix rejected under official mode")

    # N4: Tampered output (1-bit flip)
    bad_h = [sample_h[0] ^ 1, sample_h[1]]
    ok, _ = verify_witness({
        "kind": "compression_preimage", "t": 8, "r_f": 2, "r_p": 0, "output_len": 2,
        "x": sample_x, "target": bad_h,
    })
    check(not ok, "Negative N4: 1-bit flipped target digest rejected")

    # N5: Odd R_F rejected
    ok, _ = verify_witness({
        "kind": "compression_preimage", "t": 8, "r_f": 3, "r_p": 0, "output_len": 2,
        "x": sample_x, "target": sample_h,
    })
    check(not ok, "Negative N5: Odd r_f rejected")

    # N6: Sponge trivial collision rejected
    ok, _ = verify_witness({
        "kind": "sponge_collision", "t": 8, "r_f": 2, "r_p": 0, "rate": 4, "output_len": 4,
        "iv": [0, 0, 0, 0], "m1": [1, 2, 3, 4], "m2": [1, 2, 3, 4],
    })
    check(not ok, "Negative N6: Identical sponge_collision rejected")

    # N7: Wrong vector length rejected
    ok, _ = verify_witness({
        "kind": "compression_preimage", "t": 8, "r_f": 2, "r_p": 0, "output_len": 2,
        "x": sample_x[:7], "target": sample_h,
    })
    check(not ok, "Negative N7: Truncated input vector rejected")

    # N8: Weak zero diagonal entry rejected
    zero_diag = list(MAT_DIAG8_M_1)
    zero_diag[4] = 0
    ok_mat, _ = check_internal_matrix_security(zero_diag, 8)
    check(not ok_mat, "Negative N8: Zero diagonal entry weak internal matrix rejected")

    # N9: Linearly dependent / zero eta rejected in compression_linear_projection
    ok, _ = verify_witness({
        "kind": "compression_linear_projection", "t": 8, "r_f": 2, "r_p": 0, "output_len": 4,
        "eta": [[0, 0, 0, 0]], "target": [0], "x1": sample_x, "x2": [8, 7, 6, 5, 4, 3, 2, 1],
    })
    check(not ok, "Negative N9a: Zero projection eta rejected")

    ok, _ = verify_witness({
        "kind": "compression_linear_projection", "t": 8, "r_f": 2, "r_p": 0, "output_len": 4,
        "eta": [[1, 2, 3, 4], [2, 4, 6, 8]], "target": [0, 0], "x1": sample_x, "x2": [8, 7, 6, 5, 4, 3, 2, 1],
    })
    check(not ok, "Negative N9b: Linearly dependent eta rows rejected")

    # N10: Sponge linear projection trivial pair & dependent eta rejected
    ok, _ = verify_witness({
        "kind": "sponge_linear_projection", "t": 8, "r_f": 2, "r_p": 0, "rate": 4, "output_len": 4,
        "iv": [0, 0, 0, 0], "eta": [[1, 0, 0, 0]], "target": [0], "m1": [1, 2, 3, 4], "m2": [1, 2, 3, 4],
    })
    check(not ok, "Negative N10a: Trivial sponge_linear_projection m1==m2 rejected")

    ok, _ = verify_witness({
        "kind": "sponge_linear_projection", "t": 8, "r_f": 2, "r_p": 0, "rate": 4, "output_len": 4,
        "iv": [0, 0, 0, 0], "eta": [[1, 2, 3, 4], [3, 6, 9, 12]], "target": [0, 0], "m1": [1, 2, 3, 4], "m2": [5, 6, 7, 8],
    })
    check(not ok, "Negative N10b: Dependent sponge_linear_projection eta rejected")

    # N11: Multi-block sponge negative mutation tests
    ok, _ = verify_witness({
        "kind": "sponge_multiblock_collision", "t": 8, "r_f": 2, "r_p": 0, "rate": 4, "output_len": 4,
        "iv": sp_iv, "blocks1": [sp_m1, sp_m2], "blocks2": [sp_m1, sp_m2],
    })
    check(not ok, "Negative N11a: Identical sponge_multiblock_collision blocks1==blocks2 rejected")

    bad_sp_h2 = [sp_h2[0] ^ 1, sp_h2[1], sp_h2[2], sp_h2[3]]
    ok, _ = verify_witness({
        "kind": "sponge_multiblock_preimage", "t": 8, "r_f": 2, "r_p": 0, "rate": 4, "output_len": 4,
        "iv": sp_iv, "blocks": [sp_m1, sp_m2], "target": bad_sp_h2,
    })
    check(not ok, "Negative N11b: 1-bit flipped sponge_multiblock_preimage target rejected")

    ok, _ = verify_witness({
        "kind": "sponge_multiblock_preimage", "t": 8, "r_f": 2, "r_p": 0, "rate": 4, "output_len": 4,
        "iv": sp_iv, "blocks": [], "target": sp_h2,
    })
    check(not ok, "Negative N11c: Empty blocks list in sponge_multiblock_preimage rejected")

    if failures:
        print(f"\nSELF-TEST FAILED ({len(failures)} failures)")
        return 1
    print("\nALL SELF-TESTS PASSED (zero mock, official KAT + Grain LFSR + 18 negative mutation checks)")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Deterministic verifier for Poseidon-64 (Poseidon2-Goldilocks).")
    parser.add_argument("--self-test", action="store_true", help="Run full positive and negative verification suite.")
    parser.add_argument("--witness", type=Path, default=None, help="Path to JSON witness file to verify.")
    args = parser.parse_args(argv)

    if args.self_test:
        return run_self_test()
    if args.witness is not None:
        data = json.loads(args.witness.read_text(encoding="utf-8"))
        ok, info = verify_witness(data)
        print(json.dumps({"verified": ok, "details": info}, indent=2))
        return 0 if ok else 1

    parser.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
