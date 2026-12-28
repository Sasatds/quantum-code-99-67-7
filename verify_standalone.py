#!/usr/bin/env python3
r"""
Standalone exact verifier for the pure binary stabilizer code [[99, 67, 7]]_2.
Pure Python 3 (standard library only). Zero external dependencies.

Proves from first principles:
  1. Pairwise symplectic commutation of all r = 32 generators over F_2.
  2. Exact F_2 rank r = 32 => k = n - r = 67 logical qubits.
  3. Exact Meet-in-the-Middle (MITM) distance >= 7 and purity:
     Enumerates all 4,278,880 Pauli operators of weight <= 3 and verifies that
     all 4,278,880 syndromes are pairwise distinct (0 collisions). Since every
     Pauli of weight <= 6 factors as P = A * B with wt(A), wt(B) <= 3, zero
     collisions implies no non-identity Pauli of weight <= 6 commutes with all
     stabilizer generators => pure code with d >= 7.
  4. Exact weight-7 logical witness P_7 in N(S) \ S => d <= 7, hence d = 7 exact.

Usage:
  python3 verify_standalone.py cand_n99_k67_d7.txt
"""
import hashlib
import math
import sys
import time

DEFAULT_WITNESS = "IXIIIIIZIIIIIIIIIIIIIIIIIIIIIIIIIIIZIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIZIIIIIIIIIIIIIIIIYYIIIIIIIIIXIIII"


def load_generators(path):
    with open(path, "rb") as f:
        raw = f.read()
    sha256 = hashlib.sha256(raw).hexdigest()
    gens = []
    n = None
    for lineno, line in enumerate(raw.decode("utf-8").splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if "|" not in s:
            raise ValueError(f"Line {lineno}: expected 'X_bits|Z_bits'")
        xs, zs = s.split("|", 1)
        xs, zs = xs.strip(), zs.strip()
        if len(xs) != len(zs):
            raise ValueError(f"Line {lineno}: X and Z lengths differ")
        if n is None:
            n = len(xs)
        elif len(xs) != n:
            raise ValueError(f"Line {lineno}: inconsistent length {len(xs)} != {n}")
        if any(c not in "01" for c in xs) or any(c not in "01" for c in zs):
            raise ValueError(f"Line {lineno}: non-binary character")
        x = sum((1 << i) for i, c in enumerate(xs) if c == "1")
        z = sum((1 << i) for i, c in enumerate(zs) if c == "1")
        gens.append((x, z))
    if n is None or not gens:
        raise ValueError("No stabilizer generators found")
    return n, gens, sha256


def symplectic(a, b):
    return ((a[0] & b[1]).bit_count() + (a[1] & b[0]).bit_count()) & 1


def f2_basis(vecs):
    basis = {}
    for v in vecs:
        while v:
            p = v.bit_length() - 1
            if p in basis:
                v ^= basis[p]
            else:
                basis[p] = v
                break
    return basis


def in_span(basis, v):
    while v:
        p = v.bit_length() - 1
        if p not in basis:
            return False
        v ^= basis[p]
    return True


def parse_pauli_string(s, n):
    if len(s) != n:
        raise ValueError(f"Witness length {len(s)} != {n}")
    x = z = 0
    for i, c in enumerate(s):
        if c == "X":
            x |= 1 << i
        elif c == "Z":
            z |= 1 << i
        elif c == "Y":
            x |= 1 << i
            z |= 1 << i
        elif c != "I":
            raise ValueError(f"Invalid Pauli symbol: {c}")
    return x, z


def verify_mitm_pure_d7(n, gens):
    r = len(gens)
    # Precompute 3 single-qubit Pauli syndromes per qubit (X, Z, Y) as r-bit ints
    # For a single-qubit X_q: symplectic(X_q, g_j) = bit q of g_j.z
    # For a single-qubit Z_q: symplectic(Z_q, g_j) = bit q of g_j.x
    # For a single-qubit Y_q: symplectic(Y_q, g_j) = (bit q of g_j.x) ^ (bit q of g_j.z)
    p1 = []
    for q in range(n):
        sx = sz = 0
        bit = 1 << q
        for j, (gx, gz) in enumerate(gens):
            if gz & bit:
                sx |= 1 << j
            if gx & bit:
                sz |= 1 << j
        p1.append((sx, sz, sx ^ sz))

    expected = sum(math.comb(n, w) * (3 ** w) for w in range(4))
    seen = {0}
    count = 1  # weight 0 (identity)

    # Weight 1
    for i in range(n):
        for s in p1[i]:
            seen.add(s)
        count += 3

    # Weight 2
    for i in range(n):
        pi = p1[i]
        for j in range(i + 1, n):
            pj = p1[j]
            for si in pi:
                for sj in pj:
                    seen.add(si ^ sj)
            count += 9

    # Weight 3
    for i in range(n):
        pi = p1[i]
        for j in range(i + 1, n):
            pj = p1[j]
            pij = [si ^ sj for si in pi for sj in pj]
            for k in range(j + 1, n):
                pk0, pk1, pk2 = p1[k]
                for sij in pij:
                    seen.add(sij ^ pk0)
                    seen.add(sij ^ pk1)
                    seen.add(sij ^ pk2)
                count += 27

    assert count == expected, f"Visited {count} != expected {expected}"
    collisions = count - len(seen)
    return count, expected, collisions


def main():
    t0 = time.perf_counter()
    path = sys.argv[1] if len(sys.argv) > 1 else "cand_n99_k67_d7.txt"
    witness_str = sys.argv[2] if len(sys.argv) > 2 else DEFAULT_WITNESS

    n, gens, sha256 = load_generators(path)
    r = len(gens)

    # 1. Symplectic commutation
    comm_fails = sum(symplectic(gens[i], gens[j]) for i in range(r) for j in range(i + 1, r))
    if comm_fails != 0:
        print(f"FAIL: {comm_fails} non-commuting generator pairs")
        sys.exit(1)

    # 2. Exact F_2 rank
    basis = f2_basis([x | (z << n) for x, z in gens])
    rank = len(basis)
    k = n - rank
    if rank != r:
        print(f"FAIL: redundant generators (rank={rank} != r={r})")
        sys.exit(1)

    # 3. Exact MITM purity & d >= 7
    t_mitm0 = time.perf_counter()
    visited, expected, collisions = verify_mitm_pure_d7(n, gens)
    t_mitm = time.perf_counter() - t_mitm0
    if collisions != 0:
        print(f"FAIL: {collisions} syndrome collisions among weight <= 3 Paulis")
        sys.exit(1)

    # 4. Exact weight-7 logical witness
    wx, wz = parse_pauli_string(witness_str, n)
    wt = (wx | wz).bit_count()
    in_norm = all(symplectic((wx, wz), g) == 0 for g in gens)
    in_stab = in_span(basis, wx | (wz << n))
    if not (wt == 7 and in_norm and not in_stab):
        print(f"FAIL: invalid witness (wt={wt}, in_norm={in_norm}, in_stab={in_stab})")
        sys.exit(1)

    elapsed = time.perf_counter() - t0
    print(f"PASS: Pure binary stabilizer code [[{n}, {k}, 7]]_2 certified")
    print(f"  File SHA-256 : {sha256}")
    print(f"  Parameters   : n={n}, r={r}, rank={rank}, k={k}, commuting=True")
    print(f"  MITM (w<=3)  : visited={visited}/{expected}, collisions={collisions} (pure, d>=7) in {t_mitm:.2f}s")
    print(f"  Witness (w=7): weight={wt}, in_normalizer={in_norm}, in_stabilizer={in_stab} => d=7 exact")
    print(f"  Total time   : {elapsed:.2f}s")


if __name__ == "__main__":
    main()
