#!/usr/bin/env python3
"""Minimalist independent verifier #4 for [[99, 67, 7]]_2 (pure Python, <80 lines)."""
import hashlib, sys

PATH = sys.argv[1] if len(sys.argv) > 1 else "cand_n99_k67_d7.txt"
WITNESS = "IXIIIIIZIIIIIIIIIIIIIIIIIIIIIIIIIIIZIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIZIIIIIIIIIIIIIIIIYYIIIIIIIIIXIIII"

def parse_xz(line):
    xs, zs = line.strip().split("|")
    assert len(xs) == len(zs), "Mismatched X/Z lengths"
    n = len(xs)
    x = sum((1 << i) for i, c in enumerate(xs) if c == "1")
    z = sum((1 << i) for i, c in enumerate(zs) if c == "1")
    return n, x, z

def parse_pauli(s):
    x = z = 0
    for i, c in enumerate(s):
        if c in "XY": x |= 1 << i
        if c in "ZY": z |= 1 << i
        assert c in "IXYZ"
    return x, z

def symp(a, b):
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

raw = open(PATH, "rb").read()
sha = hashlib.sha256(raw).hexdigest()
lines = [l.strip() for l in raw.decode().splitlines() if l.strip() and not l.strip().startswith("#")]
parsed = [parse_xz(l) for l in lines]
n = parsed[0][0]
assert all(p[0] == n for p in parsed)
gens = [(p[1], p[2]) for p in parsed]
r = len(gens)

# Check pairwise symplectic commutation
comm_fails = sum(symp(gens[i], gens[j]) for i in range(r) for j in range(i + 1, r))
assert comm_fails == 0, f"Commutation failures: {comm_fails}"

# Check exact F_2 rank
basis = f2_basis([x | (z << n) for x, z in gens])
rank = len(basis)
k = n - rank
assert rank == 32 and n == 99 and k == 67, f"Unexpected [[{n}, {k}]], rank={rank}"

# Check weight-7 logical witness
wx, wz = parse_pauli(WITNESS)
w_weight = (wx | wz).bit_count()
in_norm = all(symp((wx, wz), g) == 0 for g in gens)
in_stab = in_span(basis, wx | (wz << n))
assert w_weight == 7 and in_norm and not in_stab, f"Witness failed: wt={w_weight}, norm={in_norm}, stab={in_stab}"

print(f"MINIMAL_VERIFIER_4: PASS | SHA256={sha}")
print(f"n={n}, r={r}, rank={rank}, k={k}, comm_fails={comm_fails}")
print(f"witness: weight={w_weight}, in_normalizer={in_norm}, in_stabilizer={in_stab}")
