#!/usr/bin/env python3
"""
Second standalone exact integer verifier (algorithmically distinct box-mass
summation via per-box binary-search strips) for c47a_lb_certificate.json.

Pure Python 3 standard library: zero float literals/calls, zero math/decimal/
numpy/scipy imports, zero assert statements; safe under `python3 -W error -O`.
"""

import ast
import bisect
from fractions import Fraction as Fr
import hashlib
import json
from pathlib import Path
import sys

CERT_FILENAME = "c47a_lb_certificate.json"
CERT_SHA256 = "ae2d2800a6ad703b09a882cc3852eb326587b24f1fdbd157445a22c4f07e2b40"
EXPECTED_Q = Fr(90274947577422011022022185227, 52836809243790000000000000000)
CLAIMED_LB = Fr(1708561680189499838, 10 ** 18)
FORBIDDEN_IMPORTS = ("math", "cmath", "decimal", "numpy", "scipy", "statistics", "random")


def run_ast_audit():
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise ValueError("float literal found in verifier AST")
        if isinstance(node, ast.Assert):
            raise ValueError("assert statement found in verifier AST")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            raise ValueError("float() call found in verifier AST")
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in FORBIDDEN_IMPORTS:
                    raise ValueError(f"forbidden import {alias.name}")
        if isinstance(node, ast.ImportFrom) and node.module is not None:
            if node.module.split(".")[0] in FORBIDDEN_IMPORTS:
                raise ValueError(f"forbidden import from {node.module}")


def check_int(val, label):
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"non-integer {label}")
    return val


def exact_isqrt(n):
    check_int(n, "isqrt arg")
    if n < 0:
        raise ValueError("negative isqrt")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            if not (x * x <= n < (x + 1) * (x + 1)):
                raise ArithmeticError("exact_isqrt postcondition failed")
            return x
        x = y


def fdiv(a, b):
    return a // b


def union_area(rects):
    ys = sorted({y for r in rects for y in (r[2], r[3])})
    pos = {y: i for i, y in enumerate(ys)}
    n = len(ys) - 1
    cnt = [0] * (4 * n + 4)
    cov = [0] * (4 * n + 4)

    def upd(node, l, r, a, b, d):
        if b <= l or r <= a:
            return
        if a <= l and r <= b:
            cnt[node] += d
        else:
            m = (l + r) // 2
            upd(2 * node, l, m, a, b, d)
            upd(2 * node + 1, m, r, a, b, d)
        if cnt[node] < 0:
            raise ValueError("negative segment count")
        if cnt[node] > 0:
            cov[node] = ys[r] - ys[l]
        elif r - l == 1:
            cov[node] = 0
        else:
            cov[node] = cov[2 * node] + cov[2 * node + 1]

    ev = []
    for (u, v, s, t) in rects:
        ev.append((u, 1, pos[s], pos[t]))
        ev.append((v, -1, pos[s], pos[t]))
    ev.sort()
    area = 0
    px = ev[0][0]
    for x, d, a, b in ev:
        area += (x - px) * cov[1]
        px = x
        upd(1, 0, n, a, b, d)
    if cov[1] != 0:
        raise ValueError("unclosed sweep")
    return area


def dec(x, k=18):
    sc = 10 ** k
    v = (x.numerator * sc) // x.denominator
    return f"{v // sc}.{v % sc:0{k}d}"


def main(argv):
    run_ast_audit()
    print("[PASS] AST audit: 0 floats, 0 asserts, 0 forbidden imports")
    root = Path(__file__).resolve().parent
    cert_path = Path(argv[1]) if len(argv) >= 2 else (root / CERT_FILENAME)
    raw = cert_path.read_bytes()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != CERT_SHA256:
        raise ValueError(f"certificate SHA-256 mismatch: {actual_sha}")

    cert = json.loads(raw)
    D = check_int(cert.get("D"), "D")
    DM = check_int(cert.get("DM"), "DM")
    Px = check_int(cert.get("Px"), "Px")
    Py = check_int(cert.get("Py"), "Py")
    lam = check_int(cert.get("lam", 1), "lam")
    if lam != 1:
        raise ValueError("expected lam == 1")
    if not (D > 0 and DM > 0 and Px > 0 and Py > 0 and (D * D) % DM == 0):
        raise ValueError("invalid grid or period parameters")
    Q = (D * D) // DM

    atoms = []
    seen_atoms = set()
    for entry in cert["atoms"]:
        if not isinstance(entry, list) or len(entry) != 3:
            raise ValueError("malformed atom")
        a, b, m = check_int(entry[0], "a"), check_int(entry[1], "b"), check_int(entry[2], "m")
        if not (0 <= a < Px and 0 <= b < Py and m > 0):
            raise ValueError("atom outside cell or nonpositive mass")
        if (a, b) in seen_atoms:
            raise ValueError("duplicate atom")
        seen_atoms.add((a, b))
        atoms.append((a, b, m))

    boxes = []
    for entry in cert["boxes"]:
        if not isinstance(entry, list) or len(entry) != 4:
            raise ValueError("malformed box")
        a, b, c, d = (
            check_int(entry[0], "box a"),
            check_int(entry[1], "box b"),
            check_int(entry[2], "box c"),
            check_int(entry[3], "box d"),
        )
        if a > b or c > d:
            raise ValueError("inverted box")
        boxes.append((a, b, c, d))
    if len(set(boxes)) != len(boxes):
        raise ValueError("duplicate box")

    Mtot = sum(m for _, _, m in atoms)
    order = sorted(range(len(atoms)), key=lambda i: atoms[i][0])
    XS = [atoms[i][0] for i in order]
    AY = [atoms[i][1] for i in order]
    AM = [atoms[i][2] for i in order]

    rects = []
    Rmax = 0
    minslack = None
    for (a, b, c, d) in boxes:
        M = 0
        for ix in range(fdiv(a - (Px - 1), Px), fdiv(b, Px) + 1):
            lo, hi = max(a - ix * Px, 0), min(b - ix * Px, Px - 1)
            if lo > hi:
                continue
            s, e = bisect.bisect_left(XS, lo), bisect.bisect_right(XS, hi)
            if s == e:
                continue
            for iy in range(fdiv(c - (Py - 1), Py), fdiv(d, Py) + 1):
                lo_y, hi_y = c - iy * Py, d - iy * Py
                M += sum(m for y, m in zip(AY[s:e], AM[s:e]) if lo_y <= y <= hi_y)
        if M <= 0:
            raise ValueError("empty box")
        MQ = M * Q
        r = exact_isqrt((MQ - 1) // 4)
        if not (4 * r * r < MQ <= 4 * (r + 1) * (r + 1)):
            raise ArithmeticError("isqrt radius invariant failed")
        u, v, s2, t2 = max(0, b - r), min(Px, a + r), max(0, d - r), min(Py, c + r)
        if not (u < v and s2 < t2):
            raise ValueError("degenerate clipped rectangle")
        rects.append((u, v, s2, t2))
        if r > Rmax:
            Rmax = r
        sl = MQ - 4 * r * r
        minslack = sl if minslack is None else min(minslack, sl)

    area = union_area(rects)
    area_y = union_area([(s, t, u, v) for (u, v, s, t) in rects])
    if area != area_y:
        raise ArithmeticError("x-sweep and y-sweep mismatch")

    q = Fr(area, Q * Mtot)
    if q != EXPECTED_Q:
        raise ArithmeticError("periodic ratio mismatch vs expected exact Fraction")

    N, h, eps = 10 ** 16, 2, Fr(1, 10 ** 30)
    if not (h * min(Px, Py) > Rmax):
        raise ArithmeticError("margin condition failed")
    if not (4 * (2 * Fr(Rmax, D) + 1) * eps < Fr(minslack, D * D)):
        raise ArithmeticError("smearing condition failed")

    fin = q * Fr((N - 2 * h) ** 2, N * N)
    if not (fin > CLAIMED_LB):
        raise ArithmeticError("finite bound does not exceed claimed lower bound")

    print(f"[PASS] atoms={len(atoms)} boxes={len(boxes)} Mtot={Mtot} area={area}")
    print(f"[PASS] q            = {q.numerator}/{q.denominator} (~{dec(q, 20)})")
    print(f"[PASS] finite_ratio = ~{dec(fin, 20)} > {dec(CLAIMED_LB, 18)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
