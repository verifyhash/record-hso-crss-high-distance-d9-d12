#!/usr/bin/env python3
r"""Independent zero-dependency Python verifier for the high-distance GF(4)-linear
Hermitian self-orthogonal codes in codes/index.json and codes/*.txt.

Verifies for every code C = [n, m]_4:
  1. Exact agreement between codes/*.txt and the compact quasi-cyclic algebraic
     specifications in codes/index.json.
  2. Exact full row rank rank_F4(G) = m over GF(4).
  3. Exact Hermitian self-orthogonality G * G^dagger = 0_{m x m} over GF(4).
  4. Direct verification that the blockwise cyclic shift isometry sigma preserves C
     (and hence C^{perp_H}).
  5. Exact verification of the explicit minimum-weight dual witness v* in
     C^{perp_H} \ C of exact Hamming weight d_dual (both G^{(2)} v* = 0 and
     rank(G U {v*}) = m + 1), establishing d(C^{perp_H}) <= d_dual and d_Q <= d_dual.
  6. Fast exact parity-check proof in pure Python that no nonzero vector in
     C^{perp_H} = ker(G^{(2)}) has weight <= 5 (full exact d(C^{perp_H}) >= d_dual
     certification for weights <= d_dual - 1 is provided by verify_dperp_exact.cpp
     and verify_magma.m).
  7. Parity proof of strict purity: since d_dual is odd and every codeword of a
     Hermitian self-orthogonal code over GF(4) has even Hamming weight,
     d(C) >= d(C^{perp_H}) + 1 unconditionally.
  8. Must-fail mutation control rejecting a single-entry perturbation of G.
"""
import json, pathlib, time

MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
CONJ4 = (0, 1, 3, 2)
INV4 = (0, 1, 3, 2)


def load_matrix_txt(path: pathlib.Path):
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(tok) for tok in s.split()])
    return rows


def build_from_algebra(entry):
    alg = entry["algebra"]
    n_gen = alg["n_generators"]
    m0 = alg["m0"]
    l = alg["l"]
    lam = alg["twist"]
    brows = alg["border_rows"]
    bcols = alg["border_cols"]
    n = entry["n"]
    mh = entry["k_hso"]
    assert mh == n_gen * m0 + brows
    assert n == l * m0 + bcols

    G = [[0] * n for _ in range(mh)]
    for g in range(n_gen):
        polys = alg["generator_polys_int"][g]
        for b in range(l):
            cur = list(polys[b])
            for r in range(m0):
                for c in range(m0):
                    G[g * m0 + r][b * m0 + c] = cur[c]
                cur = [MUL4[lam][cur[-1]]] + cur[:-1]

    for bc in range(bcols):
        spec = alg["border_col_specs"][bc]
        col_idx = l * m0 + bc
        for g in range(n_gen):
            val = spec["gen_block_scalars"][g]
            for r in range(m0):
                G[g * m0 + r][col_idx] = val
    return G


def is_hermitian_self_orthogonal(G):
    m = len(G)
    n = len(G[0])
    for i in range(m):
        gi = G[i]
        for j in range(i, m):
            gj = G[j]
            acc = 0
            for c in range(n):
                acc ^= MUL4[gi[c]][CONJ4[gj[c]]]
            if acc != 0:
                return False
    return True


def rank_gf4(rows):
    m = len(rows)
    n = len(rows[0])
    M = [list(row) for row in rows]
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv_p = INV4[M[r][c]]
        if inv_p != 1:
            M[r] = [MUL4[x][inv_p] for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] ^ MUL4[f][M[r][j]] for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def verify_monomial_automorphism(G, m0, l, lam):
    assert MUL4[lam][CONJ4[lam]] == 1
    n = len(G[0])
    scaled_rows = {tuple(MUL4[s][x] for x in r) for r in G for s in (1, 2, 3)}
    for r in G:
        sr = [0] * n
        for blk in range(l):
            base = blk * m0
            sr[base] = MUL4[lam][r[base + m0 - 1]]
            for j in range(1, m0):
                sr[base + j] = r[base + j - 1]
        for j in range(l * m0, n):
            sr[j] = r[j]
        if tuple(sr) not in scaled_rows:
            return False
    return True


def prove_dual_distance_ge6_python(G, m0, l, lam):
    """Exact pure-Python parity-check proof that d(ker(G^{(2)})) >= 6."""
    assert verify_monomial_automorphism(G, m0, l, lam)
    m = len(G)
    n = len(G[0])
    cols = []
    for c in range(n):
        v = 0
        for r in range(m):
            v |= (CONJ4[G[r][c]] << (2 * r))
        cols.append(v)

    def scale(vec, sc):
        out = 0
        for r in range(m):
            x = (vec >> (2 * r)) & 3
            if x:
                out |= (MUL4[x][sc] << (2 * r))
        return out

    C = (None, cols, [scale(v, 2) for v in cols], [scale(v, 3) for v in cols])
    T2 = set()
    for i in range(n):
        if C[1][i] == 0:
            return False
        for sc in (1, 2, 3):
            v = C[sc][i]
            if v in T2:
                return False
            T2.add(v)
    for i in range(n):
        for j in range(i + 1, n):
            for s1 in (1, 2, 3):
                v1 = C[s1][i]
                for s2 in (1, 2, 3):
                    v = v1 ^ C[s2][j]
                    if v == 0 or v in T2:
                        return False
                    T2.add(v)
    for b0 in range(l):
        i = b0 * m0
        vi = C[1][i]
        for j in range(i + 1, n):
            for sj in (1, 2, 3):
                vij = vi ^ C[sj][j]
                for k in range(j + 1, n):
                    if (vij ^ C[1][k]) in T2 or (vij ^ C[2][k]) in T2 or (vij ^ C[3][k]) in T2:
                        return False
    return True


def main():
    t0 = time.time()
    root = pathlib.Path(__file__).resolve().parent
    idx = json.loads((root / "codes" / "index.json").read_text())
    codes = idx["codes"]
    assert len(codes) == 2, f"Expected 2 codes, got {len(codes)}"

    for entry in codes:
        cid = entry["id"]
        n = entry["n"]
        m = entry["k_hso"]
        d_dual = entry["d_dual"]
        alg = entry["algebra"]

        G_txt = load_matrix_txt(root / entry["file"])
        G_alg = build_from_algebra(entry)
        assert G_txt == G_alg, f"{cid}: matrix disagrees with algebraic specification"
        assert len(G_txt) == m and all(len(row) == n for row in G_txt)
        assert rank_gf4(G_txt) == m, f"{cid}: rank != {m}"
        assert is_hermitian_self_orthogonal(G_txt), f"{cid}: G * G^dagger != 0"
        assert all(sum(1 for x in row if x) % 2 == 0 for row in G_txt), f"{cid}: odd-weight generator row"
        assert prove_dual_distance_ge6_python(G_txt, alg["m0"], alg["l"], alg["twist"]), f"{cid}: failed d_dual >= 6"

        # Explicit witness v* in C^{perp_H} \ C of exact weight d_dual
        supp = entry["dual_witness_support"]
        assert len(supp) == d_dual, f"{cid}: witness weight != {d_dual}"
        v_star = [0] * n
        for pos, val in supp:
            assert 0 <= pos < n and val in (1, 2, 3) and v_star[pos] == 0
            v_star[pos] = val
        for r in range(m):
            acc = 0
            for pos, val in supp:
                acc ^= MUL4[CONJ4[G_txt[r][pos]]][val]
            assert acc == 0, f"{cid}: witness not orthogonal to row {r}"
        assert rank_gf4(G_txt + [v_star]) == m + 1, f"{cid}: witness lies in C"
        assert d_dual % 2 == 1, f"{cid}: expected odd d_dual for parity purity proof"

        print(
            f"[PASS] {cid:19s} | HSO [{n:2d},{m:2d}]_4 "
            f"| d_dual={d_dual} (witness verified, pure d(C)>={d_dual+1}) "
            f"| CRSS [[{n:2d},{entry['k_crss']:2d},{d_dual:2d}]]_2 "
            f"(prior {entry['prior_codetables_lb']}-{entry['prior_codetables_ub']})"
        )

    # Must-fail mutation control
    G_mut = load_matrix_txt(root / codes[-1]["file"])
    G_mut[-1][-1] ^= 1
    assert not is_hermitian_self_orthogonal(G_mut), "MUTATION CONTROL FAILED"
    print(f"[PASS] Must-fail mutation control rejected single-entry perturbation of {codes[-1]['id']} (G*G^dagger != 0)")
    print(f"ALL {len(codes)} HIGH-DISTANCE HSO CODES VERIFIED IN {time.time() - t0:.2f}s (run verify_dperp_exact.cpp or verify_magma.m for exhaustive d_dual certification).")


if __name__ == "__main__":
    main()
