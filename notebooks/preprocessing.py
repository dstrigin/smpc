from sage.all import GF, random_matrix, zero_matrix, matrix
from random import sample, choice
import fss
import convert


def _sparse(field, n, m, t):
    res = zero_matrix(field, n, m)
    positions = sample(range(n * m), t)
    nonzero = [x for x in field if x != 0]
    for pos in positions:
        r, c = divmod(pos, m)
        res[r, c] = choice(nonzero)
    return res


def _mult_FG(a, b, n, m):
    field = a.base_ring()
    res = zero_matrix(field, n, m)
    for i in range(n):
        for j in range(m):
            for alpha in range(n):
                for beta in range(m):
                    res[i, j] += a[(i - alpha) % n, (j - beta) % m] * b[alpha, beta]
    return res


def _get_user_shares(field, mat, depth):
    n, m = mat.nrows(), mat.ncols()
    non_zeros = [
        (i * m + j, mat[i, j])
        for i in range(n) for j in range(m)
        if mat[i, j] != 0
    ]
    keys_A, keys_B = [], []
    for idx, val in non_zeros:
        ka, kb = fss.Gen_Payload(depth, idx, val, field)
        keys_A.append(ka)
        keys_B.append(kb)

    sA = matrix(field, n, m)
    sB = matrix(field, n, m)
    for i in range(n):
        for j in range(m):
            fi = i * m + j
            sA[i, j] = sum(fss.eval_tree_payload(k, fi, depth, field) for k in keys_A)
            sB[i, j] = sum(fss.eval_tree_payload(k, fi, depth, field) for k in keys_B)
    return sA, sB


def run_preprocessing(N, field, n, m, t, depth):
    parties = list(range(N))
    a = random_matrix(field, n, m)

    Em, Fm, Em_, Fm_ = {}, {}, {}, {}
    for i in parties:
        Em[i]  = _sparse(field, n, m, t)
        Fm[i]  = _sparse(field, n, m, t)
        Em_[i] = _sparse(field, n, m, t)
        Fm_[i] = _sparse(field, n, m, t)

    U = {i: _mult_FG(a, Em[i],  n, m) + Fm[i]  for i in parties}
    V = {i: _mult_FG(a, Em_[i], n, m) + Fm_[i] for i in parties}

    Gamma, Delta = {}, {}
    for i in parties:
        for j in parties:
            if i == j:
                continue
            cross = _mult_FG(U[i], V[j], n, m)
            si, sj = _get_user_shares(field, cross, depth)
            Gamma[(i, j)] = si
            Delta[(i, j)] = -sj

    W = {}
    for i in parties:
        w = _mult_FG(U[i], V[i], n, m)
        for j in parties:
            if i == j:
                continue
            w += Gamma[(i, j)] + Delta[(j, i)]
        W[i] = w

    triples = {i: [] for i in parties}
    for l in range(n):
        for h in range(m):
            for i in parties:
                u = convert.convert_FG_to_F(field, U[i], n, m, l, h)
                v = convert.convert_FG_to_F(field, V[i], n, m, l, h)
                w = convert.convert_FG_to_F(field, W[i], n, m, l, h)
                triples[i].append((u, v, w))
    return triples


def batch_preprocess(k, N, field=None, n=12, m=16, t=3, depth=8):
    if field is None:
        field = GF(3313)
    parties = list(range(N))
    triples = {p: [] for p in parties}
    for _ in range(k):
        batch = run_preprocessing(N, field, n, m, t, depth)
        for p in parties:
            triples[p].extend(batch[p])
    return triples, parties
