from sage.all import GF, Integer, PolynomialRing, ZZ

F11 = GF(11)


def _build_comparator_poly():
    P = PolynomialRing(F11, names='x,y')
    x, y = P.gens()
    nodes = list(F11)

    def f_cmp(a, b):
        return F11(1) if Integer(a) > Integer(b) else F11(0)

    def lagrange_basis(k, var):
        xk = nodes[k]
        res = P(1)
        for j, xj in enumerate(nodes):
            if j != k:
                res *= (var - xj) * (xk - xj) ** (-1)
        return res

    Lx = [lagrange_basis(k, x) for k in range(11)]
    Ly = [lagrange_basis(k, y) for k in range(11)]

    poly = P(0)
    for i, xi in enumerate(nodes):
        for j, yj in enumerate(nodes):
            fij = f_cmp(xi, yj)
            if fij != F11(0):
                poly += fij * Lx[i] * Ly[j]
    return poly


COMPARATOR_POLY = _build_comparator_poly()


def share(secret, parties):
    sh = {}
    rem = F11(secret)
    for p in parties[:-1]:
        r = F11.random_element()
        sh[p] = r
        rem -= r
    sh[parties[-1]] = rem
    return sh


def share_vector(digits, parties):
    return [share(d, parties) for d in digits]


def reconstruct(sh, parties):
    return F11(sum(sh[p] for p in parties))


def reconstruct_vector(dsh, parties):
    return [reconstruct(dsh[k], parties) for k in range(len(dsh))]


def _gen_triple(parties):
    u, v = F11.random_element(), F11.random_element()
    return share(u, parties), share(v, parties), share(u * v, parties)


class TripleBank:

    def __init__(self, parties, n=1000):
        self.parties = parties
        self._pool = [_gen_triple(parties) for _ in range(n)]
        self._idx = 0

    def _refill(self, n=500):
        self._pool += [_gen_triple(self.parties) for _ in range(n)]

    def next(self):
        if self._idx >= len(self._pool):
            self._refill()
        t = self._pool[self._idx]
        self._idx += 1
        return t

    def used(self):
        return self._idx


def bmult(x_sh, y_sh, triple, parties):
    u_sh, v_sh, w_sh = triple
    eps   = F11(sum(x_sh[p] - u_sh[p] for p in parties))
    delta = F11(sum(y_sh[p] - v_sh[p] for p in parties))
    res = {}
    for i, p in enumerate(parties):
        res[p] = w_sh[p] + eps * v_sh[p] + delta * u_sh[p]
        if i == 0:
            res[p] += eps * delta
    return res


def eval_P(x_sh, y_sh, tb, parties):
    xp = {1: x_sh}
    for k in range(2, 11):
        xp[k] = bmult(xp[k - 1], xp[1], tb.next(), parties)

    yp = {1: y_sh}
    for k in range(2, 11):
        yp[k] = bmult(yp[k - 1], yp[1], tb.next(), parties)

    res = {p: F11(0) for p in parties}
    for ev, coeff in COMPARATOR_POLY.dict().items():
        a, b = int(ev[0]), int(ev[1])
        if a == 0 and b == 0:
            res[parties[0]] += F11(coeff)
        elif b == 0:
            for p in parties:
                res[p] += F11(coeff) * xp[a][p]
        elif a == 0:
            for p in parties:
                res[p] += F11(coeff) * yp[b][p]
        else:
            xy = bmult(xp[a], yp[b], tb.next(), parties)
            for p in parties:
                res[p] += F11(coeff) * xy[p]
    return res


def eval_E(x_sh, y_sh, tb, parties):
    z   = {p: x_sh[p] - y_sh[p] for p in parties}
    z2  = bmult(z,  z,  tb.next(), parties)
    z4  = bmult(z2, z2, tb.next(), parties)
    z8  = bmult(z4, z4, tb.next(), parties)
    z10 = bmult(z8, z2, tb.next(), parties)
    res = {p: -z10[p] for p in parties}
    res[parties[0]] += F11(1)
    return res


def compare(X_dsh, Y_dsh, tb, parties):
    """
    Lexicographic comparison of two base-11 digit vectors.
    X_dsh[k], Y_dsh[k]: shares of digit k (index 0 = least significant digit).
    Returns shares [C]: sum = 1 if X > Y (as integers), else 0.
    Cost: 57 + (d-1)*62 Beaver triples.
    """
    d = len(X_dsh)
    C = eval_P(X_dsh[0], Y_dsh[0], tb, parties)
    for k in range(1, d):
        G  = eval_P(X_dsh[k], Y_dsh[k], tb, parties)
        E  = eval_E(X_dsh[k], Y_dsh[k], tb, parties)
        EC = bmult(E, C, tb.next(), parties)
        C  = {p: G[p] + EC[p] for p in parties}
    return C


def mux(c_sh, x_sh, y_sh, tb, parties):
    """
    Scalar multiplexer: [c]*([X]-[Y]) + [Y].
    Returns [X] when c=1, [Y] when c=0.
    Cost: 1 Beaver triple.
    """
    diff  = {p: x_sh[p] - y_sh[p] for p in parties}
    cdiff = bmult(c_sh, diff, tb.next(), parties)
    return {p: cdiff[p] + y_sh[p] for p in parties}


def mux_vector(c_sh, X_dsh, Y_dsh, tb, parties):
    """
    Vector multiplexer: applies mux digit-by-digit.
    Returns [X] when c=1, [Y] when c=0.
    Cost: d Beaver triples.
    """
    return [mux(c_sh, X_dsh[k], Y_dsh[k], tb, parties) for k in range(len(X_dsh))]


def int_to_digits(n, d):
    digits = []
    for _ in range(d):
        digits.append(F11(n % 11))
        n //= 11
    return digits


def digits_to_int(digits):
    return sum(Integer(digits[k]) * (11 ** k) for k in range(len(digits)))

