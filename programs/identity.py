"""Checks of the curvature inequality of the paper (Proposition 5 and the identity (9)).

Part A (exact, fractions): scalars in SL(N)/SO(N), N = 8, 6, 5.  The two sides of the identity
    Ric(X,X) + Hess phi(X,X) + dphi(X)^2/m = (2/(d-2)) V |xi|^2 - <grad F, grad V> + (1/2) f^2 |xi|^2 ,   m = d+N-3,
are computed at random rational points, for eta of every signature, on the null cone eta(y,y) = 0 and for degenerate eta.
Part B (floating point): all 70 scalars (d = 4) and all 42 scalars (d = 5).  Left side minus the terms with V is a quadratic form
Q in the matrix eta.  Q must have no negative eigenvalue; then the inequality holds at this point for every signature.
usage: python3 identity.py [SEED]"""
import random
import sys
from fractions import Fraction as Fr
import numpy as np
from lib import DIM, FAILS, Theory, curvature_side, expsym, result

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1


# --- part A -------------------------------------------------------------------------------------------------------------
def fr(rnd, k=3):
    return Fr(rnd.randint(-k, k), rnd.randint(1, 3))


def det(A):
    A, n, s = [list(r) for r in A], len(A), Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            A[c], A[p], s = A[p], A[c], -s
        s *= A[c][c]
        for r in range(c + 1, n):
            q = A[r][c] / A[c][c]
            A[r] = [a - q * b for a, b in zip(A[r], A[c])]
    return s


def signature(eta):
    w = np.linalg.eigvalsh(eta.astype(float))
    return int((w > 1e-9).sum()), int((w < -1e-9).sum())


def exact_point(rnd, N, kind):
    n = N - 1
    while True:                                                           # scalar matrix M = h h^t (rational; the determinant is not
        h = np.array([[fr(rnd) for _ in range(N)] for _ in range(N)], dtype=object)      # normalised, see sides)
        if det(h) != 0:
            break
    M = h @ h.T
    eta = np.array([[Fr(0)] * N for _ in range(N)], dtype=object)
    for i in range(N):
        for j in range(i, N):
            eta[i, j] = eta[j, i] = fr(rnd)
    if kind == 'cone':                                                    # eta(y,y) = (eta^-1)_NN = 0: the block i,j < N is singular
        c = [fr(rnd) for _ in range(n - 1)]
        eta[n - 1, :n - 1] = [sum(c[a] * eta[a, b] for a in range(n - 1)) for b in range(n - 1)]
        eta[:n - 1, n - 1] = eta[n - 1, :n - 1]
        eta[n - 1, n - 1] = sum(c[a] * eta[a, n - 1] for a in range(n - 1))
        if det(eta) == 0:
            return exact_point(rnd, N, kind)
        assert det(eta[:n, :n]) == 0
    if kind == 'degenerate':                                              # eta = B^t E B with E = diag(+-1, .., 0, 0)
        B = np.array([[fr(rnd) for _ in range(N)] for _ in range(N)], dtype=object)
        E = np.array([[Fr(0)] * N for _ in range(N)], dtype=object)
        for i in range(N - 2):
            E[i, i] = Fr(rnd.choice([1, -1]))
        eta = B.T @ E @ B
    xi = np.array([fr(rnd) for _ in range(n)], dtype=object)
    if all(v == 0 for v in xi):
        xi[0] = Fr(1)
    return M, eta, xi


def sides(M, eta, xi, N, half=Fr(1, 2)):
    """left side, right side, f.  Both sides are homogeneous of degree 4 in M, so det M need not be 1; the last term of 'inner'
    removes the trace part of the gradients."""
    d, n = DIM[N], N - 1
    m = d + N - 3
    P = np.empty((N, n, N, n), dtype=object)
    for A in range(N):
        for i in range(n):
            for B in range(N):
                for j in range(n):
                    P[A, i, B, j] = M[A, B] * M[i, j] - M[A, j] * M[i, B]
    left = curvature_side(P, eta, xi, m)
    x = np.array(list(xi) + [Fr(0)], dtype=object)
    z = np.array([Fr(0)] * n + [Fr(1)], dtype=object)
    zz, xx, zx = z @ M @ z, x @ M @ x, z @ M @ x
    norm = zz * xx - zx ** 2                                              # |xi|^2
    S = eta @ M
    T = np.trace(S)
    V = Fr(1, 4) * (2 * np.trace(S @ S) - T ** 2)
    A = half * (np.multiply.outer(z, z) * xx + np.multiply.outer(x, x) * zz - zx * (np.multiply.outer(z, x) + np.multiply.outer(x, z)))
    B = eta @ M @ eta - half * T * eta
    inner = 4 * np.trace(A @ M @ B @ M) - Fr(4, N) * np.trace(A @ M) * np.trace(B @ M)
    f = T - 2 * (z @ M @ eta @ M @ z) / zz
    return left, Fr(2, d - 2) * V * norm - inner + half * f ** 2 * norm, f


def part_a():
    rnd = random.Random(seed)
    for N in (8, 6, 5):
        for kind in ('generic', 'cone', 'degenerate'):
            sig, ok, ctrl, num = set(), True, 0, (3 if N == 8 else 6)
            for _ in range(num):
                M, eta, xi = exact_point(rnd, N, kind)
                l, r, f = sides(M, eta, xi, N)
                ok &= (l == r)
                ctrl += (l != r + f ** 2 / 100)
                sig.add(signature(eta))
            result(f'identity, SL({N}) scalars, d = {DIM[N]}, {kind}', ok, f'{num} exact points, signatures {sorted(sig)}')
            result(f'  control: f^2/2 changed by 1/100, {kind}', ctrl == num, 'must differ')


# --- part B -------------------------------------------------------------------------------------------------------------
def form_q(T, g, xi, scale=1.0):
    """Q(eta) for z = e^N and the covector xi (N-1 components), as a matrix in the components of eta"""
    N, n, d = T.N, T.N - 1, T.d
    m = d + N - 3
    M = (g.T @ g)[:T.np, :T.np]
    E = np.zeros((N, n, T.np))                                            # e^A ^ e^i as two-forms
    for A in range(N):
        for i in range(n):
            if A != i:
                E[A, i, T.pix[(min(A, i), max(A, i))]] = 1 if A < i else -1
    P = np.einsum('Aia,ab,Bjb->AiBj', E, M, E, optimize=True)
    k = len(T.sym)
    basis = []
    for (i, j) in T.sym:
        e = np.zeros((N, N))
        e[i, j] = e[j, i] = 1
        basis.append(e)
    diag = [curvature_side(P, e, xi, m) for e in basis]
    L = np.diag(diag)
    for a in range(k):
        for b in range(a):
            L[a, b] = L[b, a] = (curvature_side(P, basis[a] + basis[b], xi, m) - diag[a] - diag[b]) / 2
    # potential and its derivative along D = -grad F, as quadratic forms in eta
    zeta = np.zeros(T.dim)
    for i in range(n):
        zeta[:T.np] += xi[i] * E[n, i]
    ze = g @ zeta
    norm = ze @ ze
    coef = np.einsum('aij,i,j->a', T.p, ze, ze)                           # <grad F, Y_a>
    D = -np.tensordot(coef, T.p, 1)
    gi = np.linalg.inv(g)
    TT = np.array([np.tensordot(g[:, :T.np], g @ T.X0[a] @ gi, 1) for a in range(k)])
    dT = np.array([np.tensordot(D, TT[a], 1) + D @ TT[a] - TT[a] @ D for a in range(k)])
    t = TT.reshape(k, -1)
    tt = TT.transpose(0, 1, 3, 2).reshape(k, -1)
    dt = dT.reshape(k, -1)
    V = T.a * (t @ t.T + T.k * t @ tt.T)
    dV = T.a * (dt @ t.T + T.k * dt @ tt.T)
    dV = dV + dV.T
    V = (V + V.T) / 2
    Q = L - scale * (2 / (d - 2) * V * norm + dV)
    return Q / norm, coef @ coef / norm ** 2


def part_b():
    rng = np.random.default_rng(seed)
    for N, rank in ((8, 21), (6, 15)):
        T = Theory(N)
        want = {8: (133, 70), 6: (78, 42)}[N]
        c = T.closure(rng)
        result(f'algebra for d = {T.d}', (len(T.gens), len(T.p)) == want and c < 1e-12,
               f'dimension {len(T.gens)}, scalars {len(T.p)}, closed up to {c:.1e}')
        worst = 0.0
        for _ in range(5):
            h = np.linalg.qr(rng.normal(size=(N, N)))[0]
            s = np.exp(rng.normal(size=N) * 0.5)
            s /= np.prod(s) ** (1 / N)
            H = (h * s) @ h.T                                             # symmetric, det 1
            lam, U = np.linalg.eigh(H)
            g = expm_sl(T, U, np.log(lam))
            eta = np.diag(rng.choice([-1.0, 1.0], size=N))
            S = np.linalg.inv(H) @ eta @ np.linalg.inv(H)
            worst = max(worst, abs(T.V_T(T.dress(T.X(eta), g)) - (2 * np.trace(S @ S) - np.trace(S) ** 2) / 4) / (1 + np.sum(S * S)))
        result(f'potential on SL({N})/SO({N})', worst < 1e-12, f'(1/4)(2 Tr S^2 - (Tr S)^2), error {worst:.1e}')
        for size in (0.0, 0.7, 1.5, 2.5):
            g = T.random_g(rng, size)
            xi = rng.normal(size=N - 1)
            Q, n2 = form_q(T, g, xi)
            w = np.linalg.eigvalsh(Q)
            top = w[-1]
            r = int((w > 1e-9 * top).sum())
            ok = w[0] > -1e-10 * top and r <= rank and (size == 0 or r == rank)
            result(f'inequality for all eta, d = {T.d}, all {len(T.p)} scalars, size {size}', ok,
                   f'lowest/highest eigenvalue {w[0] / top:.1e}, rank {r}, |grad F|^2 = {n2:.12f}')
            result(f'  |grad F|^2 = (d-1)/(d-2)', abs(n2 - (T.d - 1) / (T.d - 2)) < 1e-10)
            if size == 1.5:
                bad = np.linalg.eigvalsh(form_q(T, g, xi, scale=1.02)[0])[0]
                bad2 = np.linalg.eigvalsh(form_q(T, g, xi, scale=0.98)[0])[0]
                result('  control: potential changed by 2 per cent', min(bad, bad2) < -1e-6 * top, 'a negative eigenvalue must appear')


def expm_sl(T, U, a):
    """exp of the generator of U diag(a) U^t"""
    return expsym(T.sl(U @ np.diag(a) @ U.T))


if __name__ == '__main__':
    part_a()
    part_b()
    print('all checks passed' if not FAILS else f'{len(FAILS)} checks FAILED')
    sys.exit(1 if FAILS else 0)
