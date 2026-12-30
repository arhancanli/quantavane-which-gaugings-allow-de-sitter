"""Common part of the programs: E7(7) in the 56, E6(6) in the 27, the scalar potential, and the geometry of the orbits.

Conventions (as in the paper).  y is a point of R^N, eta a symmetric N x N matrix, z = eta y.  Gauge fields: K_AB = z_A d_B - z_B d_A.
A point of the scalar manifold is given by a group element g; the metric G on the orbit has the inverse
G^-1(xi, xi) = |g (z^xi)|^2, where the two-form z^xi is a vector of the 56 (or the 27).  The potential has M_Planck = 1:
V = (1/4) (2 Tr S^2 - (Tr S)^2) on SL(N)/SO(N).  Canonical length of a symmetric generator Y = diag(Y_1..Y_N): sum Y_i^2.
"""
import itertools
import math
import numpy as np

DIM = {8: 4, 6: 5, 5: 7}                      # N -> d


def cd(N):
    d = DIM[N]
    return 2 / math.sqrt((d - 1) * (d - 2))


def perm_sign(p):
    s, p = 1, list(p)
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s = -s
    return s


class Theory:
    """N = 8: E7(7) on (two-forms, bivectors).  N = 6: E6(6) on (two-forms, two vectors)."""

    def __init__(self, N):
        self.N, self.d = N, DIM[N]
        self.pairs = list(itertools.combinations(range(N), 2))
        self.pix = {p: i for i, p in enumerate(self.pairs)}
        self.np = len(self.pairs)
        self.dim = {8: 56, 6: 27}[N]
        self.k = {8: 7.0, 6: 5.0}[N]           # V ~ sum_M Tr T_M T_M^t + k Tr T_M T_M
        self.len2 = {8: 12.0, 6: 6.0}[N]       # Tr Y^2 = len2 * canonical length^2
        self.build_algebra()
        self.build_gauging()
        self.fix_scale()

    # --- algebra ---------------------------------------------------------------------------------------------------
    def two_form_action(self, L):
        """L in gl(N) acts on vectors; on two-forms w: dw = -(L^t w + w L)."""
        A = np.zeros((self.np, self.np))
        for c, (a, b) in enumerate(self.pairs):
            w = np.zeros((self.N, self.N))
            w[a, b], w[b, a] = 1, -1
            dw = -(L.T @ w + w @ L)
            for r, (i, j) in enumerate(self.pairs):
                A[r, c] = dw[i, j]
        return A

    def sl(self, L):
        R = np.zeros((self.dim, self.dim))
        A = self.two_form_action(L)
        R[:self.np, :self.np] = A
        if self.N == 8:
            R[self.np:, self.np:] = -A.T
        else:
            for al in range(2):
                o = self.np + 6 * al
                R[o:o + 6, o:o + 6] = L
        return R

    def four(self, S):
        """E7: generator of a four-form S (dict of sorted index tuples)."""
        R = np.zeros((56, 56))
        for q, v in S.items():
            rest = [i for i in range(8) if i not in q]
            for a in itertools.combinations(range(4), 2):
                b = [i for i in range(4) if i not in a]
                s = perm_sign(list(a) + b)
                R[self.pix[(q[a[0]], q[a[1]])], 28 + self.pix[(q[b[0]], q[b[1]])]] += v * s
                s4 = perm_sign(list(q) + rest)
                R[28 + self.pix[(rest[a[0]], rest[a[1]])], self.pix[(rest[b[0]], rest[b[1]])]] += v * s * s4
        return R

    def three(self, al, q, v=1.0):
        """E6: generator of the three-form e^q in the component al of the doublet.
        two-form from vector lam^C_be: dw = eps^{al be} S(., ., lam_be);  vector from two-form: dlam_al = *(S ^ w)."""
        R = np.zeros((27, 27))
        be, sg = 1 - al, (1 if al == 0 else -1)
        for i in range(3):
            a, b, c = q[i], q[(i + 1) % 3], q[(i + 2) % 3]
            s = 1 if a < b else -1
            R[self.pix[(min(a, b), max(a, b))], 15 + 6 * be + c] += v * sg * s
        rest = [i for i in range(6) if i not in q]
        for i in range(3):
            a, b, c = rest[i], rest[(i + 1) % 3], rest[(i + 2) % 3]
            s = perm_sign(list(q) + [a, b, c]) * (1 if a < b else -1)
            R[15 + 6 * al + c, self.pix[(min(a, b), max(a, b))]] += v * s
        return R

    def build_algebra(self):
        N = self.N
        gens = []
        for i in range(N):
            for j in range(N):
                if i != j:
                    L = np.zeros((N, N))
                    L[i, j] = 1
                    gens.append(self.sl(L))
        for i in range(N - 1):
            L = np.zeros((N, N))
            L[i, i], L[i + 1, i + 1] = 1, -1
            gens.append(self.sl(L))
        self.nsl = len(gens)
        if N == 8:
            for q in itertools.combinations(range(8), 4):
                gens.append(self.four({q: 1.0}))
        else:
            for m in ([[0, 1], [0, 0]], [[0, 0], [1, 0]], [[1, 0], [0, -1]]):
                R = np.zeros((27, 27))
                R[15:, 15:] = np.kron(np.array(m, float), np.eye(6))
                gens.append(R)
            for al in range(2):
                for q in itertools.combinations(range(6), 3):
                    gens.append(self.three(al, q))
        self.gens = np.array(gens)
        flat = self.gens.reshape(len(gens), -1)
        self.proj = np.linalg.pinv(flat.T)
        self.flat = flat
        # noncompact generators: symmetric matrices in the algebra, orthonormal in the canonical metric
        sym = np.array([(X + X.T) / 2 for X in self.gens]).reshape(len(gens), -1)
        u, s, vt = np.linalg.svd(sym, full_matrices=False)
        r = int((s > 1e-9).sum())
        self.p = (vt[:r] * math.sqrt(self.len2)).reshape(r, self.dim, self.dim)

    def residual(self, X):
        """distance of a matrix from the algebra"""
        x = X.reshape(-1)
        return float(np.abs(self.flat.T @ (self.proj @ x) - x).max())

    def closure(self, rng, n=300):
        """largest violation of closure under commutators, and of closure under transposition"""
        worst = 0.0
        for _ in range(n):
            i, j = rng.integers(0, len(self.gens), 2)
            worst = max(worst, self.residual(self.gens[i] @ self.gens[j] - self.gens[j] @ self.gens[i]))
        for X in self.gens:
            worst = max(worst, self.residual(X.T))
        return worst

    # --- gauging ---------------------------------------------------------------------------------------------------
    def build_gauging(self):
        """X[a] = generators for the a-th basis element of the symmetric matrices eta."""
        N = self.N
        self.sym = [(i, j) for i in range(N) for j in range(i, N)]
        self.X0 = np.zeros((len(self.sym), self.np, self.dim, self.dim))
        for a, (i, j) in enumerate(self.sym):
            eta = np.zeros((N, N))
            eta[i, j] = eta[j, i] = 1
            for c, (A, B) in enumerate(self.pairs):
                L = np.zeros((N, N))
                L[B, :] += eta[A, :]
                L[A, :] -= eta[B, :]
                self.X0[a, c] = self.sl(L)

    def coeff(self, eta):
        return np.array([eta[i, j] for (i, j) in self.sym])

    def X(self, eta, c=0.0):
        """embedding tensor as dim matrices; c is the dyonic parameter (N = 8 and eta^2 = 1 only)"""
        X = np.zeros((self.dim, self.dim, self.dim))
        X[:self.np] = np.tensordot(self.coeff(eta), self.X0, 1)
        if c:
            assert self.N == 8 and np.allclose(eta @ eta, np.eye(8)) and np.allclose(eta, np.diag(np.diag(eta)))
            e = np.diag(eta)
            for i, (A, B) in enumerate(self.pairs):
                X[28 + i] = c * e[A] * e[B] * X[i]
        return X

    def dress(self, X, g):
        gi = np.linalg.inv(g)
        T = np.einsum('ij,njk->nik', g, X, optimize=True)
        T = np.einsum('nik,kl->nil', T, gi, optimize=True)
        return np.tensordot(g, T, 1)

    def V_T(self, T):
        t = T.reshape(self.dim, -1)
        tt = T.transpose(0, 2, 1).reshape(self.dim, -1)
        return self.a * (np.sum(t * t) + self.k * np.sum(t * tt))

    def V_grad(self, T):
        """potential and its derivatives along the orthonormal noncompact generators, g -> exp(hY) g"""
        n = self.dim
        t = T.reshape(n, -1)
        tt = T.transpose(0, 2, 1).reshape(n, -1)
        A = t @ t.T + self.k * (t @ tt.T)
        B = np.einsum('mij,mkj->ik', T, T, optimize=True) - np.einsum('mji,mjk->ik', T, T, optimize=True)
        grad = 2 * self.a * np.tensordot(self.p, A + B, ([1, 2], [0, 1]))
        return self.a * np.trace(A), grad

    def fix_scale(self):
        self.a = 1.0
        v = self.V_T(self.X(np.eye(self.N)))
        self.a = (2 * self.N - self.N ** 2) / 4 / v

    def random_g(self, rng, size):
        """exp(Y1) exp(Y2) with random noncompact Y of canonical length size"""
        g = np.eye(self.dim)
        for _ in range(2):
            c = rng.normal(size=len(self.p))
            g = g @ expsym(np.tensordot(c * size / np.linalg.norm(c), self.p, 1))
        return g


def expsym(Y):
    w, U = np.linalg.eigh(Y)
    return (U * np.exp(w)) @ U.T


# --- geometry of the orbit, from the Taylor expansion of second order in the chart x^i = y^i - y0^i, i < N ----------------
def mul(*ts):
    r = ts[0]
    for t in ts[1:]:
        r = np.tensordot(r, t, 1)
    return r


def curvature_side(P, eta, xi, m):
    """Ric(X,X) + Hess phi(X,X) + dphi(X)^2/m, X = G^-1 xi, at the point with z = e^N.
    P[A,i,B,j] = <e^A ^ e^i, e^B ^ e^j> in the scalar matrix, i, j < N.  Works for floats and for exact fractions."""
    n = P.shape[1]
    N = n + 1
    z1 = eta[:, :n]                                                       # z_A = delta_AN + z1_Ak x^k + (1/2) z2_Akl x^k x^l
    z2 = -np.multiply.outer(eta[:, n], eta[:n, :n])
    P8 = P[:, :, n, :]                                                    # [A, i, j]
    g0 = P[n, :, n, :]
    a = np.tensordot(z1.T, P8, 1)                                         # [k, i, j]
    g1 = a + a.transpose(0, 2, 1)
    b = np.tensordot(z2, P8, ([0], [0]))                                  # [k, l, i, j]
    e = np.tensordot(z1.T, np.tensordot(z1.T, P, ([1], [2])), ([1], [1]))  # [k, l, i, j]
    g2 = b + b.transpose(0, 1, 3, 2) + e + e.transpose(1, 0, 2, 3)
    if g0.dtype == object:
        G = inv_exact(g0)
    else:
        G = np.linalg.inv(g0)
    # metric and its derivatives; d1[k,i,j] = d_k G_ij, d2[k,l,i,j]
    Gg = np.array([mul(G, g1[k]) for k in range(n)])                      # G g1_k
    d1 = np.array([-mul(Gg[k], G) for k in range(n)])
    d2 = np.array([[-mul(G, g2[k, l], G) + mul(Gg[k], Gg[l], G) + mul(Gg[l], Gg[k], G) for l in range(n)] for k in range(n)])
    half = _half(g0)
    low = half * (d1.transpose(1, 0, 2) + d1.transpose(1, 2, 0) - d1)     # low[m,i,j] = Gamma_{m,ij}
    Gam = np.tensordot(g0, low, 1)                                        # Gamma^m_ij
    X = mul(g0, xi)
    # Ric(X,X) = g^ik R_ijkl X^j X^l:
    # first (1/2)(d_j d_k g_il + d_i d_l g_jk - d_i d_k g_jl - d_j d_l g_ik) g^ik X^j X^l
    Xd2 = np.tensordot(X, d2, ([0], [0]))                                 # X^j d_j d_k g_il  -> [k, i, l]
    s1 = np.tensordot(Xd2, X, ([2], [0]))                                 # [k, i]
    term1 = np.sum(s1 * g0)
    term3 = np.sum(np.tensordot(np.tensordot(d2, X, ([3], [0])), X, ([2], [0])) * g0)
    term4 = np.sum(np.tensordot(X, Xd2, ([0], [0])) * g0)
    ric = half * (term1 + term1 - term3 - term4)
    # then g_mn (Gamma^m_jk Gamma^n_il - Gamma^m_jl Gamma^n_ik) g^ik X^j X^l
    XG = np.tensordot(Gam, X, ([1], [0]))                                 # Gamma^m_jk X^j -> [m, k]
    Xl = np.tensordot(low, X, ([2], [0]))                                 # Gamma_{m,il} X^l -> [m, i]
    ric = ric + np.sum(mul(XG, g0) * Xl)
    ric = ric - np.sum(mul(XG, X) * np.tensordot(low, g0, ([1, 2], [0, 1])))
    f1 = np.array([-half * np.trace(Gg[k]) + z1[n, k] for k in range(n)])
    f2 = np.array([[-half * (np.trace(mul(G, g2[k, l])) - np.trace(mul(Gg[k], Gg[l]))) + z2[n, k, l] - z1[n, k] * z1[n, l]
                    for l in range(n)] for k in range(n)])
    hess = mul(X, f2, X) - mul(f1, np.tensordot(np.tensordot(Gam, X, ([2], [0])), X, ([1], [0])))
    return ric + hess + mul(f1, X) ** 2 / m


def _half(a):
    if a.dtype == object:
        from fractions import Fraction
        return Fraction(1, 2)
    return 0.5


def inv_exact(A):
    from fractions import Fraction
    n = len(A)
    M = [[Fraction(A[i, j]) for j in range(n)] + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        q = M[c][c]
        M[c] = [v / q for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                q = M[r][c]
                M[r] = [v - q * w for v, w in zip(M[r], M[c])]
    out = np.empty((n, n), dtype=object)
    for i in range(n):
        for j in range(n):
            out[i, j] = M[i][n + j]
    return out


FAILS = []


def result(name, ok, remark=''):
    print(f"RESULT {name}: {'ok' if ok else 'FAIL'}  {remark}")
    if not ok:
        FAILS.append(name)
