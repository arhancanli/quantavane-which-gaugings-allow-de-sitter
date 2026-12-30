"""Checks of the slope bounds, of their sharpness and of the table of critical points.

Part A (exact, fractions): the constants of the proofs, the sharp case, the critical points on SL(N)/SO(N).
Part B (floating point): |grad V| / V at random points of the whole scalar manifold (70, 42, 14 scalars), also close to the points
where the bound is almost reached, for all groups SO(p,q) with p = N-1 and p = N-2; the known de Sitter points as controls.
Part C (floating point): the group SO(6,2) with the dyonic parameter c = 0.65 has a critical point with V > 0.  So the restriction to
c = 0 is needed.  This uses the superpotential of the truncation to three complex scalars (A. Guarino, arXiv:1508.05055).
usage: python3 slopes.py [SEED]"""
import math
import sys
from fractions import Fraction as Fr
import numpy as np
from lib import DIM, FAILS, Theory, cd, expsym, result

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1


# --- part A -------------------------------------------------------------------------------------------------------------
def slice_data(ev):
    """V and |grad V|^2 (N-1 scalars and more, on SL(N)/SO(N)) for the dressed matrix diag(ev); det need not be 1: both are
    homogeneous in ev, of degree 2 and 4"""
    N, T = len(ev), sum(ev)
    W = [2 * x * x - x * T for x in ev]
    tr = sum(W)
    return tr / 4, sum(w * w for w in W) - tr * tr / N


def part_a():
    for N, d in DIM.items():
        m, c2 = d + N - 3, Fr(4, (d - 1) * (d - 2))
        ok = Fr((N - 2) ** 2, m) == N - 4 and Fr(1, 2 * (d - 2)) + Fr(2, N) == Fr(1, 2)
        ok &= Fr(1, N - 2) - Fr(1, m) == Fr(d - 1, (N - 2) * m) and Fr(2 * (N - 2), N) == Fr(d - 1, d - 2)
        ok &= Fr(2, d - 2) ** 2 == Fr(d - 1, d - 2) * c2
        result(f'constants, d = {d}, N = {N}', ok, f'm = {m}, c_d = {cd(N):.6f}')
        p = N - 2
        ok = Fr(4, p) + 2 - Fr(16, N) == c2
        r = []
        for k in (2, 4, 6):
            x = Fr(1, 10 ** k)
            V, g2 = slice_data([x] * p + [Fr(-1)] * 2)
            ok &= V > 0 and 0 < g2 / V ** 2 - c2 < 10 * x
            r.append(math.sqrt(g2 / V ** 2))
        result(f'sharp for SO({p},2), d = {d}', ok, f'|grad V|/V = {r[0]:.6f}, {r[1]:.6f}, {r[2]:.6f} -> {cd(N):.6f}')
        r = []
        for a in (1, 100, 10000):
            V, g2 = slice_data([Fr(1, 10 ** 9)] * (N - 3) + [Fr(a)] * 2 + [Fr(-1)])
            r.append(math.sqrt(g2 / V ** 2))
        lim = 4 * math.sqrt(3 / 8 - 1 / N)
        result(f'SO({N - 1},1), d = {d}: V > 0 occurs, slopes along a family', abs(r[2] - lim) < 1e-3 and lim > cd(N),
               f'{r[0]:.4f}, {r[1]:.4f}, {r[2]:.4f} -> {lim:.4f}')
        # critical points on SL(N)/SO(N): eigenvalues a (p times) and -b (q times), (p-2) a = (q-2) b, a, b > 0
        found = [(p, N - p) for p in range(N - 1, (N - 1) // 2, -1)
                 if (p > 2 and N - p > 2) or (p == 2 and N - p == 2)]
        ok = True
        for p, q in found:
            ev = [Fr(q - 2)] * p + [Fr(-(p - 2))] * q
            V, g2 = slice_data(ev)
            ok &= g2 == 0 and V > 0
        result(f'critical points of SO(p,q), q > 0, on SL({N})/SO({N})', ok and found == {8: [(5, 3), (4, 4)], 6: [(3, 3)], 5: []}[N],
               f'{found}, all with V > 0' if found else 'none')


# --- part B -------------------------------------------------------------------------------------------------------------
class Seven:
    """d = 7: SL(5), 14 scalars; same interface as lib.Theory"""
    N, d, dim = 5, 7, 5

    def __init__(self):
        b = [np.outer(np.eye(5)[i], np.eye(5)[j]) for i in range(5) for j in range(i, 5)]
        b = [(x + x.T) / 2 - np.trace(x) * np.eye(5) / 5 for x in b]
        u, s, vt = np.linalg.svd(np.array(b).reshape(15, 25), full_matrices=False)
        self.p = vt[:14].reshape(14, 5, 5)

    def sl(self, L):
        return L

    def X(self, eta):
        return eta

    def dress(self, eta, g):
        h = np.linalg.inv(g)
        return h.T @ eta @ h

    def V_grad(self, S):
        t = np.trace(S)
        return (2 * np.trace(S @ S) - t * t) / 4, -np.tensordot(self.p, 2 * S @ S - t * S, 2)

    random_g = Theory.random_g


def diag_point(T, ev):
    """g with dressed matrix proportional to diag(ev), and the sign matrix eta"""
    ev = np.array(ev, float)
    a = -np.log(np.abs(ev)) / 2
    a -= a.mean()
    return T.sl(np.diag(a)), np.diag(np.sign(ev))


def part_b():
    rng = np.random.default_rng(seed)
    for T in (Theory(8), Theory(6), Seven()):
        N, c = T.N, cd(T.N)
        # gradient against differences
        g = T.random_g(rng, 0.7)
        X = T.X(np.diag([1.0] * (N - 2) + [-1.0] * 2))
        V, G = T.V_grad(T.dress(X, g))
        co = rng.normal(size=len(T.p))
        Y = np.tensordot(co, T.p, 1)
        h = 1e-4
        num = (T.V_grad(T.dress(X, expsym(h * Y) @ g))[0] - T.V_grad(T.dress(X, expsym(-h * Y) @ g))[0]) / (2 * h)
        result(f'gradient, d = {T.d}', abs(num - co @ G) < 1e-5 * (1 + abs(num)), f'{num:.8f} {co @ G:.8f}')
        for q in (1, 2):
            low, npos, close = math.inf, 0, math.inf
            for trial in range(60):
                eta = np.diag([1.0] * (N - q) + [-1.0] * q)
                V, G = T.V_grad(T.dress(T.X(eta), T.random_g(rng, rng.uniform(0.3, 2.5))))
                if V > 0:
                    npos += 1
                    low = min(low, np.linalg.norm(G) / V)
            for x in (0.1, 0.01, 0.001):                                  # near the family that reaches the bound for q = 2
                for eps in (0, x, x, x ** 0.5, x ** 0.5):
                    ev = [x] * (N - 2) + ([-1, -1] if q == 2 else [1, -1])
                    Y, eta = diag_point(T, ev)
                    co = rng.normal(size=len(T.p))
                    g = expsym(np.tensordot(co * eps / np.linalg.norm(co), T.p, 1)) @ expsym(Y)
                    V, G = T.V_grad(T.dress(T.X(eta), g))
                    if V > 0:
                        npos += 1
                        close = min(close, np.linalg.norm(G) / V)
            result(f'SO({N - q},{q}), d = {T.d}, {len(T.p)} scalars', min(low, close) > c and npos > 10,
                   f'{npos} points with V > 0, smallest |grad V|/V = {low:.4f} (random), {close:.6f} (near the limit), bound {c:.6f}')
        for p, q in {8: [(5, 3), (4, 4)], 6: [(3, 3)], 5: []}[N]:
            Y, eta = diag_point(T, [q - 2] * p + [-(p - 2)] * q)
            V, G = T.V_grad(T.dress(T.X(eta), expsym(Y)))
            result(f'  control: SO({p},{q}), d = {T.d}', V > 0 and np.linalg.norm(G) < 1e-9 * V,
                   f'critical in all {len(T.p)} scalars, V = {V:.6f} > 0, so the bound fails here')
        if N > 5:
            V, G = T.V_grad(T.dress(T.X(np.eye(N)), np.eye(T.dim)))
            result(f'  round sphere, d = {T.d}', abs(V - N * (2 - N) / 4) < 1e-9 and np.linalg.norm(G) < 1e-9, f'V = {V:.6f}')


# --- part C -------------------------------------------------------------------------------------------------------------
NN = np.array([3.0, 1.0, 3.0])                                            # K = -3 log(2 Im t) - log(2 Im u) - 3 log(2 Im v)


def W(s, p, c):
    t, u, v = s
    a, b, d, e = p
    w = a * t ** 3 + 3 * b * t * v ** 2 + 3 * d * t * u * v + e * t ** 3 * u * v ** 3
    w += c * (a * u * v ** 3 + 3 * b * t ** 2 * u * v + 3 * d * t ** 2 * v ** 2 + e)
    wt = 3 * a * t ** 2 + 3 * b * v ** 2 + 3 * d * u * v + 3 * e * t ** 2 * u * v ** 3 + c * (6 * b * t * u * v + 6 * d * t * v ** 2)
    wu = 3 * d * t * v + e * t ** 3 * v ** 3 + c * (a * v ** 3 + 3 * b * t ** 2 * v)
    wv = 6 * b * t * v + 3 * d * t * u + 3 * e * t ** 3 * u * v ** 2 + c * (3 * a * u * v ** 2 + 3 * b * t ** 2 * u + 6 * d * t ** 2 * v)
    return w, np.array([wt, wu, wv])


def V3(q, p, c):
    x, y = q[:3], q[3:]
    s = x + 1j * y
    w, dw = W(s, p, c)
    D = dw - NN / (s - s.conj()) * w                                      # D_i W = d_i W + K_i W
    return float((np.sum(4 * y ** 2 / NN * np.abs(D) ** 2) - 3 * abs(w) ** 2) / np.prod((2 * y) ** NN)) * 2


def derivs(q, p, c, h=2e-3):
    """gradient and second derivatives in x_i, log y_i, by differences of eighth order (gradient) and fourth order"""
    def f(r):
        return V3(np.concatenate([r[:3], np.exp(r[3:])]), p, c)
    r0 = np.concatenate([q[:3], np.log(q[3:])])
    w8 = {1: 4 / 5, 2: -1 / 5, 3: 4 / 105, 4: -1 / 280}

    def gr(r):
        g = np.zeros(6)
        for i in range(6):
            e = np.zeros(6)
            e[i] = h
            g[i] = sum(w * (f(r + k * e) - f(r - k * e)) for k, w in w8.items()) / h
        return g
    H = np.zeros((6, 6))
    for i in range(6):
        e = np.zeros(6)
        e[i] = h
        H[i] = (8 * (gr(r0 + e) - gr(r0 - e)) - (gr(r0 + 2 * e) - gr(r0 - 2 * e))) / (12 * h)
    return gr(r0), (H + H.T) / 2


def part_c():
    so8, so44, so62 = (2, 2, 2, 2), (2, 2, -2, -2), (-2, 2, 2, -2)
    one = np.array([0, 0, 0, 1.0, 1, 1])
    ok = all(abs(V3(one, so8, c) + 12 * (1 + c * c)) < 1e-9 and abs(V3(one, so44, c) - 4 * (1 + c * c)) < 1e-9
             and abs(V3(one, so62, c)) < 1e-9 for c in (0, 0.65, 1))
    result('three complex scalars: scale', ok, 'V = -12, 4, 0 times 1+c^2 at the origin for SO(8), SO(4,4), SO(6,2)')
    for c, q in ((0.9, (-0.7919, -0.9778, 0.6343, 0.3816, 0.2094, 0.7731)), (0.65, (-0.4589, -0.6416, 1.0899, 0.4546, 0.0058, 1.0999))):
        q = np.array(q)
        for _ in range(12):
            g, H = derivs(q, so62, c)
            s = np.linalg.solve(H, -g)
            s *= min(1, 0.3 / np.linalg.norm(s))
            q = np.concatenate([q[:3] + s[:3], q[3:] * np.exp(s[3:])])
        g, H = derivs(q, so62, c)
        V = V3(q, so62, c)
        y = q[3:]
        slope = math.sqrt(np.sum(2 / NN * ((y * g[:3]) ** 2 + g[3:] ** 2)))
        det = np.linalg.eigvalsh(H)
        result(f'SO(6,2), c = {c}: critical point with V > 0', V > 0.01 and slope < 1e-6 * V,
               f'V = {V:.6f}, |grad V|/V = {slope / V:.1e}, t,u,v = ' + ', '.join(f'{a:.5f}{b:+.5f}i' for a, b in zip(q[:3], y))
               + f', lowest second derivative {det[0]:.2f}')


if __name__ == '__main__':
    part_a()
    part_b()
    part_c()
    print('all checks passed' if not FAILS else f'{len(FAILS)} checks FAILED')
    sys.exit(1 if FAILS else 0)
