"""Deterministic floating-point diagnostics independent of the sector enumeration."""

import numpy as np
from itertools import product

rng = np.random.default_rng(90245)
eye = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Z = np.diag([1.0, -1.0])
P = [eye, X, 1j * X @ Z, Z]


def haar(n):
    a, b = rng.normal(size=(2, n, n))
    q, r = np.linalg.qr(a + 1j * b)
    z = r.diagonal()
    return q * (z / abs(z))


def at(n, u, i, k=1):
    return np.kron(np.eye(2**i), np.kron(u, np.eye(2 ** (n - i - k))))


def apply(r, u):
    return u @ r @ u.conj().T


def close(a, b):
    assert np.max(np.abs(a - b)) < 2e-12


def noise(g):
    h = np.sqrt(1 - g)
    K = [np.diag([1, h]), np.array([[0, np.sqrt(g)], [0, 0]])]
    w = np.array([(1 + h) ** 2, g, g, (1 - h) ** 2]) / 4
    return K, w


def gauges():
    count = 0
    for g in (0.001, 0.13, 0.39):
        K, w = noise(g)
        n = 4
        sites = [(0, 1), (0, 2), (1, 1), (1, 2)]
        for _ in range(3):
            gates = [
                np.kron(haar(4), haar(4)),
                at(n, haar(4), 1, 2),
                np.kron(haar(4), haar(4)),
            ]

            def calc(signs):
                r = np.zeros((16, 16), complex)
                r[0, 0] = 1
                for t, U in enumerate(gates):
                    r = apply(r, U)
                    for h, (layer, i) in enumerate(sites):
                        if layer != t:
                            continue
                        if signs is None:
                            r = sum(a * apply(r, at(n, p, i)) for p, a in zip(P, w))
                        else:
                            u = P[signs[h]]
                            r = sum(apply(r, at(n, u @ k @ u, i)) for k in K)
                return r.diagonal().real

            rows = np.array([calc(s) for s in product((0, 1), repeat=4)])
            ref = calc(None)
            close(ref, rows.mean(axis=0))
            close(
                ((rows - ref) ** 2).sum(1).mean(), (rows**2).sum(1).mean() - ref @ ref
            )
            assert abs(rows[0] - ref).sum() > 1e-7
            count += len(rows)
    print(
        "Kraus sign frames",
        count,
        "mean and variance pass; one fixed frame differs in all 9 tests",
    )


def info(p):
    # axes first bit, prefix, block, right
    def H(axes):
        a = p.sum(tuple(i for i in range(p.ndim) if i not in axes))
        return -(a * np.log2(a)).sum()

    return H((0, 1)) + H((1, 2)) - H((1,)) - H((0, 1, 2)), H((0, 1)) + H((1, 2, 3)) - H(
        (1,)
    ) - H((0, 1, 2, 3))


def signal(p):
    xy = p.sum(3)
    return xy - xy.sum(2, keepdims=True) * xy.sum(0, keepdims=True) / xy.sum(
        (0, 2), keepdims=True
    )


def cores():
    cases = 0
    for g in (0.002, 0.08, 0.32):
        _, w = noise(g)
        single = w[np.bitwise_xor.outer(np.arange(4), np.arange(4))]
        T = np.kron(single, single)
        R = np.linalg.inv(T)
        assert np.linalg.norm(R, np.inf) <= (1 - 2 * g) ** (-2) + 1e-11
        for _ in range(5):
            # Entangled input, two Pauli locations, then a gate on the right.
            a = haar(32)[:, 0].reshape(4, 8)
            U = haar(8)
            orbit = np.array(
                [
                    abs(a @ (U @ np.kron(np.kron(p, q), eye)).T) ** 2
                    for p, q in product(P, repeat=2)
                ]
            ).reshape(16, 2, 2, 4, 2)
            close(orbit.sum((3, 4)), orbit[0].sum((2, 3)))
            noisy = np.tensordot(T, orbit, axes=1)
            S = np.array([signal(p) for p in orbit])
            B = np.array([signal(p) for p in noisy])
            close(np.tensordot(R, B, axes=1), S)
            assert abs(S).sum() <= (1 - 2 * g) ** (-2) * abs(B).sum() + 1e-10
            assert abs(S - B).max() > 1e-8
            G, A = np.mean([info(p) for p in noisy], axis=0)
            G0, A0 = np.mean([info(p) for p in orbit], axis=0)
            assert A <= A0 + 2e-12 and G <= G0 + 2e-12
            cases += 1
    print(
        "two-location inverse and convexity:",
        cases,
        "orbits, 16 patterns each; dropping inverse always detected",
    )
    # Hidden fair bit F; Y = X xor F, Z = F. Independent smoothing for logs.
    p = np.full((2, 2, 1, 2, 2), 0.001)
    for x, f in product(range(2), repeat=2):
        p[f, x, 0, x ^ f, f] += 0.5
    p /= p.sum(axis=(1, 2, 3, 4), keepdims=True)
    G, A = info(p.mean(0))
    G0, A0 = np.mean([info(q) for q in p], axis=0)
    assert A - G > 0.9 and A0 - G0 < 0.02
    print(
        "counterexample to transferring the convexity bound past conditioning: gap > 0.88 bit"
    )


def suffix():
    # Noiseless trajectories suffice for the reordering check, since each Pauli
    # trajectory is itself a circuit. Test odd and even final layers.
    n = 8
    cases = 0
    saw_entangled = False
    for d, m in ((3, 6), (4, 5), (5, 6), (2, 7)):
        state = np.zeros(2**n, complex)
        state[0] = 1
        circ = []
        for t in range(1, d + 1):
            for i in range(1 - t % 2, n - 1, 2):
                circ.append((t, i, at(n, haar(4), i, 2)))

        def run(v, gates):
            for _, _, U in gates:
                v = U @ v
            return v

        expected = run(state, circ)
        cone = set(range(m, n))
        first = []
        later = []
        for op in reversed(circ):
            t, i, _ = op
            if cone.intersection([i, i + 1]):
                cone.update([i, i + 1])
                first.append(op)
            else:
                later.append(op)
        later.reverse()
        assert [(t, i) for t, i, U in later] == [
            (t, i) for t in range(1, d + 1) for i in range(1 - t % 2, m - d + t - 1, 2)
        ]
        early = run(state, reversed(first)).reshape(2**m, -1)
        for col, v in enumerate(early.T):
            p = np.vdot(v, v).real
            a = v / np.sqrt(p)
            close(a[2 ** (d - 1) :], 0)
            if d >= 3 and np.linalg.svd(a.reshape(-1, 2), compute_uv=False)[1] > 0.02:
                saw_entangled = True
            r = np.kron(a, np.eye(2 ** (n - m))[col])
            out = run(r, later).reshape(2**m, -1)[:, col]
            close(out * np.sqrt(p), expected.reshape(2**m, -1)[:, col])
            cases += 1
    assert saw_entangled
    print(
        "postselected suffix outcomes",
        cases,
        "both parities, entangled side input present",
    )


if __name__ == "__main__":
    gauges()
    cores()
    suffix()
