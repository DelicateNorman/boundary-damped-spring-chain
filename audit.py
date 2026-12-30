"""Independent physical coordinates, followed by high-precision root refinement."""

import numpy as np
from scipy.linalg import eigvals
import mpmath as mp


def spectrum(k):
    n = len(k)
    jump = np.eye(n) - np.diag(np.ones(n - 1), 1)
    stiffness = jump.T @ (k[:, None] * jump)
    loss = np.zeros_like(stiffness)
    loss[0, 0] = 1
    return eigvals(np.block([[0 * loss, np.eye(n)], [-stiffness, -loss]]))


def determinant(s, k):
    # Determinants for the physical quadratic pencil, in mass coordinates.
    a, b = 1, s * s + s + k[0]
    for left, right in zip(k, k[1:]):
        a, b = b, (s * s + left + right) * b - left**2 * a
    return b


def cases(m):
    n = m**3 // 2
    h = mp.mpf(1) / m**4
    length = int(mp.nint(mp.pi * m * m / 4))
    return [
        [mp.mpf(1)] * n,
        [1 + h * (n - 1 - j) / (n - 1) for j in range(n)],
        [1 + h * (j < length) for j in range(n)],
    ]


if __name__ == "__main__":
    for m in (4, 6, 8):
        mp.mp.dps = 60
        for j in range(3):
            k = cases(m)[j]
            z = spectrum(np.array(k, float))
            x = z[np.argmax(z.real)]
            rate = -x.real * m**7
            a = mp.findroot(lambda t: determinant(t, k), mp.mpc(x), solver="mnewton")
            mp.mp.dps = 90
            k = cases(m)[j]
            b = mp.findroot(lambda t: determinant(t, k), a, solver="mnewton")
            if abs(a - b) > mp.mpf("1e-45") or abs(rate + b.real * m**7) > 1e-6:
                raise ArithmeticError("spectral mismatch")
            print(
                m,
                "scaled rate",
                mp.nstr(-b.real * m**7, 14),
                "frequency",
                mp.nstr(abs(b.imag), 12),
                flush=True,
            )
            mp.mp.dps = 60
