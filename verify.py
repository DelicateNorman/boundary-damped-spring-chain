"""All-mode interval checks for the nine examples in the note."""

from flint import ctx, arb, arb_poly

TABLE = {4: (602, 898, 1316), 6: (272, 600, 1184), 8: (153, 524, 1126)}
KINDS = ("uniform", "linear", "layer")


def poly(m, kind):
    N = m**3
    eps = arb(1) / m**4
    n = N // 2
    stiff = int((arb.pi() * m * m / 4 + arb(1) / 2).floor().unique_fmpz())
    if kind == "layer":
        k = [1 + eps * (j < stiff) for j in range(n)]
    elif kind == "linear":
        k = [1 + eps * (n - 1 - j) / (n - 1) for j in range(n)]
    elif kind == "uniform":
        k = [arb(1)] * n
    else:
        raise ValueError("unknown profile")
    x = arb_poly([0, 1])
    p, q = x * 0 + 1, x + 1
    for j in range(N - 1):
        p, q = q, x * q + k[j // 2] * p
    if q.degree() != N:
        raise ArithmeticError("degree")
    return q


def stable(p, r):
    # Shift by r toward the right. Strict left-half-plane test.
    y = p(arb_poly([-r, 1])).coeffs()[::-1]
    if len(y) != p.degree() + 1 or not y[0] > 0:
        raise ArithmeticError("leading coefficient")
    a, b = y[::2], y[1::2]
    for i in range(len(y) - 1):
        if b[0] < 0:
            return False
        if not b[0] > 0:
            raise ArithmeticError("uncertain pivot")
        factor = a[0] / b[0]
        c = [u - factor * v for u, v in zip(a[1:], b[1:])]
        if len(a) > len(b):
            c.append(a[-1])
        a, b = b, c
    return True


def check(p, m, lo, hi):
    if not (
        lo < hi
        and stable(p, arb(lo) / (1000 * m**7))
        and not stable(p, arb(hi) / (1000 * m**7))
    ):
        raise ValueError("unproved bracket")


if __name__ == "__main__":
    for m, line in TABLE.items():
        ctx.prec = 16 * m**3
        for kind, lo in zip(KINDS, line):
            p = poly(m, kind)
            check(p, m, lo, lo + 1)
            print("m", m, kind, lo, lo + 1, flush=True)
            if m == 4:
                for off in (-2, 2):
                    try:
                        check(p, m, lo + off, lo + 1 + off)
                    except ValueError as exc:
                        if str(exc) != "unproved bracket":
                            raise
                        print("rejected shift", off)
                    else:
                        raise ArithmeticError("accepted a wrong bracket")
