# Sigma(X), X <= 2**62 - 1: strip prime factors below 1000 with one
# primorial gcd, exact Miller-Rabin below 2**64, Pollard-Brent for
# the rest (squares via isqrt), sigma assembled multiplicatively.
from math import gcd, isqrt, prod
from os import environ, listdir, path

P = [i for i in range(2, 1000) if all(i % p for p in range(2, int(i ** .5) + 1))]
R = prod(P)


def prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if not a:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    c = 2
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            # Teleporting snapshot: compare every step of the block
            # against x, with no separate advance phase.
            x = y
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(64, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g < n:
            return g
        c += 1


def fac(n, f):
    g = gcd(n, R)
    if g > 1:
        for p in P:
            if g == 1:
                break
            if p * p > g:
                p, g = g, 1
            elif g % p:
                continue
            else:
                g //= p
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            f[p] = f.get(p, 0) + e
    if n == 1:
        return
    if prime(n):
        f[n] = f.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        fac(r, sub)
        for p, e in sub.items():
            f[p] = f.get(p, 0) + 2 * e
        return
    d = rho(n)
    fac(d, f)
    fac(n // d, f)


def sigma(n):
    f = {}
    fac(n, f)
    return prod((p ** (e + 1) - 1) // (p - 1) for p, e in f.items())


in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
name = sorted(f for f in listdir(in_dir) if f.endswith(".in"))[0]
with open(path.join(in_dir, name), "rb") as fh:
    data = fh.read().split()
cache = {}
answers = []
for token in data[1:1 + int(data[0])]:
    x = int(token)
    if x not in cache:
        cache[x] = sigma(x)
    answers.append(str(cache[x]))
with open(path.join(out_dir, name[:-3] + ".out"), "w") as fh:
    fh.write("\n".join(answers) + "\n")
