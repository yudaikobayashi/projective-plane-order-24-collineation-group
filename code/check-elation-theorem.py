# Checks Theorem 1.2 and formula (3) of the paper in PG(2, 2^k), k = 2..5: normal form c(x,y) = log(x+y) on GF(2^k),
# rho x = x + s.  Checks (N1)-(N3), rho-invariance, that c(x, x+s) is constant, that x -> 2c(w,x) - c(x, x+s) is a
# bijection onto Z_{n-1} for every w, and that after subtracting the constant every row is a starter.
# Also checks the numbers used in the assembly (Section 7): orders of the primes p modulo 23.
def field(k):
    poly = {2: 7, 3: 11, 4: 19, 5: 37}[k]; n = 1 << k; log = {}; x = 1
    for i in range(n - 1):
        log[x] = i; x <<= 1
        if x & n: x ^= poly
    assert len(log) == n - 1
    return n, log
for k in (2, 3, 4, 5):
    n, log = field(k); g = n - 1; V = range(n)
    c = lambda x, y: log[x ^ y]
    for u in V:
        assert sorted(c(u, x) for x in V if x != u) == list(range(g))
        for w in V:
            if w != u:
                assert c(u, w) == c(w, u)
                assert sorted((c(u, x) - c(w, x)) % g for x in V if x not in (u, w)) == list(range(1, g))
    for s in range(1, n):
        e = {c(x, x ^ s) for x in V}; assert len(e) == 1; e = e.pop()
        for w in V:
            assert all(c(w ^ s, x ^ s) == c(w, x) for x in V if x != w)
            assert sorted((2 * c(w, x) - e) % g for x in V if x != w) == list(range(g))
            rest = [x for x in V if x not in (w, w ^ s)]
            assert sorted((c(w, x) - e) % g for x in rest) == list(range(1, g))
            assert sorted((c(w, x) - c(w, x ^ s)) % g for x in rest) == list(range(1, g))
    print(f"PG(2,{n}): Theorem 1.2 and formula (3) hold for all {n-1} elations")
def order(p):
    k, x = 1, p % 23
    while x != 1: x = x * p % 23; k += 1
    return k
print("orders modulo 23:", {p: order(p) for p in (2, 3, 5, 7, 11, 13, 17, 19, 601)})
