"""Count complement overlaps for normal 5x5 magic squares (pure Python).

Requires no third-party packages. Direct independent port of the C++ overlap count.
"""
from itertools import permutations
from time import perf_counter

FULL = (1 << 12) - 1
P = tuple(min(x, 26 - x) - 1 for x in range(26))

def main():
    t0 = perf_counter()
    rows = [[] for _ in range(4096)]
    values = [v for v in range(1, 26) if v != 13]
    for a in values:
        ka = P[a]
        for b in values:
            kb = P[b]
            if kb == ka:
                continue
            for c in values:
                kc = P[c]
                if kc == ka or kc == kb:
                    continue
                for d in values:
                    kd = P[d]
                    if kd == ka or kd == kb or kd == kc:
                        continue
                    e = 65 - a - b - c - d
                    if not 1 <= e <= 25 or e == 13:
                        continue
                    ke = P[e]
                    mask = (1 << ka) | (1 << kb) | (1 << kc) | (1 << kd)
                    if mask & (1 << ke):
                        continue
                    rows[mask | (1 << ke)].append((a, b, c, d, e))
    t1 = perf_counter()

    r = (4, 3, 2, 1, 0)
    s = (1, 0, 2, 4, 3)
    t = (3, 4, 2, 0, 1)
    ips, iqs = [], []
    for p in permutations(range(5)):
        is_s = all(p[r[i]] == s[p[i]] for i in range(5))
        is_t = all(p[r[i]] == t[p[i]] for i in range(5))
        if is_s or is_t:
            inv = tuple(p.index(i) for i in range(5))
            if is_s:
                ips.append(inv)
            if is_t:
                iqs.append(inv)
    assert len(ips) == len(iqs) == 8
    diag_offsets = [tuple(5 * ip[i] + iq[i] for i in range(5)) for ip in ips for iq in iqs]
    # Precompute row-pair combinations that can fill 10 complementary pairs.
    options = []
    for m1, r1 in enumerate(rows):
        if not r1:
            continue
        remaining = FULL ^ m1
        for a in range(12):
            if not remaining & (1 << a):
                continue
            for b in range(a + 1, 12):
                if not remaining & (1 << b):
                    continue
                m2 = remaining ^ (1 << a) ^ (1 << b)
                if rows[m2]:
                    options.append((r1, rows[m2], (1 << a) | (1 << b)))
    t2 = perf_counter()
    associated = 0
    hits = 0
    for first, second, missing_mask in options:
        for x in first:
            for y in second:
                z1 = 13 - x[0] - y[0] + x[4] + y[4]
                z2 = 13 - x[1] - y[1] + x[3] + y[3]
                if not (1 <= z1 <= 25 and z1 != 13 and 1 <= z2 <= 25 and z2 != 13):
                    continue
                kz1, kz2 = P[z1], P[z2]
                if kz1 == kz2 or (1 << kz1) | (1 << kz2) != missing_mask:
                    continue
                associated += 1
                A = [*x, *y, z1, z2, 13, 26-z2, 26-z1,
                     *(26 - y[4-i] for i in range(5)),
                     *(26 - x[4-i] for i in range(5))]
                for d in diag_offsets:
                    if A[d[0]] + A[d[1]] + A[d[2]] + A[d[3]] + A[d[4]] == 65:
                        hits += 1
    t3 = perf_counter()
    assert associated == 388352, associated
    assert hits == 497664, hits
    H = hits // 64
    fixed = 3 * associated + 2 * H
    total = 2202441792
    print(f"associated={associated}; H={H}; full orbits={(total + fixed)//64:,}")
    print(f"row generation {t1-t0:.3f}s; index setup {t2-t1:.3f}s; enumeration {t3-t2:.3f}s; total {t3-t0:.3f}s")

if __name__ == '__main__':
    main()
