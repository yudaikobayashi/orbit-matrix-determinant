# Determinant criterion (index-2 case) applied to ALL prime-order collineations with fixed points, not only p > n+1.
# For each n (not a prime power, not excluded by Bruck-Ryser), odd prime p not dividing n, each possible fixed
# configuration (fixed_configs.configs) with r point orbits of length p: if G0 has index 2 and odd order and
# norm parity does not already kill it, decide whether d dbar = n^r has a solution in Q(sqrt(-p)) (class group).
import sys
sys.argv = ['x', '2']
exec(open('fixed_configs.py').read().split('n = int(sys.argv[1])')[0])
src = open('classcrit.py').read()
exec(src.split('res=[];allidx=0')[0])
from sympy import factorint, n_order, sqrt_mod, primerange
from math import gcd
def solvable(n, p, R):
    F = factorint(n); one = red(1, 1, (1 + p) // 4); target = {one}
    for q, e in F.items():
        if (q == 2 and p % 8 != 7) or (q > 2 and sqrt_mod(-p, q) is None):
            if R * e % 2: return False
            continue
        if q == 2: b = 1
        else:
            b = sqrt_mod(-p, q); b = b if b % 2 else q - b
        c = b * b + p; f = red(q, b, c // (4 * q)); S = set(); base = power(inv(f), R * e, one); f2 = comp(f, f); x = base
        for a in range(R * e + 1):
            if x in S and a > 0 and x == base: break
            S.add(x); x = comp(x, f2)
        target = {comp(t, s) for t in target for s in S}
    return one in target
N = 100
for n in range(6, N + 1):
    F = factorint(n)
    if len(F) == 1 or (n % 4 in (1, 2) and not ts(n)): continue
    for p in primerange(3, n * n + n + 2):
        if n % p == 0 or p % 4 != 3: continue
        g = p - 1
        for q in F: g = gcd(g, n_order(q, p))
        if (p - 1) // g != 2 or g % 2 == 0: continue
        for t, f, r in configs(n, p):
            if r % 2 == 0: continue
            if any(e * r % 2 and n_order(q, p) % 2 == 0 for q, e in F.items()): print(n, p, t, 'r', r, 'parity'); continue
            print(n, p, t, 'r', r, 'determinant:', 'solvable' if solvable(n, p, r) else 'EXCLUDED')
