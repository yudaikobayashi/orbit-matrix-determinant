# Possible fixed structures of a collineation of prime order p of a projective plane of order n.
# f = number of fixed points (= number of fixed lines). Conditions used:
#   f = v (mod p), v = n^2+n+1; a fixed line carries = n+1 (mod p) fixed points; a fixed point lies on = n+1 (mod p) fixed lines.
# If the fixed points contain a quadrangle they form a subplane of order m, with m^2 = n or m^2 + m <= n (Bruck).
# Otherwise (and dually) the fixed points lie on a line l plus at most one point P off l; this gives the types:
#   none      f = 0
#   flag      k >= 1 fixed points on l, all fixed lines through one fixed point P on l (k fixed lines); k = 1 is a flag;
#             k = n+1 is an elation. Other fixed lines carry 1 fixed point, fixed points other than P lie on 1 fixed line.
#   antiflag  P not on l, k fixed points on l, fixed lines: l and the k lines PQ; k = 0 is an antiflag, k = n+1 a homology.
#   subplane  of order m.
import sys
from sympy import primerange
def configs(n, p):
    v = n * n + n + 1; c = lambda x: (x - (n + 1)) % p == 0; out = []
    if v % p == 0: out.append(("none", 0, v // p))
    for k in range(1, n + 2):          # flag type
        f = k
        ok = (f - v) % p == 0 and c(k) and (k == 1 or c(1))
        if ok: out.append((f"flag k={k}" + (" (elation)" if k == n + 1 else ""), f, (v - f) // p))
    for k in range(0, n + 2):          # antiflag type
        f = k + 1
        ok = (f - v) % p == 0 and c(k) and (k == 0 or c(2))
        if ok: out.append((f"antiflag k={k}" + (" (homology)" if k == n + 1 else ""), f, (v - f) // p))
    for m in range(2, n):
        if not (m * m == n or m * m + m <= n): continue
        f = m * m + m + 1
        if (f - v) % p == 0 and c(m + 1): out.append((f"subplane m={m}", f, (v - f) // p))
    return out
n = int(sys.argv[1])
for p in list(primerange(2, n + 2)) + [q for q in primerange(n + 2, n * n + n + 2) if (n * n + n + 1) % q == 0]:
    cs = configs(n, p)
    print(p, "; ".join(f"{t}: f={f}, orbits={r}" for t, f, r in cs) if cs else "none possible")
