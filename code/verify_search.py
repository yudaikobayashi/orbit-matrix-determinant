# independent re-check (no sympy) by direct search over y: pairs n<=1000 excluded by the index-2 criterion (only where the search is small, i.e. r <= 3)
def fac(m):
    f={};d=2
    while d*d<=m:
        while m%d==0: f[d]=f.get(d,0)+1; m//=d
        d+=1
    if m>1: f[m]=f.get(m,0)+1
    return f
def sub(q,p):
    s={1};x=q%p
    while x!=1: s.add(x); x=x*q%p
    return s
def sq(m):
    r=int(m**.5)
    while r*r>m: r-=1
    while (r+1)*(r+1)<=m: r+=1
    return r if r*r==m else -1
from math import isqrt
out=[]
for n in range(6,1001):
    f=fac(n)
    if len(f)==1: continue
    if n%4 in(1,2) and not any(sq(n-a*a)>=0 for a in range(isqrt(n)+1)): continue
    for p in fac(n*n+n+1):
        if p<=n+1 or p%4!=3: continue
        R=(n*n+n+1)//p
        G=None
        for q in f:
            s=sub(q,p); G=s if G is None else G&s
        if any(f[q]%2 and (p-1) in sub(q,p) for q in f): continue   # norm parity (R odd)
        if 2*len(G)!=p-1: continue
        N=4*n**R
        if isqrt(N//p)>5*10**6: continue
        if not any(isqrt(N-p*y*y)**2==N-p*y*y for y in range(isqrt(N//p)+1)): out.append((n,p,R))
print(len(out)); print(out)
