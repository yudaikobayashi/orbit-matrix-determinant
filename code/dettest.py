# numerical test of the determinant lemma on real planes (Singer subgroups of PG(2,q))
import itertools, random
from sympy import factorint, isprime, primitive_root, n_order
from math import gcd
def gf(q):
    (p0,m),=factorint(q).items(); return p0,m
def singer(q):
    # difference set from a primitive polynomial of degree 3 over F_q; F_q built as polynomials over F_p0
    p0,m=gf(q)
    N=3*m; Q=q**3-1
    fac=list(factorint(Q))
    # find primitive polynomial of degree 3m over F_p0
    def mulx(v,poly):
        c=v[-1]; w=[0]+v[:-1]; return [(a-c*b)%p0 for a,b in zip(w,poly)]
    def mul(a,b,poly):
        r=[0]*N; t=a[:]
        for c in b:
            if c: r=[(x+c*y)%p0 for x,y in zip(r,t)]
            t=mulx(t,poly)
        return r
    def pw(a,e,poly):
        r=[1]+[0]*(N-1)
        while e:
            if e&1: r=mul(r,a,poly)
            a=mul(a,a,poly); e>>=1
        return r
    one=[1]+[0]*(N-1); rnd=random.Random(1)
    while True:
        poly=[rnd.randrange(p0) for _ in range(N)]
        if not poly[0]: continue
        x=[0,1]+[0]*(N-2)
        if pw(x,Q,poly)!=one: continue
        if any(pw(x,Q//f,poly)==one for f in fac): continue
        break
    # points = F_{q^3}^*/F_q^*, index i mod v; line = trace-zero set of a F_q-linear functional. Use Tr_{q^3/q}(alpha^i)=0
    v=q*q+q+1; D=[]; a=one[:]; x=[0,1]+[0]*(N-2)
    for i in range(v):
        t1=pw(a,q,poly); t2=pw(t1,q,poly)
        if all((u+w+z)%p0==0 for u,w,z in zip(a,t1,t2)): D.append(i)
        a=mul(a,x,poly)
    assert len(D)==q+1 and len({(b-c)%v for b in D for c in D if b!=c})==v-1
    return v,D
def detmod(M,l):
    n=len(M); M=[r[:] for r in M]; d=1
    for c in range(n):
        pr=next((r for r in range(c,n) if M[r][c]%l),None)
        if pr is None: return 0
        if pr!=c: M[c],M[pr]=M[pr],M[c]; d=-d
        d=d*M[c][c]%l; iv=pow(M[c][c],-1,l)
        for r in range(c+1,n):
            f=M[r][c]*iv%l
            if f: M[r]=[(x-f*y)%l for x,y in zip(M[r],M[c])]
    return d%l
ok=bad=0
for q in (2,3,4,5,7,8,9,11,13,16,17,19,23,25,27,29,31,32):
    v,D=singer(q); S=set(D)
    for p in factorint(v):
        R=v//p
        if p==3 or R>140: continue
        n=q; l=p*10**6+1
        while not (isprime(l) and l%p==1): l+=p
        g=pow(primitive_root(l),(l-1)//p,l)
        pw=[pow(g,k,l) for k in range(p)]
        cells=[[ [k for k in range(p) if (a-b-k*R)%v in S] for b in range(R)] for a in range(R)]
        dets={}
        fs=[r for r in factorint(n) if r!=p]
        gg=p-1
        for r in fs: gg=gcd(gg,n_order(r%p,p))
        h=pow(primitive_root(p),(p-1)//gg,p); G0=[pow(h,i,p) for i in range(gg)]
        def d(s):
            if s not in dets: dets[s]=detmod([[sum(pw[k*s%p] for k in c)%l for c in row] for row in cells],l)
            return dets[s]
        # d dbar = n^R
        t1=d(1)*d(p-1)%l==pow(n,R,l)
        # exists j with zeta^j d fixed up to sign by G0
        if gg==1: t2=True; js=[0]
        else:
            js=[j for j in range(p) if all(pw[j*s%p]*d(s)%l in (pw[j]*d(1)%l,(-pw[j]*d(1))%l) for s in G0)]
            t2=len(js)==1
            if t2 and gg%2==1: t2=all(pw[js[0]*s%p]*d(s)%l==pw[js[0]]*d(1)%l for s in G0)
        print(q,"p",p,"R",R,"|G0|",gg,"index",(p-1)//gg,"dd=n^R",t1,"fixed",t2); ok+=t1 and t2; bad+=not(t1 and t2)
print("ok",ok,"bad",bad)
