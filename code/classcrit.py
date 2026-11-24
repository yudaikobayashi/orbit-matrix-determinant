# exact decision by the class group of Q(sqrt(-p)): d dbar = n^R solvable iff prod c_q^{2a_q-R e_q}=1 for some 0<=a_q<=R e_q
from sympy import factorint, n_order, sqrt_mod
from math import gcd, isqrt
import itertools
ts=lambda n: all(e%2==0 for q,e in factorint(n).items() if q%4==3)
def red(a,b,c):
    while True:
        if c<a: a,b,c=c,-b,a
        k=(a-b)//(2*a); b2=b+2*a*k; c=a*k*k+b*k+c; b=b2
        if a<=c: 
            if (a==c or b==-a) and b<0: b=-b
            return (a,b,c)
def egcd(a,b):
    if b==0: return (a,1,0)
    g,x,y=egcd(b,a%b); return (g,y,x-(a//b)*y)
def comp(f,g):
    (a1,b1,c1),(a2,b2,c2)=f,g; D=b1*b1-4*a1*c1; s=(b1+b2)//2
    g1,u,v=egcd(a1,a2); g2,x,y=egcd(g1,s); u,v,w=u*x,v*x,y   # u a1+v a2+w s=g2
    a=a1*a2//(g2*g2); b=(b2+2*(a2//g2)*( ( (s-b2)*v - c2*w ) ))%(2*a); c=(b*b-D)//(4*a); assert (b*b-D)%(4*a)==0
    return red(a,b,c)
def power(f,k,one):
    r=one
    while k:
        if k&1: r=comp(r,f)
        f=comp(f,f); k>>=1
    return r
def inv(f): return red(f[0],-f[1],f[2])
res=[];allidx=0
for n in range(6,1001):
    F=factorint(n)
    if len(F)==1 or (n%4 in(1,2) and not ts(n)): continue
    for p in factorint(n*n+n+1):
        if p<=n+1 or p%4!=3: continue
        R=(n*n+n+1)//p; g=p-1
        for q in F: g=gcd(g,n_order(q,p))
        if any(e%2 and n_order(q,p)%2==0 for q,e in F.items()) or (p-1)//g!=2: continue
        allidx+=1; one=red(1,1,(1+p)//4); target={one}; cls=[]
        for q,e in F.items():
            if (q==2 and p%8!=7) or (q>2 and sqrt_mod(-p,q) is None):
                assert R*e%2==0; continue   # inert, contributes q^(Re/2)
            if q==2: b=1
            else:
                b=sqrt_mod(-p,q); b=b if b%2 else q-b
            c=(b*b+p); assert c%(4*q)==0
            f=red(q,b,c//(4*q)); S=set(); base=power(inv(f),R*e,one); f2=comp(f,f); x=base
            for a in range(R*e+1):
                if x in S and a>0 and x==base: break
                S.add(x); x=comp(x,f2)
            target={comp(t,s) for t in target for s in S}
        res.append((n,p,R,one in target))
print("index-2 pairs not killed by parity:",allidx); ex=[r[:3] for r in res if not r[3]]
print("excluded",len(ex),ex); print("R>1:",[r for r in ex if r[2]>1]); print("not excluded",[r[:3] for r in res if r[3]])
