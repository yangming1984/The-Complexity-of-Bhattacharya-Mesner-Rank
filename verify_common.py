"""Reproduce the cycle partitions and the two small common-basis Jacobian ranks."""
from itertools import product
from math import prod

def check(condition, *args):
    if not condition:
        raise ArithmeticError(args)

def check_cycles(d):
    r = d // 2
    labels = range(d)
    cells = set(product(labels, repeat=3))
    for l in range(r-1):
        for i,j,k in product(labels, repeat=3):
            J, K = (j-2*l) % d, (k-l) % d
            h = (j-i-2*l) % d
            base = int(K <= i) - int(K < J)
            offset = (-min(int(t <= i) - int(t < J) for t in labels)
                      if h in (0, 1, 2) else 2)
            on = ((h == 0 and K != i) or h == 1 or
                  (h == 2 and K == (i+1) % d))
            check((base + offset == 0) == on and base + offset >= 0, i,j,k,d,l)
            if on:
                cells.remove((i,j,k))
    Q = {(i,j,k) for i,j,k in product(labels,repeat=3)
         if ((j == (i-2) % d and k != (i+r-1) % d) or j == (i-1) % d or i == j == k)}
    check(cells == Q, "complement", d)
    for i in labels:
        for k in labels:
            corners = [((i+1)%d,(i-1)%d,k), (i,(i-1)%d,k), ((i+1)%d,i,k)]
            check(sum(v in Q for v in corners) == 3 - int(k == (i+r)%d), "ratio", d)
        check((i,i,i) in Q, "diagonal")

def check_witness():
    E = ((0,-2,-1,0),(-1,-2,1,1),(-2,-1,-1,1),(1,1,2,1))
    rows = ((26,-18,12,28),(16,5,-7,13),(1,-10,-8,-4),(46,-31,6,25))
    for (i,j), row in zip(product([0,1],[0,2]),rows):
        a,b,c,d=E[i]
        e,f,g,h=E[j]
        out=(a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
        check(all(11*out[k] == sum(row[t]*E[t][k] for t in range(4))
                  for k in range(4)), "coefficients")
    from fractions import Fraction
    ratios={Fraction(a*d,b*c) for a,b,c,d in zip(*rows)}
    check(len(ratios)==4 and all(ratios),"cube ratios")
    from itertools import permutations
    det=sum((-1)**sum(u>v for k,u in enumerate(p) for v in p[k+1:])
            *prod(E[i][p[i]] for i in range(4)) for p in permutations(range(4)))
    check(det==11,"determinant")

P = 65537

def matrices(n):
    h=2
    def entry():
        nonlocal h
        h=(1664525*h+1013904223) % (2**32)
        return ((h>>17) % 23) - 11
    d=n*n
    return [[entry() for u in range(d)] for i in range(d)]

def inverse(A):
    d=len(A)
    B=[row[:] + [int(i==j) for j in range(d)] for i,row in enumerate(A)]
    for j in range(d):
        k=next(i for i in range(j,d) if B[i][j] % P)
        B[k],B[j]=B[j],B[k]
        f=pow(B[j][j],-1,P)
        B[j]=[v*f % P for v in B[j]]
        for i in range(d):
            if i!=j:
                B[i]=[(a-B[i][j]*b) % P for a,b in zip(B[i],B[j])]
    return [row[d:] for row in B]

def table(n):
    A=matrices(n)
    dual=list(zip(*inverse(A)))
    d=n*n
    T={}
    for i,j in product(range(d),repeat=2):
        u=[sum(A[i][a*n+t]*A[j][t*n+b] for t in range(n))
           for a,b in product(range(n),repeat=2)]
        for k in range(d):
            T[i,j,k]=sum(a*b for a,b in zip(u,dual[k]))%P
    return T

def jacobian(n,axes):
    T=table(n)
    d=n*n
    D={}
    for i,j,k in product(*axes):
        row=[0]*(d*d)
        for a in range(d):
            row[d*a+i]+=T[a,j,k]
            row[d*a+j]+=T[i,a,k]
            row[d*k+a]-=T[i,j,a]
        inv=pow(T[i,j,k],-1,P)
        D[i,j,k]=[a*inv % P for a in row]
    for a,labels in enumerate(axes):
        E={}
        for key,row in D.items():
            if key[a] != labels[0]:
                prev=key[:a]+(labels[labels.index(key[a])-1],)+key[a+1:]
                E[key]=[(v-w)%P for v,w in zip(row,D[prev])]
        D=E
    pivots={}
    for row in D.values():
        for i,b in enumerate(row):
            v=row[i]
            if not v:
                continue
            if i in pivots:
                base=pivots[i]
                for j in range(i,len(row)):
                    row[j]=(row[j]-v*base[j])%P
            else:
                f=pow(v,-1,P)
                pivots[i]=[x*f%P for x in row]
                break
    check(len(pivots)==len(D),"differential",n)
    return len(pivots)

if __name__=="__main__":
    check_witness()
    for d in range(4,27,2):
        check_cycles(d)
    print("Cycle partitions and weights d=4,6,...,26; M2 determinant and four ratios OK")
    for n,axes,r in [(3,(range(5),range(4,9),[0,1,2,3,6]),64),
                     (5,(range(9),range(9,17),range(17,25)),392)]:
        check(jacobian(n,axes)==r,"rank",n)
        print(f"M{n} restricted differential mod {P}: rank {r} OK")
