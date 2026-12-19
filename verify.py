"""Exact, stdlib-only verifier of the logit shared-reference growth witness.
All acceptance comparisons use Fraction or integer outward-rounded intervals.
Float conversions are presentation only. Numerical candidate discovery is not imported.
Run: py -3 -B verify.py
"""
from fractions import Fraction as Qf
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import json
import hashlib

P_BITS = 256
S = 1 << P_BITS

def require(test, label):
    if not test:
        raise ArithmeticError(label)

def cd(a, b):
    return -((-a) // b)

class Iv:
    __slots__ = ("lo", "hi")
    def __init__(self, x=0):
        q = Qf(x)
        self.lo = (q.numerator*S)//q.denominator
        self.hi = cd(q.numerator*S, q.denominator)
    @classmethod
    def raw(cls, lo, hi):
        require(lo <= hi, "invalid interval")
        obj = object.__new__(cls)
        obj.lo, obj.hi = lo, hi
        return obj
    @classmethod
    def from_bounds(cls, a, b):
        return cls.raw(cls(a).lo, cls(b).hi)
    def __add__(self, other):
        other = as_iv(other)
        return Iv.raw(self.lo+other.lo, self.hi+other.hi)
    __radd__ = __add__
    def __neg__(self):
        return Iv.raw(-self.hi, -self.lo)
    def __sub__(self, other):
        return self + -as_iv(other)
    def __rsub__(self, other):
        return as_iv(other) + -self
    def __mul__(self, other):
        other = as_iv(other)
        p = [self.lo*other.lo, self.lo*other.hi,
             self.hi*other.lo, self.hi*other.hi]
        return Iv.raw(min(p)//S, cd(max(p),S))
    __rmul__ = __mul__
    def recip(self):
        require(self.lo > 0 or self.hi < 0, "reciprocal includes zero")
        return Iv.raw(S*S//self.hi, cd(S*S,self.lo))
    def __truediv__(self, other):
        return self*as_iv(other).recip()
    def abs_upper(self):
        return Qf(max(abs(self.lo),abs(self.hi)),S)
    def upper(self):
        return Qf(self.hi,S)
    def mid(self):
        return Qf(self.lo+self.hi,2*S)

def as_iv(x):
    return x if isinstance(x,Iv) else Iv(x)

@lru_cache(maxsize=4096)
def exp_endpoint(x):
    x = Qf(x)
    if x < -200:
        # e > 2, hence e^x < 2^-200.
        return Iv.from_bounds(0,Qf(1,2**200))
    if x < 0:
        return exp_endpoint(-x).recip()
    if x == 0:
        return Iv(1)
    h = 0
    while x > Qf(1,2):
        x /= 2
        h += 1
    # Positive Taylor terms; remaining tail <= 2 times first omitted term.
    term = Qf(1)
    ss = term
    for j in range(1,97):
        term = term*x/j
        ss += term
    nxt = term*x/97
    v = Iv.from_bounds(ss,ss+2*nxt)
    for _ in range(h):
        v = v*v
    return v

def exp_iv(x):
    return Iv.raw(exp_endpoint(Qf(x.lo,S)).lo,
                  exp_endpoint(Qf(x.hi,S)).hi)

def inverse(A):
    n = len(A)
    W = [[Qf(v) for v in A[i]]+[Qf(int(i==j)) for j in range(n)]
         for i in range(n)]
    for i in range(n):
        p = next(j for j in range(i,n) if W[j][i])
        W[i], W[p] = W[p], W[i]
        t = W[i][i]
        W[i] = [x/t for x in W[i]]
        for j in range(n):
            if i != j:
                t = W[j][i]
                if t:
                    W[j] = [x-t*y for x,y in zip(W[j],W[i])]
    return [w[n:] for w in W]

def matvec(A,v):
    return [sum((a*b for a,b in zip(row,v)),Iv(0)) for row in A]

def matmul(A,B):
    return [[sum((a*b for a,b in zip(row,col)),Iv(0))
             for col in zip(*B)] for row in A]

def row_norm(A):
    return max(sum(v.abs_upper() for v in row) for row in A)

def FJ(box,C):
    k = len(C)
    n = 2*k
    eu = [exp_iv(x) for x in box[:k]]
    ev = [exp_iv(x) for x in box[k:]]
    f = [box[i]-sum((C[i][j]*ev[j] for j in range(k)),Iv(0))
         for i in range(k)]
    f += [box[k+i]-sum((C[i][j]*eu[j] for j in range(k)),Iv(0))
          for i in range(k)]
    jac = [[Iv(int(i==j)) if (i<k)==(j<k)
            else (-C[i][j-k]*ev[j-k] if i<k else -C[i-k][j]*eu[j])
            for j in range(n)] for i in range(n)]
    return f,jac,max(x.upper() for x in eu+ev)

def expand(records,k):
    unique = {}
    for rec in records:
        c = tuple(rec["center"])
        require(len(c)==2*k,"bad coordinate count")
        for perm in permutations(range(k)):
            u = tuple(c[i] for i in perm)
            v = tuple(c[k+i] for i in perm)
            for w in (u+v,v+u):
                key = tuple(int(x) for x in w)
                if key in unique:
                    require(unique[key]==rec["kind"],"ambiguous orbit")
                unique[key]=rec["kind"]
    return unique

def verify_module(mod,den,r):
    k=mod["dimension"]
    n=2*k
    C=[[Qf(mod["diagonal"] if i==j else mod["off_diagonal"])
        for j in range(k)] for i in range(k)]
    c_iv=[[Iv(x) for x in row] for row in C]
    zs=[([Qf(x,den) for x in z],label)
        for z,label in expand(mod["records"],k).items()]
    for i,(z,_) in enumerate(zs):
        for v,_ in zs[:i]:
            require(max(abs(x-y) for x,y in zip(z,v))>2*r,
                    "overlapping boxes")
    ka=be=inv=pmax=Qf(0)
    for z,label in zs:
        z0=[Iv(x) for x in z]
        box=[Iv.from_bounds(x-r,x+r) for x in z]
        f0,j0,_=FJ(z0,c_iv)
        _,jb,pm=FJ(box,c_iv)
        Yq=inverse([[v.mid() for v in row] for row in j0])
        Y=[[Iv(x) for x in row] for row in Yq]
        bnorm=max(x.abs_upper() for x in matvec(Y,f0))
        M=matmul(Y,jb)
        Knorm=row_norm([[Iv(int(i==j))-M[i][j]
                         for j in range(n)] for i in range(n)])
        yn=max(sum(abs(x) for x in row) for row in Yq)
        require(bnorm+Knorm*r<r,"module contraction failed: "+label)
        ka,be,inv,pmax=max(ka,Knorm),max(be,bnorm),max(inv,yn),max(pmax,pm)
    counts={}
    for _,label in zs:
        counts[label]=counts.get(label,0)+1
    return dict(count=len(zs),counts=counts,kappa=ka,beta=be,
                inverse_norm=inv,pmax=pmax,
                Cnorm=max(sum(abs(x) for x in row) for row in C))

def verify(data):
    require(data["schema"]=="logit-positive-module-rational-krawczyk-v1","schema")
    den=int(data["center_denominator"])
    r=Qf(data["radius"])
    require(r==Qf(1,10**8),"radius")
    require(len(data["modules"])==2,"module count")
    m3,m1=data["modules"]
    require(m3["dimension"]==3 and Qf(m3["diagonal"])==-8
            and Qf(m3["off_diagonal"])==Qf(1,1000),"3D coefficients")
    require(m1["dimension"]==1 and Qf(m1["diagonal"])==-8,"scalar coefficients")
    M3=verify_module(m3,den,r)
    M1=verify_module(m1,den,r)
    require(M3["counts"]=={"bounded":27,"escape":12},"39 boxes")
    require(M1["counts"]=={"scalar":3},"3 scalar boxes")
    # Conservative common bounds are exact rational acceptance checks.
    ka=Qf(1,250); be=Qf(1,10**39); inv=Qf(50000)
    pmax=Qf(10000); cnorm=Qf(9)
    for m in (M3,M1):
        for key,bnd in (("kappa",ka),("beta",be),("inverse_norm",inv),
                        ("pmax",pmax),("Cnorm",cnorm)):
            require(m[key]<bnd,"uniform bound "+key)
    # Any K>=1 nonreference coordinates. Take T=100+K, Q_T=floor(exp T).
    # eps=e^-T <=2^-T, K*eps<=2^-100, |Q_T eps-1|<=eps.
    # Both residual and row-sum derivative error <= (2+9)*10000*2^-100.
    etaT=Qf(1,2**100)
    require(pmax*etaT<Qf(1,2),"uniform positivity")
    err=(2+cnorm)*pmax*etaT
    universal_margin=r-(be+inv*err)-(ka+inv*err)*r
    require(universal_margin>0,"all-K perturbation bound")
    # Concrete K=9 witness with T=100, not an unspecified small parameter.
    require(data["bias"]==-100,"concrete bias")
    eps=exp_iv(Iv(data["bias"]))
    rho=eps*Iv(int(data["exp_scale_Q"]))
    eta=(rho-Iv(1)).abs_upper()
    t=eps.upper()*9*pmax
    require(t<Qf(1,2),"10x10 simplex interior")
    err10=2*t+eta*cnorm*pmax
    kappa10=ka+inv*err10
    beta10=be+inv*err10
    margin10=r-beta10-kappa10*r
    require(margin10>0,"10x10 product contraction")
    count=M3["count"]**3
    require(count==59319 and count>3**10,"break 3^n")
    # Presentation only: all decisions above are exact.
    def display(m):
        return {key:float(v) if isinstance(v,Qf) else v for key,v in m.items()}
    return dict(status="EXACT_RATIONAL_INTERVAL_PASS",module3=display(M3),
                scalar=display(M1),all_K_margin_lower=str(universal_margin),
                all_K_margin_lower_approx=float(universal_margin),
                concrete_actions=10,concrete_regular_lower=count,
                previous_growth_reference=3**10,
                concrete_margin_lower=str(margin10),
                concrete_margin_lower_approx=float(margin10),
                concrete_rho_error_upper=float(eta),
                exact_checks="integer/Fraction; float used only for display")

if __name__=="__main__":
    path=Path(__file__).with_name("centers.json")
    raw=path.read_bytes()
    result=verify(json.loads(raw))
    result["centers_sha256"]=hashlib.sha256(raw).hexdigest()
    result["verifier_sha256"]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    print(json.dumps(result,indent=2))
