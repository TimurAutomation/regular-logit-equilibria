"""Independent combinatorial replay via all ordinary Nash subgames.
Uses only integer determinants and exact fractions; no directed verifier import.
"""
import json
from itertools import combinations, permutations
from collections import Counter
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import hashlib

def require(x,msg):
    if not x:raise ArithmeticError(msg)

def det(A):
    if len(A)==0:return 1
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in A[1:]]) for j,x in enumerate(A[0]))

def solve(A):
    d=det(A)
    if not d:return None
    return tuple(Q(det([[1 if j==c else x for j,x in enumerate(row)] for row in A]),d) for c in range(len(A)))

def sets(I):
    I=tuple(I)
    for k in range(1,len(I)+1):yield from combinations(I,k)

def subsets_pair(k):
    for S in sets(range(k)):
        for T in sets(i for i in range(k) if i not in S):yield S,T

def generic(W,Z):
    counts=Counter()
    for P,T in subsets_pair(len(W)):
        A=[[W[i][j] for j in T] for i in P]
        B=[[Z[j][i] for i in P] for j in T]
        if len(P)!=len(T):
            M=A if len(P)>len(T) else B
            p=len(M[0])+1
            require(any(det([M[i]+[1] for i in I]) for I in combinations(range(len(M)),p)),'overdetermined generic minor')
            counts['unbalanced']+=1
            continue
        v,u=solve(A),solve(B)
        require(v is not None and u is not None,'cross determinant')
        counts['balanced']+=1
        if min(u+v)>0:
            counts['positive']+=1
            for i in range(len(W)):
                if i not in P and i not in T:
                    require(sum(W[i][j]*x for j,x in zip(T,v))!=1,'row tie')
                    require(sum(Z[i][j]*x for j,x in zip(P,u))!=1,'column tie')
    return dict(counts)

def V(d,h):
    t=d//2
    if d%2:return 2*comb(h-t-1,t)
    return comb(h-t,t)+comb(h-t-1,t-1)

def upper(k):
    return 3**k+sum(comb(k,s)*comb(k-s,t)*(min(V(s,s+t),V(t,s+t))-1)
                    for s in range(1,k) for t in range(1,k-s+1))
def subgames(W,Z):
    groups=Counter();tot=0;rows=[]
    for S,T in subsets_pair(len(W)):
        count=0
        for p in range(1,min(len(S),len(T))+1):
            for P in combinations(S,p):
                for R in combinations(T,p):
                    A=[[W[i][j] for j in R] for i in P]
                    B=[[Z[j][i] for i in P] for j in R]
                    u,v=solve(B),solve(A)
                    if u is None or v is None or min(u+v)<=0:continue
                    if any(sum(W[i][j]*x for j,x in zip(R,v))>=1 for i in S if i not in P):continue
                    if any(sum(Z[j][i]*x for i,x in zip(P,u))>=1 for j in T if j not in R):continue
                    count+=1
        require(count<=min(V(len(S),len(S)+len(T)),V(len(T),len(S)+len(T)))-1,'polytope bound')
        require(count>=1,'nondegenerate subgame equilibrium')
        groups[str(len(S))+','+str(len(T))]+=count
        rows.append({'S':S,'T':T,'nash':count})
        tot+=count
    return tot,dict(groups),rows

if __name__=='__main__':
    root=Path(__file__).parent
    data=json.loads((root/'directed-graph-witness.json').read_bytes())
    W,Z=data['C'],data['D']
    g=generic(W,Z)
    require(g=={'balanced':140,'positive':95,'unbalanced':462},'generic coverage')
    n,groups,rows=subgames(W,Z)
    require(n==1076 and len(rows)==602,'subgame equality')
    bad=[[int(i!=j) for j in range(6)] for i in range(6)]
    try:generic(bad,bad)
    except ArithmeticError:rejected=True
    else:raise ArithmeticError('degenerate control accepted')
    result={'status':'INDEPENDENT_SUBGAME_PASS','subgames':len(rows),'generic':g,
            'escape_by_nash_sum':n,'baseline':3**6,'total':3**6+n,
            'finite_class_upper_6':upper(6),'upper_by_size':{k:upper(k) for k in range(1,11)},
            'degenerate_control_rejected':rejected,'subgames_by_dimensions':groups,
            'input_sha256':hashlib.sha256((root/'directed-graph-witness.json').read_bytes()).hexdigest(),
            'records':rows}
    (root/'verified-directed-subgames.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ('records','subgames_by_dimensions')},indent=2))
