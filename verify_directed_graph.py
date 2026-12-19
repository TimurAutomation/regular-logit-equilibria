"""Exact support-count certificate. No numerical nonlinear solver.
The analytic lifting theorem in DIRECTED-GRAPH-MODULES.md is essential:
this checker alone certifies the finite hypotheses, not a global upper.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from collections import Counter
import json
from pathlib import Path
import hashlib

def require(test,label):
    if not test: raise ArithmeticError(label)

def solve_inverse(A):
    n=len(A)
    W=[[Q(x) for x in row]+[Q(int(i==j)) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        p=next((j for j in range(i,n) if W[j][i]),None)
        if p is None:return None,None
        W[i],W[p]=W[p],W[i];z=W[i][i];W[i]=[x/z for x in W[i]]
        for j in range(n):
            if j!=i:
                z=W[j][i];W[j]=[x-z*y for x,y in zip(W[j],W[i])]
    Y=[row[n:] for row in W]
    return [sum(row) for row in Y],max(sum(abs(x) for x in row) for row in Y)

def det(A):
    n=len(A);ans=0
    for p in permutations(range(n)):
        z=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        for i,j in enumerate(p):z*=A[i][j]
        ans+=z
    return ans

def cramer(A):
    d=det(A)
    if not d:return None
    return [Q(det([[1 if j==k else x for j,x in enumerate(row)] for row in A]),d)
            for k in range(len(A))]

def cert(C,D,expected):
    k=len(C)
    require(k==6 and len(D)==k and all(len(row)==k for X in (C,D) for row in X),'shape')
    require(all(type(x)==int and (x==0 if i==j else x>0) for X in (C,D) for i,row in enumerate(X) for j,x in enumerate(row)),'positive off-diagonal')
    total=3**k;stats=Counter();skips=Counter();records=[];invmax=Q(0);pos=[];fields=[];gaps=[]
    tested=0
    for s in range(1,k//2+1):
        for P in combinations(range(k),s):
            for T in combinations([i for i in range(k) if i not in P],s):
                tested+=1
                A=[[C[i][j] for j in T] for i in P]
                B=[[D[i][j] for j in P] for i in T]
                v,iv=solve_inverse(A);u,iu=solve_inverse(B)
                require(v==cramer(A) and u==cramer(B),'independent Cramer mismatch')
                if u is None or v is None:skips['singular']+=1;continue
                if min(u+v)<=0:skips['not_positive']+=1;continue
                require(all(sum(C[i][j]*x for j,x in zip(T,v))==1 for i in P),'C cross equation')
                require(all(sum(D[i][j]*x for j,x in zip(P,u))==1 for i in T),'D cross equation')
                I=[i for i in range(k) if i not in P+T]
                a=[sum(C[i][j]*x for j,x in zip(T,v)) for i in I]
                b=[sum(D[i][j]*x for j,x in zip(P,u)) for i in I]
                require(all(x>0 for x in a+b),'inactive field positivity')
                w=1
                for x,y in zip(a,b):w*=1+int(x<1)+int(y<1)
                total+=w;stats[s]+=w
                invmax=max(invmax,iv,iu);pos+=u+v;fields+=a+b
                gaps += [1-x for x in a+b if x<1]
                records.append(dict(P=P,Q=T,u=list(map(str,u)),v=list(map(str,v)),inactive=I,
                                    alpha=list(map(str,a)),beta=list(map(str,b)),count=w))
    require(tested==140 and len(records)+sum(skips.values())==tested,'coverage')
    require(total==expected,'expected count')
    require(total*10**(6*6)>3489363**6 if total==1805 else total*10**(6*6)>3477666**6,'growth rate')
    return dict(dimension=k,bounded=3**k,escape=total-3**k,total=total,by_size=dict(stats),skips=dict(skips),
                tested=tested,active_pairs=len(records),min_active=str(min(pos)),max_active=str(max(pos)),
                min_inactive_field=str(min(fields)),max_inactive_field=str(max(fields)),
                min_subcritical_gap=str(min(gaps)),max_cross_inverse_row_norm=str(invmax),
                matrix_max_row_sum=max(sum(row) for X in (C,D) for row in X),records=records)

if __name__=='__main__':
    root=Path(__file__).parent
    data=json.loads((root/'directed-graph-witness.json').read_bytes())
    a=cert(data['C'],data['D'],data['count'])
    old=data['intermediate_1769']
    b=cert(old['C'],old['D'],old['count'])
    require(a['by_size']=={1:822,2:237,3:17} and a['active_pairs']==95,'final witness count')
    require(a['total']==1805 and b['total']==1769,'two retained witnesses')
    try:cert(data['C'],data['D'],1806)
    except ArithmeticError:wrong=True
    else:raise ArithmeticError('bad count accepted')
    result={'status':'EXACT_SUPPORT_PASS','final':a,'intermediate':b,'wrong_count_rejected':wrong,
            'arithmetic':'Fraction Gaussian elimination and independent integer determinant Cramer checks',
            'input_sha256':hashlib.sha256((root/'directed-graph-witness.json').read_bytes()).hexdigest()}
    (root/'verified-directed-graph.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps({**result,'final':{k:v for k,v in a.items() if k!='records'},'intermediate':{k:v for k,v in b.items() if k!='records'}},indent=2))
