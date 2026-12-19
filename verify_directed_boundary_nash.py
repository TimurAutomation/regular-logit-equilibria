"""Exact near-a=0 ordinary Nash count for C=-8I+aW,D=-8I+aZ.
Integer determinant sign stability is proved in the accompanying note.
The test point a=10^-50 is used for signs, not logit root enumeration.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
import json
from math import factorial
import hashlib

def det(A):
    A=[list(row) for row in A];n=len(A)
    if n==0:return 1
    sign=1;prev=1
    for j in range(n-1):
        p=next((i for i in range(j,n) if A[i][j]),None)
        if p is None:return 0
        if p!=j:A[p],A[j]=A[j],A[p];sign=-sign
        z=A[j][j]
        for i in range(j+1,n):
            for k in range(j+1,n):
                num=A[i][k]*z-A[i][j]*A[j][k]
                q,r=divmod(num,prev)
                if r:raise ArithmeticError('Bareiss division')
                A[i][k]=q
            A[i][j]=0
        prev=z
    return sign*A[-1][-1]

def solve(A,b):
    D=det(A)
    if not D:return None
    return [Q(det([[b[i] if j==c else x for j,x in enumerate(row)] for i,row in enumerate(A)]),D) for c in range(len(A))]

def sub(n,s):return combinations(range(n),s)
def req(x,msg):
    if not x:raise ArithmeticError(msg)

def compute(W,Z):
    k=len(W);M=10**50
    # a=1/M, C_int=M*C(a), D_int=M*D(a).
    C=[[(-8*M if i==j else W[i][j]) for j in range(k)] for i in range(k)]
    D=[[(-8*M if i==j else Z[i][j]) for j in range(k)] for i in range(k)]
    # Every underlying determinant has degree<=8 and coefficient l1<=8!*1000^8.
    bound=factorial(8)*1000**8
    req(bound<M,'stable determinant sign')
    req(all(type(x)==int and abs(x)<=1000 for X in (W,Z) for row in X for x in row),'coefficient bound')
    bad=[];tests=0
    for name,X in [('C',C),('D',D)]:
        for q in range(1,k):
            for Qs in sub(k,q):
                for P in sub(k,q+1):
                    tests+=1
                    A=[[X[i][j] for j in Qs]+[-1] for i in P]
                    if not det(A):bad.append((name,P,Qs))
    rows=[];sing=[];balanced=0;ties=[];zero=[]
    for s in range(1,k+1):
        for P in sub(k,s):
            for Qs in sub(k,s):
                balanced+=1
                A=[[C[i][j] for j in Qs]+[-1] for i in P]+[[1]*s+[0]]
                B=[[D[j][i] for i in P]+[-1] for j in Qs]+[[1]*s+[0]]
                yy=solve(A,[0]*s+[1]);xx=solve(B,[0]*s+[1])
                if xx is None or yy is None:
                    sing.append((P,Qs));continue
                x,mu=xx[:-1],xx[-1];y,la=yy[:-1],yy[-1]
                if min(x+y)<=0:continue
                slack1=[sum(C[i][j]*v for j,v in zip(Qs,y))-la for i in range(k) if i not in P]
                slack2=[sum(D[j][i]*v for i,v in zip(P,x))-mu for j in range(k) if j not in Qs]
                if any(v>0 for v in slack1+slack2):continue
                if any(v==0 for v in slack1+slack2):ties.append((P,Qs))
                if la==0 or mu==0:zero.append((P,Qs))
                rows.append(dict(P=P,Q=Qs,payoff_signs=[int(la>0)-int(la<0),int(mu>0)-int(mu<0)],
                                 overlap=bool(set(P)&set(Qs)),x=list(map(str,x)),y=list(map(str,y))))
    counts=Counter(tuple(r['payoff_signs']) for r in rows)
    return dict(status='GENERIC_NASH_SIGNS_PASS' if not (bad or sing or ties or zero) else 'CHECK_REQUIRED',
                sign_test_a='1/10^50',coefficient_l1_bound=str(bound),overdetermined_tests=tests,
                overdetermined_singular=bad,balanced_tests=balanced,balanced_singular=sing,
                ties=ties,zero_payoff=zero,nash_count=len(rows),
                payoff_sign_counts={str(k):v for k,v in counts.items()},
                positive_payoff_both=counts[(1,1)],records=rows)
if __name__=='__main__':
    root=Path(__file__).parent
    data=json.loads((root/'directed-graph-witness.json').read_bytes())
    r=compute(data['C'],data['D'])
    r['input_sha256']=hashlib.sha256((root/'directed-graph-witness.json').read_bytes()).hexdigest()
    (root/'verified-directed-boundary-nash.json').write_text(json.dumps(r,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in r.items() if k!='records'},indent=2))
