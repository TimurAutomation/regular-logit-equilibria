"""Independent exact Gaussian replay at a=10^-60 (not the Bareiss test point).
Checks support regularity and Nash payoff signs, compares only stable support/sign data.
"""
import json
from itertools import combinations
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import hashlib

def require(test,label):
    if not test:raise ArithmeticError(label)

def eliminate(A,b):
    n=len(A)
    W=[[Q(v) for v in row]+[Q(b[i])] for i,row in enumerate(A)]
    for j in range(n):
        p=next((i for i in range(j,n) if W[i][j]),None)
        if p is None:return None
        W[j],W[p]=W[p],W[j]
        z=W[j][j];W[j]=[x/z for x in W[j]]
        for i in range(j+1,n):
            z=W[i][j]
            if z:W[i]=[x-z*y for x,y in zip(W[i],W[j])]
    x=[Q(0)]*n
    for i in range(n-1,-1,-1):
        x[i]=W[i][-1]-sum(W[i][j]*x[j] for j in range(i+1,n))
    return x

def row_response(A, P,T):
    s=len(P);r=P[0]
    M=[[A[i][j]-A[r][j] for j in T] for i in P[1:]]+[[1]*s]
    x=eliminate(M,[0]*(s-1)+[1])
    if x is None:return None
    payoff=sum(A[r][j]*v for j,v in zip(T,x))
    outside=[sum(A[i][j]*v for j,v in zip(T,x))-payoff for i in range(len(A)) if i not in P]
    return x,payoff,outside

def verify(data):
    W,Z=data['C'],data['D'];k=len(W);a=Q(1,10**60)
    C=[[(Q(-8) if i==j else a*W[i][j]) for j in range(k)] for i in range(k)]
    D=[[(Q(-8) if i==j else a*Z[i][j]) for j in range(k)] for i in range(k)]
    unbal=0
    for A in (C,D):
        for s in range(1,k):
            for T in combinations(range(k),s):
                for P in combinations(range(k),s+1):
                    r=P[0]
                    M=[[A[i][j]-A[r][j] for j in T] for i in P[1:]]
                    require(eliminate(M,[0]*s) is not None,'overdetermined minor')
                    unbal+=1
    balanced=0;rows=[]
    for s in range(1,k+1):
        for P in combinations(range(k),s):
            for T in combinations(range(k),s):
                balanced+=1
                row=row_response(C,P,T);col=row_response(D,T,P)
                require(row is not None and col is not None,'balanced regularity')
                y,la,g=row;x,mu,h=col
                if min(x+y)<=0 or any(z>0 for z in g+h):continue
                require(all(z<0 for z in g+h) and la and mu,'strict equilibrium')
                rows.append((tuple(P),tuple(T),int(la>0)-int(la<0),int(mu>0)-int(mu<0)))
    require(unbal==1572 and balanced==923,'support coverage')
    return rows

if __name__=='__main__':
    root=Path(__file__).parent
    data=json.loads((root/'directed-graph-witness.json').read_bytes())
    rows=verify(data)
    other=json.loads((root/'verified-directed-boundary-nash.json').read_bytes())
    expected={(tuple(r['P']),tuple(r['Q']),*r['payoff_signs']) for r in other['records']}
    require(len(rows)==57 and len(set(rows))==57 and set(rows)==expected,'cross checker exact stable support/sign mismatch')
    bad=[[int(i!=j) for j in range(6)] for i in range(6)]
    try:verify({'C':bad,'D':bad})
    except ArithmeticError:rejected=True
    else:raise ArithmeticError('degenerate control accepted')
    result={'status':'INDEPENDENT_BOUNDARY_NASH_PASS','test_a':'1/10^60','overdetermined':1572,'balanced':923,
            'nash':len(rows),'positive_both':sum(r[2:]==(1,1) for r in rows),
            'all_supports_and_signs_match':True,'degenerate_control_rejected':rejected,
            'input_sha256':hashlib.sha256((root/'directed-graph-witness.json').read_bytes()).hexdigest()}
    (root/'verified-directed-boundary-independent.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))
