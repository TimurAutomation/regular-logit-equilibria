"""Check generic support exclusions and the actual counted branch decomposition."""
import json
from itertools import combinations
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import verify_directed_graph as v

def rank(A):
    W=[[Q(z) for z in row] for row in A]
    rows=len(W);cols=len(W[0]);r=0
    for j in range(cols):
        i=next((i for i in range(r,rows) if W[i][j]),None)
        if i is None:continue
        W[i],W[r]=W[r],W[i]
        t=W[r][j];W[r]=[x/t for x in W[r]]
        for k in range(r+1,rows):
            t=W[k][j]
            W[k]=[x-t*y for x,y in zip(W[k],W[r])]
        r+=1
        if r==rows:break
    return r
def main():
    data=json.loads(Path(__file__).with_name('directed-graph-witness.json').read_bytes())
    W,Z=data['C'],data['D'];k=len(W)
    counts=Counter();bad=[]
    for a in range(1,k):
        for P in combinations(range(k),a):
            rem=[i for i in range(k) if i not in P]
            for b in range(1,len(rem)+1):
                for T in combinations(rem,b):
                    counts['all']+=1
                    A=[[W[i][j] for j in T] for i in P]
                    B=[[Z[i][j] for j in P] for i in T]
                    if a!=b:
                        X=A if a>b else B
                        if rank([row+[1] for row in X])==rank(X):
                            bad.append(('unbalanced_consistent',P,T))
                        else:counts['unbalanced_excluded']+=1
                        continue
                    u,_=v.solve_inverse(B);w,_=v.solve_inverse(A)
                    if u is None or w is None:
                        bad.append(('singular',P,T));continue
                    counts['balanced_invertible']+=1
                    if min(u+w)<=0:
                        counts['balanced_nonpositive']+=1;continue
                    counts['balanced_positive']+=1
                    for i in range(k):
                        if i in P or i in T:continue
                        alpha=sum(W[i][j]*x for j,x in zip(T,w))
                        beta=sum(Z[i][j]*x for j,x in zip(P,u))
                        if alpha==1 or beta==1:bad.append(('threshold_equality',P,T,i,str(alpha),str(beta)))
    if counts['all']!=602:raise ArithmeticError('coverage')
    a=v.cert(W,Z,data['count'])
    res={'status':'GENERIC_EXACT_COUNT_HYPOTHESES_PASS' if not bad else 'NON_GENERIC','counts':dict(counts),'bad':bad,'counted_lower':a['total']}
    Path(__file__).with_name('verified-directed-generic.json').write_text(json.dumps(res,indent=2))
    print(json.dumps(res,indent=2))
if __name__=='__main__':main()
