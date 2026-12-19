"""Exact finite premises for all 1861 roots of one succinct rational 7x7 game.
Combines the previous quantitative 1805 proof with uniform Nash-neighborhood
contraction estimates. All parameter inequalities are exact fractions.
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json
import verify_directed_quantitative as q
import verify_directed_boundary_nash as b
from math import factorial

def req(x,label):
    if not x:raise ArithmeticError(label)
def verify(factor=100):
    root=Path(__file__).parent
    N=10**13
    base,old=q.verify(N)
    W,Z=base['W'],base['Z']
    result=b.compute(W,Z)
    req(result['status']=='GENERIC_NASH_SIGNS_PASS' and result['nash_count']==57
        and result['positive_payoff_both']==56,'Nash sign certificate')
    H=factor*N;Llo=Q(N,2)
    s=2*sum((Q(1,(2*j+1)*3**(2*j+1)) for j in range(64)),Q(0))
    req(H*Q(3,3**129)<Q(1,2**80),'bias bound')
    req(H>=2*N,'normalization monotone improvement')
    a0=Q(1,2**200)
    B=factorial(8)*1000**8
    req(N>=200 and a0<Q(1,10**50) and 2*B*a0<1,'determinant dominance')
    req(all(0<=v<=500 for X in (W,Z) for row in X for v in row),'entry coefficient norm')
    req(2*a0**11<1 and 120*a0**11<Q(1,2),'disjoint boxes / gap persistence')
    req(1200*a0<1,'inverse bound')
    req(Llo>=40,'log bound via quadratic exp term')
    req(factor-1>=90 and factor-99>0 and 4*a0**(factor-99)<1,'active derivative and value bound')
    e_der=2*factor-36-150;e_val=3*factor-36-150
    req(e_der>0 and e_val>0 and 241*384*a0**e_der<1 and 768*a0**e_val<1,'flat exponential derivative and value')
    req(a0**60*(1+a0**20)<1,'Newton contraction on a^20 box')
    req(a0**20<Q(1,2),'reference-boundary separation')
    req(old['regular_lower']==1805 and 1805+result['positive_payoff_both']==1861,'final lower')
    game={'schema':'exact-rational-payoffs-succinct/v1','actions':7,'lambda':1,'index':'0..6',
          'N':str(N),'H':str(H),'bias':str(-H*s),'W':W,'Z':Z,
          'A':'A[0,j]=0; A[i,0]=bias (i>0); A[i,j]=bias-8*2^H*delta(i,j)+2^(H-N)*W[i-1,j-1] (i,j>0)',
          'B':'B[i,0]=0; B[0,j]=bias (j>0); B[i,j]=bias-8*2^H*delta(i,j)+2^(H-N)*Z[j-1,i-1] (i,j>0)',
          'certified_regular_lower':1861,
          'warning':'Succinct exact rational expressions. Do not expand huge powers. No exact count asserted for this specified parameter.'}
    return game,dict(status='BOUNDARY_AND_INTERIOR_QUANTITATIVE_PASS',actions=7,N=str(N),H=str(H),
                      interior_module_roots=1805,additional_boundary_roots=56,regular_lower=1861,
                      det_coefficient_bound=str(B),box_radius='a^20',positive_gap_lower='a^9',
                      preconditioner_upper='a^-10',perturbation_C1_upper='a^90',
                      input_sha256=hashlib.sha256((root/'directed-graph-witness.json').read_bytes()).hexdigest())

if __name__=='__main__':
    game,r=verify()
    try:verify(10)
    except ArithmeticError:r['insufficient_exponent_rejected']=True
    else:raise ArithmeticError('small exponent accepted')
    root=Path(__file__).parent
    (root/'directed-game-7x7-boundary-exact.json').write_text(json.dumps(game,indent=2),encoding='utf-8')
    (root/'verified-directed-boundary-quantitative.json').write_text(json.dumps(r,indent=2),encoding='utf-8')
    print(json.dumps(r,indent=2))
