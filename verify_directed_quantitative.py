"""Finite rational checks for a succinct, explicit rational 7x7 witness.
See DIRECTED-EXACT-AND-QUANTITATIVE.md for the analytic inequalities.
No enormous 2**N integer is materialized; the payoff expression is exact.
"""
import json, hashlib
from pathlib import Path
from fractions import Fraction as Q
import verify_directed_graph as graph
import verify as old

def req(x,label):
    if not x:raise ArithmeticError(label)
def verify(N=10**13):
    H=2*N;Llo=Q(N,2);Lhi=Q(N);r=Q(1,10**6)
    a0=Q(1,2**120);tau=Q(1,2**90);biaserr=Q(1,2**80)
    root=Path(__file__).parent
    data=json.loads((root/'directed-graph-witness.json').read_bytes())
    W,Z=data['C'],data['D']
    c=graph.cert(W,Z,1805)
    req(N>=36000 and H<2**45,'parameter size')
    s=2*sum((Q(1,(2*j+1)*3**(2*j+1)) for j in range(64)),Q(0))
    tail=Q(3,3**129)
    req(Q(1,2)<s<s+tail<1 and H*tail<biaserr,'ln2 approximation')
    bias=-H*s
    req(Q(c['min_active'])-r>Q(1,10**5) and Q(c['max_active'])+r<2,'active box')
    req(Q(c['min_inactive_field'])-r>Q(1,200),'inactive positive fields')
    req(Q(c['min_subcritical_gap'])-r>Q(1,300),'inactive strict field gap')
    norm=c['matrix_max_row_sum'];inv=Q(c['max_cross_inverse_row_norm'])
    req(norm<=389 and norm*Q(c['max_active'])+r<500,'field bound')
    req(1+2*norm*inv<1000 and 2*inv<1000,'limiting Jacobian inverse')
    req(125*Lhi<2**100 and 10**5<2**20,'logarithm bounds')
    req(Llo/3200>1 and Llo/200-100>Llo/400 and Q(500,8)<125,'neutral map')
    req(400/Llo<Q(1,2),'neutral derivative')
    req(Llo>30*10**6 and Llo>36,'exponential tail bounds')
    req(8*Q(1,10**5)/a0>1500 and a0<Q(1,16),'active decay')
    req(64*Q(1,2**500)<Q(1,2),'tiny branch derivative')
    req(max(125*a0,2*a0,a0)<tau,'scaled inactive/active tiny bounds')
    req(12*Lhi*a0<Q(1,2),'simplex reference mass')
    val=max(Q(128)/Llo,norm*tau+biaserr/Llo+24*a0)
    der=max(Q(100008)/Llo,norm*tau+24*a0)
    req(1000*val<r/4 and 1000*der<Q(1,4),'reduced normalized contraction')
    req(Llo*Q(1,10**5)/a0>10000,'bounded vs escape')
    req(Llo/160000>125,'inactive scale separation')
    # Exact old scalar boxes, not assumed numerical roots.
    scalar=json.loads((root/'centers.json').read_bytes())
    m=old.verify_module(scalar['modules'][1],int(scalar['center_denominator']),Q(scalar['radius']))
    req(m['count']==3,'scalar count')
    req(m['kappa']<Q(1,250) and m['beta']<Q(1,10**39)
        and m['inverse_norm']<50000 and m['pmax']<10000,'scalar bounds')
    rad=Q(1,10**8)
    err=biaserr+norm*10000*a0+12*10000*a0*a0
    req(6*10000*a0*a0<Q(1,2),'bounded simplex')
    margin=rad-Q(1,10**39)-50000*err-(Q(1,250)+50000*err)*rad
    req(margin>0,'bounded normalized product contraction')
    # Succinct exact rational matrix: indexed entries are expressions in b,2^N,2^(2N).
    game={'schema':'exact-rational-payoffs-succinct/v1','actions':7,'lambda':1,'index':'0..6',
          'N':str(N),'bias':str(bias),'W':W,'Z':Z,
          'A':'A[0,j]=0; A[i,0]=bias (i>0); A[i,j]=bias-8*2^(2N)*delta(i,j)+2^N*W[i-1,j-1] (i,j>0)',
          'B':'B[i,0]=0; B[0,j]=bias (j>0); B[i,j]=bias-8*2^(2N)*delta(i,j)+2^N*Z[j-1,i-1] (i,j>0)',
          'certified_regular_lower':1805,
          'warning':'Exact succinct specification; do not expand powers into ordinary decimal strings.'}
    return game,{'status':'EXPLICIT_RATIONAL_GAME_CERTIFICATE_PASS','N':str(N),'actions':7,
                 'bounded':729,'escaping':1076,'regular_lower':1805,
                 'reduced_center_displacement_upper':str(1000*val),
                 'reduced_contraction_upper':str(1000*der),
                 'box_radius':str(r),'bounded_margin_lower':str(margin),
                 'scalar_boxes_replayed':3,
                 'input_sha256':hashlib.sha256((root/'directed-graph-witness.json').read_bytes()).hexdigest()}
if __name__=='__main__':
    game,r=verify()
    try:verify(1000)
    except ArithmeticError:r['insufficient_parameter_rejected']=True
    else:raise ArithmeticError('small parameter incorrectly accepted')
    root=Path(__file__).parent
    (root/'directed-game-7x7-exact.json').write_text(json.dumps(game,indent=2),encoding='utf-8')
    (root/'verified-directed-quantitative.json').write_text(json.dumps(r,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in r.items() if k not in ('reduced_center_displacement_upper','reduced_contraction_upper','bounded_margin_lower')},indent=2))
