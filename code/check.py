"""Independent box-vertex enumeration and source-cohort validation."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import copy, hashlib, json, time
ROOT=Path(__file__).resolve().parents[1]
def certificate(rows,j,v,L):
    # Factorized four-replicate expression, independent of runner corner selection.
    w=Q(j,100); num=den=Q(1)
    for a,b in rows:
        for _ in range(4):num*=w*a+(1-w)*b;den*=v*a+(1-v)*b
    for _ in range(int(4*L*v)):num*=w;den*=v
    for _ in range(int(4*L*(1-v))):num*=1-w;den*=1-v
    return num/den

def validate(data,full=True):
    inp=json.loads((ROOT/'study/inputs.json').read_text());seal=json.loads((ROOT/'study/seal.json').read_text())
    for f,h in seal['files'].items():assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h,'seal changed'
    assert data['input_sha256']==seal['files']['study/inputs.json']
    assert data['protocol_sha256']==seal['files']['study/PROTOCOL.md']
    cohort=list(product(inp['matrices'],inp['reference_numerators'],inp['lambda_values'],inp['gap_factors']))
    assert len(data['cells'])==len(cohort)==108,'missing case'
    counts={'vertices':0,'weight_vertex_comparisons':0,'row_common_controls':0,'null_bound_controls':0,'continuous_checks':0}
    for ident,(cell,(matrix,vn,L,c)) in enumerate(zip(data['cells'],cohort),1):
        rows=matrix['scores'];v=Q(vn,4)
        assert (cell['id'],cell['matrix'],cell['scores'],cell['v'],cell['lambda'],cell['gap'])==(ident,matrix['id'],rows,str(v.numerator)+'/'+str(v.denominator),L,c),'cohort mismatch'
        assert len(cell['curve'])==101
        pvals=[certificate(rows,j,v,L) for j in range(101)]
        if full:
            factors=list(product((1,) if c==1 else (1,c),repeat=6))
            worlds=[[[a*f[2*i],b*f[2*i+1]] for i,(a,b) in enumerate(rows)] for f in factors]
            counts['vertices']+=len(worlds)
            wvals=[min(certificate(world,j,v,L) for world in worlds) for j in range(101)]
            counts['weight_vertex_comparisons']+=len(worlds)*101
        else:
            wvals=[Q(x['worst_r4']) for x in cell['curve']]
        for j,row in enumerate(cell['curve']):assert (row['index'],Q(row['nominal_r4']),Q(row['worst_r4']))==(j,pvals[j],wvals[j]),'curve certificate mismatch'
        for name,vals in [('point',pvals),('robust',wvals)]:
            ties=[j for j,x in enumerate(vals) if x==max(vals)]
            pick=sorted(ties,key=lambda j:(abs(Q(j,100)-v),j))[0]
            assert cell[name+'_ties']==ties and cell[name+'_index']==pick,'proposal mismatch'
            witness=cell[name+'_worst_scores']
            for (a,b),(aa,bb) in zip(rows,witness):assert Q(aa,a) in (1,c) and Q(bb,b) in (1,c),'witness outside box'
            assert certificate(witness,pick,v,L)==wvals[pick],'witness is not worst'
        assert wvals[vn*25]==1 and wvals[cell['robust_index']]>=1,'reference guarantee'
        if c==1:assert wvals==pvals and cell['point_ties']==cell['robust_ties'];counts['null_bound_controls']+=1
        # Common row multipliers cancel from the objective advantage.
        for fs in product((1,c),repeat=3):
            scaled=[[a*f,b*f] for (a,b),f in zip(rows,fs)]
            for j in range(101):
                assert certificate(scaled,j,v,L)==pvals[j]
            counts['row_common_controls']+=1
        if matrix['id']=='identical' and L==0:assert cell['point_ties']==list(range(101)) and cell['point_index']==vn*25
        br=cell['continuous'];lo,hi=Q(br['lo']),Q(br['hi'])
        def slope(w):
            result=sum((Q(a-b)/(w*a+(1-w)*b) for a,b in rows),Q(0))
            return result+(L*(v/w-(1-v)/(1-w)) if L else 0)
        if br['kind']=='interior':
            assert 0<lo<hi<1 and hi-lo==Q(1,2**80) and slope(lo)>=0 and slope(hi)<=0
            neighbors={int(lo*100),min(100,-((-hi*100).numerator//(-hi*100).denominator))}
            assert cell['point_index'] in neighbors
        elif br['kind']=='flat':assert L==0 and all(a==b for a,b in rows)
        elif br['kind']=='left-boundary':assert L==0 and lo==hi==0 and slope(Q(0))<=0
        elif br['kind']=='right-boundary':assert L==0 and lo==hi==1 and slope(Q(1))>=0
        else:raise AssertionError('unknown bracket')
        counts['continuous_checks']+=1
    summary={'cells':108,'point_can_harm':sum(Q(x['curve'][x['point_index']]['worst_r4'])<1 for x in data['cells']),'robust_can_harm':sum(Q(x['curve'][x['robust_index']]['worst_r4'])<1 for x in data['cells']),'robust_strict_gain':sum(Q(x['curve'][x['robust_index']]['worst_r4'])>1 for x in data['cells']),'robust_reference':sum(Q(x['robust_index'],100)==Q(x['v']) for x in data['cells']),'proposal_disagreements':sum(x['point_index']!=x['robust_index'] for x in data['cells'])}
    assert data['summary']==summary
    return counts
if __name__=='__main__':
    t=time.monotonic();data=json.loads((ROOT/'results/study.json').read_text());counts=validate(data);mutants={}
    for kind in ['proposal','certificate','missing-case','source-input']:
        m=copy.deepcopy(data)
        if kind=='proposal':m['cells'][0]['point_index']=(m['cells'][0]['point_index']+1)%101
        elif kind=='certificate':m['cells'][0]['curve'][0]['worst_r4']='999/1'
        elif kind=='missing-case':m['cells'].pop()
        else:m['cells'][0]['scores'][0][0]+=1
        try:validate(m,False)
        except AssertionError as e:mutants[kind]={'rejected':True,'reason':str(e)}
        else:raise AssertionError('mutant survived '+kind)
    out={'status':'passed','coverage':counts,'mutants':mutants,'seconds':time.monotonic()-t,'raw_sha256':hashlib.sha256((ROOT/'results/study.json').read_bytes()).hexdigest()};(ROOT/'analysis/validation.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out))
