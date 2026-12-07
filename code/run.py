"""Exact, finite stacking sensitivity study. No upstream code dependencies."""
from fractions import Fraction as F
from pathlib import Path
import argparse, hashlib, json, math, time
ROOT=Path(__file__).resolve().parents[1]
def encode(x): return str(x.numerator)+'/'+str(x.denominator)
def gain4(scores,w,v,lam):
    r=F(1)
    for a,b in scores: r *= (w*a+(1-w)*b)/(v*a+(1-v)*b)
    return r**4*(w/v)**int(4*lam*v)*((1-w)/(1-v))**int(4*lam*(1-v))
def corner(scores,w,v,c):
    return [[a*(c if w<v else 1),b*(c if w>v else 1)] for a,b in scores]
def derivative(s,w,v,lam):
    d=sum((F(a-b)/(w*a+(1-w)*b) for a,b in s),F(0))
    if lam: d+=lam*(v/w-(1-v)/(1-w))
    return d
def continuous(s,v,lam):
    if not lam:
        if all(a==b for a,b in s): return {'kind':'flat','lo':'0/1','hi':'1/1'}
        if derivative(s,F(0),v,lam)<=0:return {'kind':'left-boundary','lo':'0/1','hi':'0/1'}
        if derivative(s,F(1),v,lam)>=0:return {'kind':'right-boundary','lo':'1/1','hi':'1/1'}
    lo,hi=F(0),F(1)
    for _ in range(80):
        mid=(lo+hi)/2
        if derivative(s,mid,v,lam)>0:lo=mid
        else:hi=mid
    return {'kind':'interior','lo':encode(lo),'hi':encode(hi)}
def choose(values,v):
    best=max(values); ties=[j for j,x in enumerate(values) if x==best]
    return min(ties,key=lambda j:(abs(F(j,100)-v),j)),ties

def run():
    inp=json.loads((ROOT/'study/inputs.json').read_text()); seal=json.loads((ROOT/'study/seal.json').read_text())
    for f,h in seal['files'].items(): assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h
    cells=[]
    for matrix in inp['matrices']:
      s=matrix['scores']
      for vn in inp['reference_numerators']:
       v=F(vn,4)
       for lam in inp['lambda_values']:
        nominal=[gain4(s,F(j,100),v,lam) for j in range(101)]
        pj,pt=choose(nominal,v); bracket=continuous(s,v,lam)
        for c in inp['gap_factors']:
         worst=[gain4(corner(s,F(j,100),v,c),F(j,100),v,lam) for j in range(101)]
         rj,rt=choose(worst,v)
         cell={'id':len(cells)+1,'matrix':matrix['id'],'scores':s,'v':encode(v),'lambda':lam,'gap':c,'point_index':pj,'robust_index':rj,'point_ties':pt,'robust_ties':rt,'continuous':bracket,'curve':[{'index':j,'nominal_r4':encode(nominal[j]),'worst_r4':encode(worst[j])} for j in range(101)],'point_worst_scores':corner(s,F(pj,100),v,c),'robust_worst_scores':corner(s,F(rj,100),v,c)}
         cells.append(cell)
    summary={'cells':len(cells),'point_can_harm':sum(F(x['curve'][x['point_index']]['worst_r4'])<1 for x in cells),'robust_can_harm':sum(F(x['curve'][x['robust_index']]['worst_r4'])<1 for x in cells),'robust_strict_gain':sum(F(x['curve'][x['robust_index']]['worst_r4'])>1 for x in cells),'robust_reference':sum(F(x['robust_index'],100)==F(x['v']) for x in cells),'proposal_disagreements':sum(x['point_index']!=x['robust_index'] for x in cells)}
    return {'schema':'stacking-bounds-results-v1','input_sha256':seal['files']['study/inputs.json'],'protocol_sha256':seal['files']['study/PROTOCOL.md'],'summary':summary,'cells':cells}
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--output',default=str(ROOT/'results/study.json'));args=ap.parse_args();t=time.monotonic();out=run();path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(out,sort_keys=True,separators=(',',':'))+'\n');print(json.dumps({'summary':out['summary'],'seconds':time.monotonic()-t,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}))
