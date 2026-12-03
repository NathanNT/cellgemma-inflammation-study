"""Recalculate the manuscript's headline comparisons from released observations and scores."""
import csv
import itertools
import json
import math
import statistics
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def rows(name):
    with (ROOT/'data'/name).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))


def agreement(y,p,opposite_only=False):
    scores=[]
    for (a,x),(b,z) in itertools.combinations(zip(y,p),2):
        if a==b or (opposite_only and a*b>=0):
            continue
        scores.append(.5 if x==z else float((a>b)==(x>z)))
    return statistics.mean(scores)


def check(label,actual,expected,tol=.00051):
    assert abs(actual-expected)<tol,(label,actual,expected)
    print(f'{label:<50} {actual:.5f}')


def main():
    culture=rows('joint_culture.csv')
    assert len(culture)==672
    for cell,expected in [('HAC',(.46373,.79409)),('SF',(.48761,.81624))]:
        ds=[r for r in culture if r['cell_type']==cell]
        model,other=[],[]
        for donor in sorted({r['donor'] for r in ds}):
            part=[r for r in ds if r['donor']==donor]
            y=[float(r['observed_A_minus_F']) for r in part]
            p=[float(r['score_A_minus_F']) for r in part]
            ref=[statistics.mean(float(s['observed_A_minus_F']) for s in ds if s['donor']!=donor and s['gene']==r['gene']) for r in part]
            index=next(i for i,r in enumerate(part) if r['gene']=='IL6')
            assert y[index]>0>p[index]
            model.append(agreement(y,p))
            other.append(agreement(y,ref))
        check(cell+' targeted',statistics.mean(model),expected[0])
        check(cell+' measured other donors',statistics.mean(other),expected[1])
    a,f=[json.loads((ROOT/'example'/f'P226_IL17{s}.json').read_bytes()) for s in ('A','F')]
    j=a['genes'].index('IL6')
    assert a['control_score']==f['control_score'] and a['genes']==f['genes']
    check('P226 IL6 score A minus F',a['treatment_score'][j]-f['treatment_score'][j],-10.18781)
    steroid=rows('steroid_predictions.csv')
    for hours,k,value in [('6','free',.52083),('6','targeted_minus_vehicle',.82897),('2','targeted_minus_vehicle',.85727)]:
        v=[]
        for d in sorted({r['donor'] for r in steroid}):
            rr=[r for r in steroid if r['donor']==d and r['hours']==hours]
            v.append(agreement([float(r['observed']) for r in rr],[float(r[k]) for r in rr],True))
        check(f'Corticosteroid {hours} h {k}',statistics.mean(v),value)
    op3=rows('op3_predictions.csv')
    assert len(op3)==2484
    for k,target,order in [('zero',.04595,.5),('learned_mean',.04776,.49905),('text',.05020,.49519),('shuffled',.05046,.52508)]:
        check('OP3 MAE '+k,statistics.mean(abs(float(r[k])-float(r['observed'])) for r in op3),target,.00001)
        acc=[]
        for d in sorted({r['donor'] for r in op3}):
            ds=[r for r in op3 if r['donor']==d]
            grouped={}
            for r in ds:
                grouped.setdefault(r['compound'],[]).append(r)
            y,p=[[statistics.mean(float(r[c]) for r in rr) for rr in grouped.values()] for c in ('observed',k)]
            acc.append(agreement(y,p))
        check('OP3 drug ordering '+k,statistics.mean(acc),order)
    clinical=rows('clinical_group.csv')
    followup=rows('clinical_followup.csv')
    for tissue,expected in [('skin',[.54578,.56201,.61299,.81753]),('synovium',[.51023,.53711,.60316,.71157])]:
        scores=[]
        for ref in ('TISCH','treated_skin'):
            rr=[r for r in clinical if r['tissue']==tissue and r['reference']==ref]
            for r in rr:
                ds=[s for s in followup if s['tissue']==tissue and s['gene']==r['gene']]
                a=[float(s['observed']) for s in ds if s['arm']=='active']
                b=[float(s['observed']) for s in ds if s['arm']=='placebo']
                assert (len(a),len(b))==((38,24) if tissue=='skin' else (7,0))
                assert math.isclose(statistics.mean(a)-(statistics.mean(b) if b else 0),float(r['observed']),abs_tol=1e-6)
            obs=[float(r['observed']) for r in rr]
            scores.append(agreement(obs,[float(r['active_score'])-float(r['untreated_score']) for r in rr]))
            if ref=='treated_skin':
                scores.append(agreement(obs,[int(r['source_rank'])-int(r['reference_rank']) for r in rr]))
                scores.append(agreement(obs,[float(r['reference_delta']) for r in rr]))
        for name,stat,target in zip(('TISCH score','empirical score','list movement','empirical amounts'),scores,expected):
            check(f'{tissue} {name}',stat,target)


if __name__=='__main__':
    main()
