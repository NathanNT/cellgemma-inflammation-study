"""Recalculate the manuscript's comparisons from released observations and scores, and check the sealed rankings."""
import csv
import hashlib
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


def ranks(values):
    order=sorted(range(len(values)),key=values.__getitem__)
    out=[0.]*len(values)
    i=0
    while i<len(order):
        j=i
        while j+1<len(order) and values[order[j+1]]==values[order[i]]:
            j+=1
        for k in order[i:j+1]:
            out[k]=(i+j)/2+1
        i=j+1
    return out


def spearman(a,b):
    return statistics.correlation(ranks(a),ranks(b))


def top_three(score,observed):
    """Exact chance that three random picks rank at least as well as the three lowest scores."""
    r=ranks(observed)
    best=sum(r[i] for i in sorted(range(len(score)),key=score.__getitem__)[:3])
    hits=sum(sum(c)<=best+1e-9 for c in itertools.combinations(r,3))
    return hits/math.comb(len(r),3)


def sealed(rows,name,key):
    """Rebuild the sealed two-column ranking file and return its SHA-256 digest."""
    tab,end=chr(9),chr(10)
    lines=[name+tab+'score']+[r[key]+tab+r['model_score'] for r in rows]
    return hashlib.sha256((end.join(lines)+end).encode()).hexdigest()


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
    seals=json.loads((ROOT/'data'/'seals.json').read_bytes())
    genes=rows('sealed_gene_screen.csv')
    assert sealed(genes,'gene','gene')==seals['genes24']['predictions_sha256']
    y=[float(r['observed_mean']) for r in genes]
    p=[float(r['model_score']) for r in genes]
    check('Sealed genes, model rho',spearman(p,y),-.03217)
    check('Sealed genes, co-expression rho',spearman([float(r['coexpression_control']) for r in genes],y),-.01525)
    check('Sealed genes, top three p',top_three(p,y),.62895)
    check('Sealed genes, donor agreement',spearman([float(r['observed_donor_15']) for r in genes],[float(r['observed_donor_16']) for r in genes]),.43130)
    drugs=rows('sealed_compound_screens.csv')
    panel=[r for r in drugs if r['primary_panel_24']=='1']
    assert len(drugs)==138 and len(panel)==24
    assert sealed(drugs,'sm_name','compound')==seals['drugs138']['predictions_sha256']
    assert sealed(panel,'sm_name','compound')==seals['drugs24']['predictions_sha256']
    for label,part,key,expected in [('OP3, 24 compounds',panel,'op3_observed',(.04522,.26391,.20059)),
                                    ('OP3, 138 compounds',drugs,'op3_observed',(.00856,.14704,.52736)),
                                    ('D-SPIN, 24 compounds',panel,'dspin_observed',(-.12870,.19111,.22579))]:
        y=[float(r[key]) for r in part]
        p=[float(r['model_score']) for r in part]
        check(f'Sealed {label}, model rho',spearman(p,y),expected[0])
        check(f'Sealed {label}, mechanism rho',spearman([-float(r['mechanism_control']) for r in part],y),expected[1])
        check(f'Sealed {label}, top three p',top_three(p,y),expected[2])
    settings=rows('steroid_settings.csv')
    result={}
    for k in list(settings[0])[3:]:
        result[k]=[]
        for d in sorted({r['donor'] for r in settings}):
            rr=[r for r in settings if r['donor']==d]
            result[k].append(agreement([float(r['observed']) for r in rr],[float(r[k]) for r in rr],True))
    for k,value in [('other_donors',.99286),('mechanism',.96429),('tahoe_reference_decoded',.89940),
                    ('targeted_minus_vehicle',.82897),('targeted_no_vehicle',.57996)]:
        check('Corticosteroid 6 h '+k,statistics.mean(result[k]),value)
    for label,other,value in [('vehicle subtraction','targeted_no_vehicle',.24901),('naming the markers','unnamed_markers_minus_vehicle',.08254),
                              ('starting-profile reference','tahoe_reference_minus_vehicle',.01607),('removing the first sign','with_first_sign_minus_vehicle',0),
                              ('minus the mechanism rule','mechanism',-.13532)]:
        check('Corticosteroid effect: '+label,statistics.mean(a-b for a,b in zip(result['targeted_minus_vehicle'],result[other])),value)
    free=rows('il17a_free_generation.csv')
    assert len(free)==12 and not any(r['finished']=='True' for r in free)
    for cell,expected in [('SF',(-.08739,.01797,.88130)),('HAC',(.03130,.01884,.89580))]:
        part=[r for r in free if r['cell_type']==cell]
        for k,value in zip(('free_generation','parse_reference','other_donors'),expected):
            check(f'IL-17A versus vehicle {cell} {k}',statistics.mean(float(r[k]) for r in part),value)


if __name__=='__main__':
    main()
