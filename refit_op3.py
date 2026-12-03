"""Replay held-out predictions from the 414 free texts and the six measured RNA changes."""
import csv
import gzip
import hashlib
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from verify import ROOT,rows


def main():
    data=rows('op3_predictions.csv')
    donors,compounds,genes=[list(dict.fromkeys(r[k] for r in data)) for k in ('donor','compound','gene')]
    vocab={g:i for i,g in enumerate((ROOT/'data/op3_vocabulary.txt').read_text().splitlines())}
    ids=np.arange(414).reshape(3,138)
    y=np.full((414,6),np.nan)
    saved=np.full((414,6,3),np.nan)
    methods=['learned_mean','text','shuffled']
    folds=np.array([int(hashlib.sha256(n.encode()).hexdigest(),16)%6 for n in compounds])
    for row in data:
        d,m,j=donors.index(row['donor']),compounds.index(row['compound']),genes.index(row['gene'])
        assert int(row['fold'])==folds[m]
        y[ids[d,m],j]=float(row['observed'])
        saved[ids[d,m],j,:]=[float(row[k]) for k in methods]
    vectors=np.zeros((414,2*len(vocab)),dtype='f4')
    seen=set()
    with gzip.open(ROOT/'data/op3_generations.csv.gz','rt',encoding='utf-8',newline='') as f:
        for row in csv.DictReader(f):
            i=ids[donors.index(row['donor']),compounds.index(row['compound'])]
            assert i not in seen
            seen.add(i)
            for k,sign in enumerate('+-'):
                hits=[vocab[t[1:].upper()] for t in row['text'].split() if t.startswith(sign) and t[1:].upper() in vocab]
                for rank,j in enumerate(hits):
                    loc=k*len(vocab)+j
                    vectors[i,loc]=max(vectors[i,loc],1-rank/len(hits))
    assert len(seen)==414 and np.isfinite(y).all()
    vectors/=np.maximum(np.linalg.norm(vectors,axis=1,keepdims=True),1e-12)
    kernel=(vectors@vectors.T).astype(float)
    perm=np.random.default_rng(4137).permutation(138)
    shuffled=ids[:,perm].ravel()
    pred=np.full_like(saved,np.nan)
    for d in range(3):
        for fold in range(6):
            tr=ids[np.arange(3)!=d][:,folds!=fold].ravel()
            test=ids[d,folds==fold]
            mu=y[tr].mean(0)
            pred[test,:,0]=mu
            for k,order in enumerate([np.arange(414),shuffled],1):
                kt=kernel[np.ix_(order[tr],order[tr])]
                cross=kernel[np.ix_(order[test],order[tr])]
                centered=kt-kt.mean(0)-kt.mean(1)[:,None]+kt.mean()
                cross=cross-kt.mean(0)-cross.mean(1)[:,None]+kt.mean()
                pred[test,:,k]=mu+cross@np.linalg.solve(centered+np.eye(len(tr)),y[tr]-mu)
    np.testing.assert_allclose(pred,saved,rtol=1e-4,atol=2e-6)
    print(f'18 donor/compound splits reproduced. Maximum absolute difference: {np.abs(pred-saved).max():.3g}')


if __name__=='__main__':
    main()
