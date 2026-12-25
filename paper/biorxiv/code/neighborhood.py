"""Recalculate the pooled neighborhood analysis from the 266 locus records."""
import csv
import numpy as np

rows=list(csv.DictReader(open('neighborhood.tsv'),delimiter='\t'))
assert len(rows)==len({r['locus'] for r in rows})==266
rows=[r for r in rows if int(r['controls'])>=3]
assert all(r['family'] and 0<=int(r['positives'])<=int(r['controls'])<=20 for r in rows)
def counts(group):
    return [sum(int(r[k]) for r in group) for k in ('linked','positives','controls')]
def test(group,key):
    names,g=np.unique([r[key] for r in group],return_inverse=True)
    f,n,m=[np.array([float(r[k]) for r in group]) for k in ('linked','controls','positives')]
    total=f+m
    size=np.bincount(g)
    controls=np.bincount(g,n)
    def rates(x):
        return (np.bincount(g,x)/size).mean(),(np.bincount(g,total-x)/controls).mean()
    a,b=rates(f)
    rng=np.random.default_rng(20261223)
    hits=0
    for _ in range(10000):
        i,j=rates((rng.random(len(n))<total/(n+1)).astype(float))
        hits+=int(i/j>=a/b)
    print(key,len(names),a,b,a/b,(1+hits)/10001)
    return len(names),round(a*100,1),round(b*100,1),round(a/b,2),hits
if __name__=='__main__':
    reduced=[r for r in rows if r['phylum']!='Pseudomonadota']
    assert len(rows)==261 and counts(rows)==[41,315,4979]
    assert len(reduced)==222 and counts(reduced)==[26,275,4254]
    assert test(rows,'family')==(72,18.7,6.3,2.97,0)
    assert test(reduced,'family')==(53,16.1,6.8,2.37,27)
    assert test(rows,'genus')==(117,20.0,7.1,2.80,0)
    for p in sorted({r['phylum'] for r in rows}):
        v=[r for r in rows if r['phylum']==p]
        print(p,len(v),counts(v))
