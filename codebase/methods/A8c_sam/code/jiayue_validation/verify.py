from pathlib import Path
from collections import Counter,defaultdict
import csv,json,hashlib,math
code_root=Path(__file__).resolve().parent
root=code_root.parents[1]
summary=root/"runs/9"
for name,sha in json.loads((code_root/'MANIFEST_SHA256.json').read_text()).items():
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha,name
for x in json.loads((code_root/'reference/SOURCES.json').read_text())['files']:
    raw=(code_root/'reference/dashboard'/x['path']).read_bytes()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==x['git_blob_sha'],x['path']
def rows(p):
    with p.open() as f:return list(csv.DictReader(f))
for name,n in [('engine_checks.csv',51),('independent_checks.csv',36)]:
    a=rows(summary/name);assert len(a)==n
    assert all(x['pass']=='TRUE' and abs(float(x['actual'])-float(x['expected']))<=float(x['tolerance']) for x in a),name
p=rows(summary/'paper_comparisons.csv');assert len(p)==96
for x in p:
    ref=float(x['paper']);tol=3*math.sqrt(ref*(1-ref)/2000)
    assert math.isclose(tol,float(x['tolerance']),rel_tol=1e-12)
    assert (abs(float(x['analytic'])-ref)<=tol)==(x['pass']=='TRUE')
a=[x for x in p if x['method']=='SAM'];assert len(a)==32 and all(x['pass']=='TRUE' for x in a)
assert sum(x['pass']=='FALSE' for x in p)==8
s=rows(summary/'seeded_simulation_comparisons.csv');assert len(s)==32
assert all(x['pass_vs_analytic']=='TRUE' and x['pass_vs_paper']=='TRUE' for x in s)
total=0
for d in [root/'runs/4']+[root/f'runs/{4+k}' for k in [1,2,3]]:
    a=rows(d/'seeded_simulation.csv');counts=Counter(x['scenario'] for x in a);assert len(counts)==8 and set(counts.values())=={2000}
    cutoff=json.loads((d/'calibrations.json').read_text())['SAM']['cutoff'];rejects=defaultdict(int)
    for x in a:
        assert (float(x['post_prob'])>cutoff)==(x['reject']=='TRUE')
        rejects[x['scenario']]+=x['reject']=='TRUE'
    for x in rows(d/'seeded_OC.csv'):
        assert abs(rejects[x['scenario']]/2000-float(x['OC']))<1e-14
    total+=len(a)
assert total==64000
assert 'NOT_RUN_MISSING_INPUTS' in (root/'runs/3/input.json').read_text()
print('PASS: file/source integrity; 51 engine + 36 independent checks; 32 SAM paper cells; 64000 simulated trials.')
print('Retained limits: 8 auxiliary NP/Mix50 discrepancies; MDS-1 unavailable; survival OC deferred.')
