from pathlib import Path
import csv,json,hashlib
code_root=Path(__file__).resolve().parent
root=code_root.parents[1]
manifest=json.loads((code_root/'MANIFEST_SHA256.json').read_text())
for name, expected in manifest.items():
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==expected, name

def rows(name):
    with (root/'runs/6'/name).open() as f: return list(csv.DictReader(f))
def passing(name,n,passed):
    r=rows(name); assert len(r)==n,(name,len(r)); assert sum(x['pass']=='TRUE' for x in r)==passed,name
    for x in r:
        if 'difference' in x: difference=abs(float(x['difference']))
        elif 'actual' in x and 'paper' in x: difference=abs(float(x['actual'])-float(x['paper']))
        else: continue
        assert (difference<=float(x['tolerance']))==(x['pass']=='TRUE'),(name,x)
passing('binary_paper_comparisons.csv',164,155)
passing('binary_cross_implementation.csv',60,60)
passing('binary_degenerate_checks.csv',8,8)
passing('continuous_reference_comparisons.csv',64,64)
passing('exnexstan_OncoBayes2_comparison.csv',8,8)
assert all(x['onco_native_EXprob_present']=='TRUE' for x in rows('exnexstan_OncoBayes2_comparison.csv'))
gq=rows('exnexstan_GQ_identity.csv'); assert len(gq)==8
assert max(float(x['reported_vs_swapped_max']) for x in gq)<1e-10
assert max(float(x['reported_vs_correct_max']) for x in gq if float(x['p_exch'])==.2)>.1
assert max(float(x['reported_vs_correct_max']) for x in gq if float(x['p_exch'])==.5)<1e-10
r=rows('independent_logit_normal_reference.csv');assert len(r)==24
assert max(float(x['numerical_change']) for x in r)<1e-8
if (code_root/'reference/SOURCE.json').exists():
    for x in json.loads((code_root/'reference/SOURCE.json').read_text())['files']:
        raw=(code_root/'reference'/x['local']).read_bytes()
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==x['sha'],x['local']
print('Evidence audit PASS. Paper reproduction remains PARTIAL: 155/164; 9 unresolved. Survival OC deferred.')

for n in range(1,7):
    d=root/"runs"/str(n)
    for name in ["input.json","params.json","expected.json","actual.json","CHECK.md","run.R"]: assert (d/name).is_file(),(n,name)
    assert "seed" in json.loads((d/"params.json").read_text()),n
assert json.loads((root/"runs/1/actual.json").read_text())["unresolved"]==9
assert json.loads((root/"runs/5/actual.json").read_text())["local_fit_performed"] is False
print("Numbered run structure PASS; survival record is provenance only. No new MCMC audit claimed.")
