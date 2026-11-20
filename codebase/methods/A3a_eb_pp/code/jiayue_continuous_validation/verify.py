from pathlib import Path
import csv,json,math,hashlib
root=Path(__file__).resolve().parent
read=lambda n:list(csv.DictReader((root/n).open()))
m=json.loads((root/'MANIFEST_SHA256.json').read_text())
expected={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file() and p.name not in ['README.md','status.json','MANIFEST_SHA256.json']}
assert set(m)==expected
for n,h in m.items():assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
inputs={r['case_id']:r for r in read('input.csv')};assert len(inputs)==3
checks=read('comparisons.csv');assert len(checks)==6
for r in checks:
 d=inputs[r['case_id']];vh=float(d['historical_se'])**2;vc=float(d['current_se'])**2;gap=float(d['current_mean'])-float(d['historical_mean']);ref=vh/(max(gap*gap,vh+vc)-vc)
 assert math.isclose(float(r['reference']),ref,abs_tol=1e-12)
 diff=float(r['actual'])-ref
 assert math.isclose(diff,float(r['difference']),abs_tol=1e-12)
 tol=1e-4 if r['check']=='package_vs_closed_form' else 1e-8
 assert float(r['tolerance'])==tol and abs(diff)<=tol and r['pass']=='TRUE'
fits=read('fits.csv');assert len(fits)==6
for r in fits:
 assert float(r['optimizer_code'])==0 and not r['warning'] and r['package_version']=='0.0.16'
 assert r['function_name']=='StudyPrior::normal.PP.EB' and int(r['seed'])==20261019
for case in inputs:
 rows=[r for r in fits if r['case_id']==case];assert len(rows)==2 and {r['execution'] for r in rows}=={'initial','replay'}
 assert float(rows[0]['delta_hat'])==float(rows[1]['delta_hat'])
 actual=next(float(r['actual']) for r in checks if r['case_id']==case and r['check']=='package_vs_closed_form');assert actual==float(rows[0]['delta_hat'])
print('PASS: 3/3 primary continuous discount checks, 3/3 supplementary scalar-optimizer checks, 6 recorded native calls, exact deterministic replay, source/environment hashes. No sampling or paper-table reproduction is performed by this audit.')
