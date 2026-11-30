from pathlib import Path
import csv,json,math,hashlib,sys
from collections import Counter
root=Path(__file__).resolve().parent
read=lambda n:list(csv.DictReader((root/n).open()))
excluded={'README.md','status.json','MANIFEST_SHA256.json'}
expected={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file() and p.name not in excluded}
def digest(path):
 return hashlib.sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
if '--write-manifest' in sys.argv:
 (root/'MANIFEST_SHA256.json').write_text(json.dumps({n:digest(root/n) for n in sorted(expected)},indent=2)+'\n')
m=json.loads((root/'MANIFEST_SHA256.json').read_text())
assert set(m)==expected
for n,h in m.items():assert digest(root/n)==h,n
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
grid=read('conflict_grid.csv');assert len(grid)==81
for i,r in enumerate(grid):
 current=float(r['current_mean']);assert math.isclose(current,-1.6+.05*i,abs_tol=1e-12)
 assert float(r['historical_mean'])==.4
 assert math.isclose(float(r['historical_se'])**2,.1,abs_tol=1e-14)
 assert math.isclose(float(r['current_se'])**2,.02,abs_tol=1e-14)
 ref=.1/(max((current-.4)**2,.12)-.02)
 assert math.isclose(float(r['reference']),ref,abs_tol=1e-12)
 assert float(r['tolerance'])==1e-4 and int(r['seed'])==20261019
 if r['delta_hat']=='NA':
  assert r['classification']=='NA' and int(r['optimizer_code'])==9999
 else:
  error=abs(float(r['delta_hat'])-ref)
  assert math.isclose(float(r['absolute_error']),error,abs_tol=1e-12)
  assert r['classification']==('correct' if error<=1e-4 else 'silent_wrong')
  if r['classification']=='silent_wrong':
   assert int(r['optimizer_code'])==0 and not r['warning'] and abs(float(r['delta_hat'])-.8)<1e-4
assert Counter(r['classification'] for r in grid)=={'correct':27,'NA':46,'silent_wrong':8}
print('Evidence audit PASS: original 3 primary and 3 supplementary checks retained; 81 conflict calls reproduce 27 correct, 46 NA and 8 silently wrong. Continuous package status: DEFECT FOUND. Text hashes use LF normalization.')
