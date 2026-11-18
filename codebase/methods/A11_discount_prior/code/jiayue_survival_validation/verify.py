from pathlib import Path
import csv,json,math,hashlib
p=Path(__file__).resolve().parent
rows=lambda n:list(csv.DictReader((p/n).open()))
m=json.loads((p/'MANIFEST_SHA256.json').read_text())
assert all(Path(n).name not in ('README.md','status.json','MANIFEST_SHA256.json') for n in m)
assert set(m)=={str(f.relative_to(p)) for f in p.rglob('*') if f.is_file() and f.name not in ('README.md','status.json','MANIFEST_SHA256.json')}
for n,h in m.items():assert hashlib.sha256((p/n).read_bytes()).hexdigest()==h,n
fit,=rows('fits.csv');assert fit['execution']=='installed bayesDP 1.3.8; native namespace call'
assert int(fit['draws'])==2000000 and int(fit['seed'])==20261116 and fit['fix_alpha']=='TRUE'
alpha,a,b=float(fit['alpha']),float(fit['a0']),float(fit['b0']);n=int(fit['draws'])
inp=rows('input.csv');ss=rows('sufficient_statistics.csv');assert len(inp)==24 and len(ss)==3
close=lambda x,y:math.isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-12)
for r in ss:
 lo,hi=float(r['start']),float(r['end'])
 for cohort in ('current','historical'):
  z=[x for x in inp if x['cohort']==cohort]
  ev=sum(int(x['status']) for x in z if lo<float(x['time'])<=hi)
  ex=sum(max(0,min(float(x['time']),hi)-lo) for x in z)
  assert close(ev,r[cohort+'_events']) and close(ex,r[cohort+'_exposure'])
cs=rows('comparisons.csv');assert len(cs)==6
assert len({(r['reference'],r['interval'],r['quantity']) for r in cs})==6
counts={}
for r in cs:
 s=ss[int(r['interval'])-1];extra=alpha
 assert r['reference']=='native_historical_posterior'
 shape=(1+extra)*a+float(s['current_events'])+alpha*float(s['historical_events'])
 rate=(1+extra)*b+float(s['current_exposure'])+alpha*float(s['historical_exposure'])
 assert close(shape,r['shape']) and close(rate,r['rate'])
 if r['quantity']=='mean':expected=shape/rate+1e-12;mcse=math.sqrt(shape)/rate/math.sqrt(n)
 else:expected=math.sqrt(shape)/rate;mcse=math.sqrt((2+6/shape)*(shape/rate**2)/(4*n))
 diff=float(r['actual'])-expected
 passed=abs(diff)<=3*mcse
 assert close(expected,r['expected']) and close(mcse,r['mcse']) and close(diff,r['difference']) and close(3*mcse,r['tolerance'])
 assert passed==(r['pass']=='TRUE')
 counts.setdefault(r['reference'],[0,0]);counts[r['reference']][0]+=int(passed);counts[r['reference']][1]+=1
assert counts=={'native_historical_posterior':[6,6]}
v,=rows('survival_comparison.csv');ex=ex2=1
for s,t in zip(ss,(2,2,1)):
 sh=(1+alpha)*a+float(s['current_events'])+alpha*float(s['historical_events'])
 ra=(1+alpha)*b+float(s['current_exposure'])+alpha*float(s['historical_exposure'])
 ex*=(ra/(ra+t))**sh*math.exp(-1e-12*t);ex2*=(ra/(ra+2*t))**sh*math.exp(-2e-12*t)
se=math.sqrt((ex2-ex**2)/n)
assert close(ex,v['expected_mean']) and close(se,v['mcse']) and close(3*se,v['tolerance'])
assert abs(float(v['actual_mean'])-ex)<=3*se and v['pass']=='TRUE'
print(json.dumps({'saved_evidence_integrity':'PASS','fit_rows':1,'comparisons':counts,'survival_mean_check':'PASS','interpretation':'Fixed-alpha PWE check: six interval mean/SD checks and survival-mean check pass against the stated package-model closed form'},indent=2))
