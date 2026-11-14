from pathlib import Path
import csv,json,hashlib,sys
p=Path(__file__).resolve().parent;errors=[]
m=json.loads((p/'SHA256SUMS.json').read_text())
for name,h in m.items():
 f=p/name
 if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest()!=h:errors.append('Missing/changed: '+name)
s=json.loads((p/'SOURCE.json').read_text())
for t in s['files']:
 b=(p/'reference'/t['local']).read_bytes()
 if hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()!=t['sha']:errors.append('Source SHA mismatch: '+t['local'])
checks={'original_gamma_grid_checks.csv':(514,['implementation_weight_pass','implementation_ppp_pass']),'corrected_gamma_grid_checks.csv':(514,['weight_pass','ppp_pass']),'posterior_checks.csv':(108,['pass']),'default_quantile_checks.csv':(54,['pass']),'unit_checks.csv':(27,['pass']),'cache_equivalence.csv':(16,['pass']),'compact_cache_equivalence.csv':(8,['pass']),'final_simulation_weight_checks.csv':(5000,['pass']),'final_posterior_sampling_checks.csv':(20000,['pass','decision_consistent']),'final_conditional_decision_checks.csv':(20,['pass'])}
for name,(N,fields) in checks.items():
 with (p/'results'/name).open() as f:r=list(csv.DictReader(f))
 if len(r)!=N or not all(x[k].lower()=='true' for x in r for k in fields):errors.append('Comparison failed: '+name)
with (p/'results/final_simulation_MAP_diagnostics.csv').open() as f:dg=list(csv.DictReader(f))
if len(dg)!=1000 or sum(int(x['saved_draw_divergences']) for x in dg)!=0 or max(float(x['max_rhat']) for x in dg)>=1.01:errors.append('Final saved diagnostics failed')
with (p/'results/TTE_replicate_results_final.csv').open() as f:rr=list(csv.DictReader(f))
if len(rr)!=20000 or len(set(x['replicate'] for x in rr))!=1000:errors.append('Incomplete final repetitions')
with (p/'paper_comparison/Table4_comparison_60_cells.csv').open() as f:pr=list(csv.DictReader(f))
if len(pr)!=60 or not all(x['status'].startswith('COMPARED') for x in pr):errors.append('Paper comparison incomplete')
with (p/'results/gamma_rate_defect.csv').open() as f:r=list(csv.DictReader(f))
if not any(float(x['max_weight_error'])>0 for x in r if float(x['rate'])!=1):errors.append('Expected original-package defect evidence missing')
print(json.dumps({'status':'PASS' if not errors else 'FAIL','files_checked':len(m),'pinned_sources':len(s['files']),'historical_fit_repetitions':1000,'current_trial_cases':5000,'method_cases':len(rr),'paper_Table4':'60 cells compared; see paper_comparison/CHECK.md for MCSE rule and scope','errors':errors},indent=2));sys.exit(bool(errors))
