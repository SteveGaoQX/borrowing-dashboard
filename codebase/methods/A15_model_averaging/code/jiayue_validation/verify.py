from pathlib import Path
import csv,json,hashlib,math
root=Path(__file__).resolve().parents[2];v=Path(__file__).resolve().parent
read=lambda n:list(csv.DictReader((v/n).open()))
close=lambda a,b:math.isclose(float(a),float(b),abs_tol=1e-9,rel_tol=1e-8)
m=json.loads((v/'MANIFEST_SHA256.json').read_text())
assert all(Path(n).name not in ['README.md','status.json','MANIFEST_SHA256.json'] for n in m)
assert set(m)=={str(f.relative_to(root)) for f in root.rglob('*') if f.is_file() and f.name not in ['README.md','status.json','MANIFEST_SHA256.json'] and str(f.relative_to(root)) not in ['HYPERPARAMS.md','METADATA.md','smoke_test.R']}
for n,h in m.items():assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
fits=read('fits.csv');assert len(fits)==24 and len({r['fit_id'] for r in fits})==24
smoke=[r for r in fits if r['endpoint']=='binary_smoke'];validation=[r for r in fits if r['endpoint'] in ['binary','continuous','pwe'] and r['execution_status']=='ok' and not r.get('replay_of')];failed=[r for r in fits if r['execution_status']!='ok']
assert len(smoke)==5 and len(validation)==9 and len(failed)==1
replays=[r for r in fits if r.get('replay_of')];assert len(replays)==9
assert all(r['native_draws_identical']=='TRUE' and r['replay_of'] in {x['fit_id'] for x in validation} for r in replays)
assert sum(int(r['divergences']) for r in smoke)==1
for r in validation:
 assert int(r['seed'])==20261019 and int(r['chains'])==4 and int(r['sampling'])==5000 and int(r['warmup'])==1000
 assert float(r['max_rhat'])<1.01 and float(r['min_bulk_ess'])>=400
 assert int(r['divergences'])==0 and int(r['max_depth_hits'])==0 and float(r['min_ebfmi'])>=.3
 assert int(r['n_loglik'])==(30 if r['endpoint']=='binary' else 12)
z=json.loads((root/'smoke_result.json').read_text());assert z['status']=='ok' and z['package_version']=='0.2.0'
assert len(z['numbers']['models'])==5 and '2 chains x 500 warmup + 1000 draws' in z['numbers']['settings']
checks=read('comparisons.csv');assert len(checks)==30
for r in checks:
 assert r['pass']=='TRUE'
 if r['check']=='pareto_k':assert float(r['actual'])<.7
 else:assert close(float(r['actual'])-float(r['reference']),r['difference']) and abs(float(r['difference']))<=float(r['tolerance'])
for ep in ['binary','continuous','pwe']:
 q=[r for r in checks if r['endpoint']==ep];assert len(q)==10
 assert sum(r['check']=='elpd' for r in q)==3 and sum(r['check']=='pseudobma_weight' for r in q)==3 and sum(r['check']=='stacking_objective' for r in q)==1
 for r in q:
  if r['check']=='elpd':assert close(r['tolerance'],.05)
  if r['check']=='pseudobma_weight':assert close(r['tolerance'],.01)
  if r['check']=='stacking_objective':assert close(r['tolerance'],.001)
w=read('weights.csv');assert len(w)==27
for ep in ['binary','continuous','pwe']:
 for method in ['stacking','pseudobma','pseudobma+']:
  a=[r for r in w if r['endpoint']==ep and r['method']==method];assert len(a)==3 and close(sum(float(r['weight']) for r in a),1) and all(float(r['weight'])>=0 for r in a)
exact=read('exact_loo.csv');assert len(exact)==162
assert all(float(r['stability'])<1e-8 and close(abs(float(r['exact_logpredict'])-float(r['second_tolerance_logpredict'])),r['stability']) for r in exact)
# Independently check saved pseudo-BMA references from summed exact pointwise predictions.
for ep in ['binary','continuous','pwe']:
 e=[sum(float(r['exact_logpredict']) for r in exact if r['endpoint']==ep and r['model']==model) for model in ['post','pp05','pp1']];den=sum(math.exp(x-max(e)) for x in e)
 for model,x in zip(['post','pp05','pp1'],e):
  r=next(r for r in checks if r['endpoint']==ep and r['check']=='elpd' and r['model']==model);assert close(x,r['reference'])
  r=next(r for r in checks if r['endpoint']==ep and r['check']=='pseudobma_weight' and r['model']==model);assert close(math.exp(x-max(e))/den,r['reference'])
ens=read('ensembles.csv');assert len(ens)==9
for r in ens:
 assert r['sampling_pass']=='TRUE' and r['reference_pass']=='TRUE' and int(r['draws'])==20000
 assert close(float(r['ensemble_mean'])-float(r['weighted_draw_mean']),r['sampling_difference']) and close(3*float(r['sampling_mcse_bound']),r['sampling_tolerance']) and abs(float(r['sampling_difference']))<=float(r['sampling_tolerance'])
 assert close(float(r['weighted_draw_mean'])-float(r['independent_weighted_mean']),r['reference_difference']) and abs(float(r['reference_difference']))<=float(r['reference_tolerance'])
cdf=read('ensemble_cdf_checks.csv');assert len(cdf)==27
for r in cdf:assert r['pass']=='TRUE' and close(float(r['ensemble_cdf'])-float(r['expected_cdf']),r['difference']) and close(3*float(r['mcse_bound']),r['tolerance']) and abs(float(r['difference']))<=float(r['tolerance'])
ll=read('loglik_checks.csv');assert len(ll)==9 and all(r['pass']=='TRUE' and int(r['current_subjects'])==int(r['loglik_columns']) and float(r['max_abs_reconstruction_error'])<=float(r['tolerance']) for r in ll)
sc,=read('smoke_ensemble_check.csv');assert sc['pass']=='TRUE' and abs(float(sc['difference']))<=float(sc['tolerance'])
inv=list(csv.DictReader((root/'code/journal_supplement/archive_inventory.csv').open()))
for r in inv:
 if r['selected_path']:
  f=root/'code/journal_supplement'/r['selected_path'];assert hashlib.sha256(f.read_bytes()).hexdigest()==r['sha256']
print(json.dumps({'status':'PASS','files':len(list(root.rglob('*')))-sum(f.is_dir() for f in root.rglob('*')),'fit_attempts':24,'portable_replays':9,'qualified_validation_fits':9,'required_binary_numerical_checks':'7/7','extension_numerical_checks':'14/14','pareto_k_checks':'9/9','ensemble_mean_checks':'18/18','ensemble_cdf_checks':'27/27','pointwise_likelihood_checks':'9/9','original_smoke':'ok; BHM short fit retains one divergence','SPx':'source obtained; numerical results excluded from this submission','editable_metadata_hashed':False},indent=2))
