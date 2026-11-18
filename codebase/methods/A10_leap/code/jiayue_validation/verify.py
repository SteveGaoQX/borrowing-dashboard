"""Audit compact saved evidence only; no installations or new MCMC."""
from pathlib import Path
import csv, hashlib, json, math, sys
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
errors=[]
def check(ok,message):
    if not ok: errors.append(message)
def read(name):
    with (HERE/name).open() as f:return list(csv.DictReader(f))
def close(a,b):return math.isclose(float(a),float(b),rel_tol=1e-9,abs_tol=1e-11)
try:
    manifest=json.loads((HERE/'MANIFEST_SHA256.json').read_text())
    check(all(Path(n).name not in {'README.md','status.json','MANIFEST_SHA256.json'} for n in manifest),'Editable metadata included in manifest')
    for name,digest in manifest.items():
        p=ROOT/name
        check(p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==digest,'Missing/changed evidence: '+name)
    inputs=read('input.csv');curr=[r for r in inputs if r['cohort']=='current'];hist=[r for r in inputs if r['cohort']=='historical']
    check(len(curr)==60 and len(hist)==230 and sum(int(r['treat']) for r in curr)==30 and all(r['treat']=='0' for r in hist),'Input design mismatch')
    fraction=1-sum(int(r['simulated_shifted']) for r in hist)/len(hist)
    smoke=json.loads((ROOT/'smoke_result.json').read_text())
    check(smoke['status']=='ok' and smoke['package_version']=='0.2.0','Native smoke did not pass')
    check(abs(smoke['numbers']['simulated_exchangeable_fraction']-fraction)<1e-7,'Smoke/input latent-fraction mismatch')
    fits=read('fits.csv');by_id={r['fit_id']:r for r in fits}
    check(len(fits)==12 and len(by_id)==12,'Expected one row per 12 retained execution records')
    replays=[r for r in fits if r['execution']=='diagnostic_replay']
    check(len(replays)==5 and all(r['exact_draw_replay']=='true' for r in replays),'Expected five exact diagnostic replays')
    for r in fits:
        check(float(r['elapsed_seconds'])>=0,'Invalid elapsed time: '+r['fit_id'])
        if r['summary_ref']:
            check(r['summary_ref'] in by_id and r['summary_ref']!=r['fit_id'],'Invalid summary reference')
            for k in ('seed','model','chains','warmup','sampling','gamma_lower','gamma_upper','a0','adapt_delta','max_treedepth'):
                check(r[k]==by_id[r['summary_ref']][k],'Replay settings differ: '+r['fit_id']+'/'+k)
        if r['diagnostics_captured']=='true':
            check(int(r['divergences'])==0 and int(r['max_depth_hits'])==0 and float(r['min_ebfmi'])>=.3,'Sampler diagnostic failure: '+r['fit_id'])
    ext=by_id['smoke_extended']
    check(float(ext['all_max_rhat'])<1.01 and float(ext['all_min_bulk_ess'])>=400,'Extended convergence failed')
    check(int(ext['chains'])==4 and int(ext['sampling'])==8000,'Extended sampling plan mismatch')
    comparisons=read('comparisons.csv');check(len(comparisons)==6,'Expected six coefficient comparisons')
    expected={(a,b,c) for a,b in [('gamma_near_one','pooling'),('gamma_near_zero','no_borrow')] for c in ['intercept','treat','x']}
    check({(r['leap_fit'],r['reference_fit'],r['coefficient']) for r in comparisons}==expected,'Comparison identities mismatch')
    for r in comparisons:
        a=by_id[r['leap_fit']];b=by_id[r['reference_fit']];c=r['coefficient']
        diff=float(a[c+'_mean'])-float(b[c+'_mean']);tol=3*math.hypot(float(a[c+'_mcse']),float(b[c+'_mcse']))
        check(close(diff,r['difference']) and close(tol,r['tolerance']) and abs(diff)<=tol and r['pass_check']=='true','MCSE comparison failed: '+str(r))
        for f in [a,b]:
            check(float(f[c+'_rhat'])<1.01 and float(f[c+'_ess_bulk'])>=400,'Selected coefficient diagnostics failed')
            check(int(f['chains'])==4 and int(f['warmup'])==2000 and int(f['sampling'])==4000,'Limit sampling plan mismatch')
            check(f['fit_id']+'_replay' in by_id,'Missing recorded sampler replay')
    check(by_id['gamma_near_one']['gamma_lower']=='0.999' and by_id['gamma_near_zero']['gamma_upper']=='0.001','Near-boundary settings mismatch')
    source=read('survival_sources.csv')[0]
    check(source['code_status']=='not_found_in_checked_sources' and source['comparison_status']=='not_run','Survival finding changed')
    env=json.loads((HERE/'environment.json').read_text())
    check(env['packages']['hdbayes']=='0.2.0' and env['CmdStan']=='2.40.0','Execution version mismatch')
    # Continuous evidence: five native fits, eight limit and eight independent checks.
    continuous=read('continuous_fits.csv');cont={r['fit_id']:r for r in continuous}
    check(len(continuous)==5 and len(cont)==5,'Expected five continuous fits')
    cc=read('continuous_input.csv');cur=[r for r in cc if r['cohort']=='current'];his=[r for r in cc if r['cohort']=='historical']
    check(len(cur)==100 and len(his)==200 and sum(int(r['treat']) for r in cur)==50,'Continuous design mismatch')
    for r in continuous:
        check(int(r['chains'])==4 and int(r['warmup'])==2000 and int(r['sampling'])==4000,'Continuous sampling plan mismatch')
        check(float(r['all_max_rhat'])<1.01 and float(r['all_min_bulk_ess'])>=400,'Continuous convergence failure: '+r['fit_id'])
        check(int(r['divergences'])==0 and int(r['max_depth_hits'])==0 and float(r['min_ebfmi'])>=.3,'Continuous sampler failure: '+r['fit_id'])
    quadrature=read('continuous_quadrature.csv');quad={(r['reference_fit'],r['coefficient']):r for r in quadrature}
    expected_quantities={'intercept','treat','x','variance'}
    check(set(quad)=={(f,c) for f in ['continuous_pooling','continuous_no_borrow'] for c in expected_quantities},'Independent-reference identities mismatch')
    cx=read('continuous_comparisons.csv');check(len(cx)==16,'Expected 16 continuous comparisons')
    check(sum(r['check']=='bounded_limit' for r in cx)==8 and sum(r['check']=='independent_quadrature' for r in cx)==8,'Continuous check types mismatch')
    for r in cx:
        a=cont[r['fit']];c=r['coefficient'];check(c in expected_quantities,'Unexpected continuous coefficient')
        if r['check']=='bounded_limit':
            b=cont[r['reference']];diff=float(a[c+'_mean'])-float(b[c+'_mean']);tol=3*math.hypot(float(a[c+'_mcse']),float(b[c+'_mcse']))
        else:
            q=quad[(a['fit_id'],c)];diff=float(a[c+'_mean'])-float(q['reference_mean']);tol=3*float(a[c+'_mcse'])+max(1e-9,10*float(q['numerical_stability']))
            check(float(q['numerical_stability'])<1e-7,'Unstable reference quadrature')
        check(close(diff,r['difference']) and close(tol,r['tolerance']) and abs(diff)<=tol and r['pass']=='TRUE','Continuous comparison failed: '+str(r))
except (KeyError,ValueError,OSError,TypeError) as exc:
    errors.append(str(exc))
print(json.dumps({'status':'FAIL' if errors else 'PASS','hashed_files':len(manifest) if 'manifest' in globals() else 0,'execution_rows':len(fits) if 'fits' in globals() else 0,'limit_checks':len(comparisons) if 'comparisons' in globals() else 0,'continuous_execution_rows':len(continuous) if 'continuous' in globals() else 0,'continuous_limit_and_reference_checks':len(cx) if 'cx' in globals() else 0,'editable_metadata_hashed':False,'scope':'Saved compact tables and arithmetic; raw-chain diagnostics not independently recomputed','errors':errors},indent=2))
sys.exit(bool(errors))
