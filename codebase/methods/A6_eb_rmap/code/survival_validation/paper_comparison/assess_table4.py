from pathlib import Path
import csv,json,math,statistics
p=Path(__file__).resolve().parent;m=p.parent
x=list(csv.DictReader((m/'results/TTE_replicate_results_final.csv').open()))
c=list(csv.DictReader((p/'Table4_comparison_60_cells.csv').open()));out=[]
for r in c:
 h=float(r['hazard']);v=[a for a in x if float(a['hazard'])==h and a['method']==r['method']];N=len(v);es=[float(a['estimate']) for a in v];paper=float(r['paper_value']);metric=r['metric']
 if metric=='PoS':se=math.sqrt(paper*(1-paper)/N);rounding=.0005
 elif metric=='AbsoluteBias_x1000':se=statistics.stdev(es)/math.sqrt(N)*1000;rounding=.05
 else:se=statistics.stdev([(e-h)**2 for e in es])/math.sqrt(N)*1000;rounding=.05
 # Uses the rounded local paper-style values, so also allow its printed half-unit.
 tol=3*se+2*rounding;diff=abs(float(r['difference']))
 out.append(dict(**r,MCSE=se,tolerance=tol,within_tolerance=diff<=tol))
with (p/'Table4_MCSE_assessment.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
s={'cells':len(out),'within_tolerance':sum(a['within_tolerance'] for a in out),'rule':'3 times local MCSE + two rounding half-units; PoS SE uses paper proportion and N=1000; bias uses SD(estimator)/sqrt(N); MSE uses SD(squared error)/sqrt(N).','caveat':'Post-comparison descriptive assessment following repository MCSE guidance, not a prespecified independent confirmatory test. Paper MCSE/covariance and unrounded paper outputs unavailable. MSE SE approximates author sample-variance convention.'}
(p/'MCSE_summary.json').write_text(json.dumps(s,indent=2)+'\n');print(json.dumps(s,indent=2));assert len(out)==60 and all(a['within_tolerance'] for a in out)
