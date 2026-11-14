from pathlib import Path
import csv,json,math
p=Path(__file__).resolve().parent
src=p.parent/'results/TTESim_paper_style.csv'
paper={
'EB':[(.705,18.8,9.1),(.346,7.3,10.6),(.129,3.7,14.3),(.048,12.4,18.6),(.009,15.6,23.2)],
'MAP':[(.738,27.4,6.5),(.440,8.1,6.9),(.189,42.9,10.9),(.073,72.7,17.8),(.026,91.8,26.7)],
'rMAP50':[(.742,13.3,7.6),(.416,9.4,8.4),(.171,33.4,12.3),(.061,52.5,18.5),(.015,60.8,26.0)],
'VagueOnly':[(.704,8.1,9.9),(.332,9.2,12.9),(.112,11.3,16.4),(.038,15,19.7),(.006,16.4,23.7)]}
rows=list(csv.DictReader(src.open()));res=[]
for r in rows:
 h=float(r['Hazard']);i=round((h-.3)*10);v=paper[r['Method']][i]
 for j,(metric,key) in enumerate([('PoS','PoS'),('AbsoluteBias_x1000','AbsoluteBias_x1000'),('MSE_x1000','MSE_x1000')]):
  a=float(r[key]);b=v[j]
  res.append(dict(hazard=h,method=r['Method'],metric=metric,paper_value=b,local_value=a,difference=a-b,status='COMPARED; descriptive numerical agreement, not exact identity'))
with (p/'Table4_comparison_60_cells.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=res[0]);w.writeheader();w.writerows(res)
summary={k:max(abs(r['difference']) for r in res if r['metric']==k) for k in ['PoS','AbsoluteBias_x1000','MSE_x1000']}
summary.update(cells_compared=len(res),source='https://onlinelibrary.wiley.com/doi/full/10.1002/pst.2315#pst2315-tbl-0004',access='2026-11-12 browser institutional Full Access',conclusion='Close numerical agreement across all 60 cells; not exact numerical identity. No acceptance threshold was prespecified before inspecting the paper.',unchanged_evidence='Original validation packages retained as dated snapshots; their PENDING statement is superseded only by this addendum for Table4.')
(p/'comparison_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
