from pathlib import Path
import zipfile,subprocess,sys
m=Path(__file__).resolve().parents[2]/'code/survival_validation'
with zipfile.ZipFile(m/'runtime_evidence.zip') as z:
 for item in z.infolist():
  if Path(item.filename).is_absolute() or '..' in Path(item.filename).parts: raise ValueError(item.filename)
 z.extractall(m)
for script in ['verify.py','paper_comparison/compare_table4.py','paper_comparison/assess_table4.py']:
 subprocess.run([sys.executable,str(m/script)],check=True)
print('Requested A6 survival saved-evidence audit completed; see README for scope and interpretation.')
