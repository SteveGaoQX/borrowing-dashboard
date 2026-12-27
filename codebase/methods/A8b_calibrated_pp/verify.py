"""Audit the retained CPP evidence and LF-normalized file hashes; no sampling."""
from pathlib import Path
import csv, hashlib, json
ROOT = Path(__file__).resolve().parent

def rows(path):
    with (ROOT / path).open(newline='') as f:
        return list(csv.DictReader(f))

def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest()

manifest = json.loads((ROOT / 'MANIFEST_SHA256.json').read_text())
for path, expected in manifest.items():
    assert digest(ROOT / path) == expected, f'Hash mismatch: {path}'
targets = rows('code/cppborrowpaper/inst/extdata/paper_targets.csv')
assert len(targets) == 100 and all(r['method'] == 'CPP' for r in targets)
assert all(r['sd0'] == '' for r in targets if r['endpoint'] == 'binary')
normal = rows('runs/normal_results.csv')
plan = rows('runs/plan_b_results.csv')
assert len(normal) == 50 and len(plan) == 40
assert all(int(r['trials']) == 10000 for r in normal + plan)
assert all(r['policy'] == 'cumulative' for r in normal)
assert all(r['mapping'] == 'log_RR' for r in plan)
for table, actual, expected in [(2,normal,(4.2202,8.37,3.0326,16.536)),
                                (3,plan,(1.189,2.89,7.02925,16.02))]:
    errors, sizes, seen = [], [], set()
    for r in actual:
        if int(r['table']) != table: continue
        keys = ['mu0','m','mu_test'] + (['sd0'] if table != 3 else [])
        key = tuple(float(r[k]) for k in keys)
        assert key not in seen; seen.add(key)
        match = [t for t in targets if int(t['table']) == table and all(float(t[k]) == float(r[k]) for k in keys)]
        assert len(match) == 1
        errors.append(100 * abs(float(r['probability']) - float(match[0]['paper_probability'])))
        sizes.append(abs(float(r['mean_n_per_arm']) - float(match[0]['paper_n_per_arm'])))
    got = (sum(errors)/len(errors),max(errors),sum(sizes)/len(sizes),max(sizes))
    assert max(abs(a-b) for a,b in zip(got,expected)) < 1e-8, (table,got)
    print(f'Table {table}: {len(errors)} cells; probability MAE/max {got[0]:.4f}/{got[1]:.4f} percentage points')
literal = rows('runs/binary_literal.csv')
assert len(literal) == 10 and all(float(r['unconstrained_b']) < 0 for r in literal)
cal = rows('runs/plan_b_calibration.csv')
assert len(cal) == 10 and sum(r['ok'] == 'TRUE' for r in cal) == 8
assert len(rows('runs/normal_calibration.csv')) == 10
audit = rows('runs/printed_normal_audit.csv')
assert len(audit) == 10
assert sum(int(r['trials']) for r in audit) == 100000
assert all(int(r['invalid_df']) == int(r['trials']) == 10000 for r in audit)
assert all(float(r['max_df']) <= 0 for r in audit)
assert all(r['probability'] == r['mean_n_per_arm'] == 'NA' for r in audit)
status = rows('runs/printed_table_status.csv')
assert len(status) == 50 and sum(r['table'] == '2' for r in status) == 50
assert all(r['probability'] == r['mean_n_per_arm'] == 'NA' for r in status)
assert len({(r['table'], r['mu0'], r['m'], r['sd0'], r['mu_test']) for r in status}) == 50
for r in rows('runs/printed_examples.csv'):
    n, m, d = (float(r[k]) for k in ['n','m','delta'])
    N = n + d*m
    Q = d*m*n/N*(float(r['historical_mean'])-float(r['current_mean']))**2 + d*m*float(r['historical_variance']) + n*float(r['current_variance'])
    location = (n*float(r['current_mean'])+d*m*float(r['historical_mean']))/N
    scale = (Q/(N*(N-2)))**.5
    assert abs(float(r['df'])-(d*m-2)) < 1e-10
    assert abs(float(r['scale'])-scale) < 1e-12
    assert abs(float(r['location'])-location) < 1e-12
for r in literal:
    import math
    b = (math.log(.99/.01)-math.log(.001/.999))/(math.log(float(r['sd']))-math.log(float(r['sc'])))
    assert abs(b-float(r['unconstrained_b'])) < 1e-9
alt = rows('runs/printed_recalibrated_audit.csv')
assert len(alt) == 10 and all(int(r['invalid_df']) > 0 for r in alt)
assert min(int(r['invalid_df']) for r in alt) == 435
assert max(int(r['invalid_df']) for r in alt) == 9995
print(f'Audit passed: {len(manifest)} hashes; 100000 invalid printed normal posteriors; binary main blocked in 10/10 settings.')
