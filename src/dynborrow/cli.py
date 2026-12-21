"""Command-line entry points: validate datasets, list methods, run confirmed plans, self-test."""
from __future__ import annotations

import json
from pathlib import Path

import typer

from . import ENGINES_DIR, __version__
from .engine.runner import ExecutionRefused, run_plan
from .provenance import dataset_hash
from .register import MethodRegister
from .schemas import SchemaError, check_dataset

app = typer.Typer(add_completion=False, help="Dynamic borrowing dashboard — orchestration CLI")


@app.command("validate-dataset")
def validate_dataset(path: Path):
    ds = json.loads(path.read_text())
    try:
        warnings = check_dataset(ds, path.parent)
    except SchemaError as e:
        typer.echo(f"INVALID: {e}")
        raise typer.Exit(code=2)
    typer.echo(f"valid dataset {ds['dataset_id']} hash={dataset_hash(ds, path.parent)}")
    for w in warnings:
        typer.echo(f"  warning: {w}")
    reg = MethodRegister()
    typer.echo("compatibility:")
    for row in reg.compatibility(ds, dataset_dir=path.parent):
        flag = "yes" if row["compatible"] else "no "
        typer.echo(f"  [{flag}] {row['method_id']:<16} {row['status']:<22} {'; '.join(row['reasons'])}")


@app.command("methods")
def methods():
    reg = MethodRegister()
    typer.echo(f"register {reg.version} ({reg.updated})")
    for r in reg.table():
        typer.echo(f"  {r['method_id']:<16} {r['status']:<22} v{r['version']:<5} {r['review_row'] or '-':<4} {r['name']}  [{r['engines']}]")


@app.command("run")
def run(plan: Path, dataset: Path, out: Path = typer.Option(None, help="runs root (default: ./runs)"),
        allow_pending: bool = typer.Option(False, help="development mode: execute validation_pending methods"),
        workers: int = 1):
    pl = json.loads(plan.read_text())
    ds = json.loads(dataset.read_text())
    try:
        rec = run_plan(pl, ds, out_root=out, allow_pending=allow_pending, workers=workers, dataset_dir=dataset.parent)
    except (ExecutionRefused, SchemaError) as e:
        typer.echo(f"REFUSED: {e}")
        raise typer.Exit(code=3)
    typer.echo(f"run {rec.run_id}: {sum(r['status'] == 'ok' for r in rec.results)}/{len(rec.results)} configurations ok")
    for r in rec.results:
        if r["status"] == "ok":
            label, key = ("RD", "risk_difference") if "risk_difference" in r["estimates"] else ("MD", "mean_difference")
            rd = r["estimates"][key]
            typer.echo(f"  {r['config_id']:<28} {r['method_id']:<10} {label} {rd.get('mean', rd.get('estimate')):+.4f} {rd['interval']['type']} [{rd['interval']['lower']:+.4f}, {rd['interval']['upper']:+.4f}]  w={r.get('borrowing', {}).get('weight', {}).get('value')}")
        else:
            typer.echo(f"  {r['config_id']:<28} {r['method_id']:<10} FAILED: {r['error'][:200]}")


@app.command("selftest")
def selftest():
    import subprocess
    typer.echo(f"dynborrow {__version__}; engines at {ENGINES_DIR}")
    p = subprocess.run(["Rscript", str(ENGINES_DIR / "exec" / "run.R"), "--selftest"], cwd=str(ENGINES_DIR), capture_output=True, text=True)
    typer.echo(p.stdout or p.stderr)


if __name__ == "__main__":
    app()
