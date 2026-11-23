"""Local MCP facade over the existing statistical registry, gates, and R runner.

Default server exposes discovery/validation only. A trusted host can additionally
bind one confirmed plan and its dataset; clients cannot replace that approval.
"""
from __future__ import annotations

import argparse
import copy
import json
import threading
from pathlib import Path

from fastmcp import FastMCP

from ..agent.tools import PlanningToolbox
from ..engine.runner import gate_plan, run_plan
from ..provenance import plan_hash
from ..register import MethodRegister


def create_server(*, approved_plan=None, dataset=None, dataset_dir=None, out_root=None):
    server = FastMCP("DynBorrow statistical methods")
    register = MethodRegister()
    # R executes from engines/, so host-supplied relative paths must be anchored now.
    dataset_dir = Path(dataset_dir).resolve() if dataset_dir is not None else None
    out_root = Path(out_root).resolve() if out_root is not None else None

    @server.tool
    def list_statistical_methods() -> dict:
        """List registered methods, supported endpoints, readiness, and engine implementations."""
        return {"methods": [{"method_id": m.method_id, "name": m.name, "status": m.status,
                             "endpoints": m.endpoints, "engines": m.engines}
                            for m in register.methods.values()]}

    @server.tool
    def get_statistical_method(method_id: str) -> dict:
        """Get a method's parameter schema, assumptions, engine options, and support boundaries."""
        return register.get(method_id).doc()

    @server.tool
    def validate_analysis_plan(plan: dict, dataset: dict) -> dict:
        """Validate a draft against an inline dataset; this does not approve or execute it."""
        if dataset.get("participant_level"):
            return {"ok": False, "problems": ["Use dashboard validation for participant-file datasets"]}
        return PlanningToolbox(dataset, register).validate_plan(plan)

    if approved_plan is not None:
        plan, data = copy.deepcopy(approved_plan), copy.deepcopy(dataset)
        confirmation = plan.get("confirmation") or {}
        digest = plan_hash(plan)
        if not confirmation.get("confirmed_by") or confirmation.get("plan_hash") != digest:
            raise ValueError("MCP execution requires a host-approved plan with a matching confirmation hash")
        gate_plan(plan, data, register, dataset_dir=dataset_dir)
        lock = threading.Lock()
        saved = None

        @server.tool
        def run_approved_analysis() -> dict:
            """Execute the one host-approved analysis. Repeated calls return the same saved run."""
            nonlocal saved
            with lock:
                if saved is None:
                    saved = run_plan(plan, data, register=register, dataset_dir=dataset_dir,
                                     out_root=out_root).to_dict()
                return copy.deepcopy(saved)

    return server


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--approved-plan", type=Path)
    parser.add_argument("--dataset", type=Path)
    args = parser.parse_args()
    if bool(args.approved_plan) != bool(args.dataset):
        parser.error("--approved-plan and --dataset must be supplied together")
    kwargs = {}
    if args.approved_plan:
        kwargs = {"approved_plan": json.loads(args.approved_plan.read_text(encoding="utf-8")),
                  "dataset": json.loads(args.dataset.read_text(encoding="utf-8")),
                  "dataset_dir": args.dataset.parent}
    create_server(**kwargs).run(transport="stdio", show_banner=False)


if __name__ == "__main__":
    main()
