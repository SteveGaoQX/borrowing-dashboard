import pytest

from dynborrow.register import MethodRegister, ParamError, STATUSES
from dynborrow.schemas import SchemaError, check_dataset, check_plan


def test_example_dataset_valid(dataset):
    warnings = check_dataset(dataset)
    assert any("participant-level" in w for w in warnings)


def test_dataset_semantic_errors(dataset):
    bad = dict(dataset, current={"treatment": {"n": 10, "x": 11}, "control": {"n": 10, "x": 1}})
    with pytest.raises(SchemaError):
        check_dataset(bad)


def test_register_statuses_and_params():
    reg = MethodRegister()
    assert {m.status for m in reg.methods.values()} <= set(STATUSES)
    assert {m.method_id for m in reg.executable()} == {"NO_BORROW", "FULL_POOL", "PP_FIXED", "NPP", "RMAP", "SAM", "PSCL", "PS_SAM", "TEST_THEN_POOL", "COMMENSURATE", "DISCOUNT_PRIOR", "SURV_EXNEX", "PSKM", "SREC", "PS_PP", "PS_COMMENSURATE", "EB_RMAP", "ELASTIC_PRIOR", "COMMENSURATE_SURV", "LEAP", "TAN_TWO_STEP", "CWPP", "EB_PP"}
    assert reg.validate_params("PP_FIXED", {"a0": 0.5}) == {"a0": 0.5, "adjust": True, "engine": "hdbayes"}   # PP_FIXED 2.0
    assert reg.validate_params("PP_FIXED", {"a0": 0.5, "engine": "analytic"}) == {"a0": 0.5, "adjust": True, "engine": "analytic"}
    with pytest.raises(ParamError):
        reg.validate_params("PP_FIXED", {"a0": 1.5})
    with pytest.raises(ParamError):
        reg.validate_params("SAM", {})  # delta required
    assert reg.validate_params("NPP", {})["a0_prior"] == {"dist": "beta", "a": 1, "b": 1}


def test_compatibility_explains_exclusions(dataset):
    reg = MethodRegister()
    rows = {r["method_id"]: r for r in reg.compatibility(dataset)}
    assert rows["PP_FIXED"]["compatible"]
    for m in ("PSCL", "PS_SAM"):
        assert not rows[m]["compatible"] and any("participant-level" in r for r in rows[m]["reasons"])
    no_hist = dict(dataset, historical=[])
    rows = {r["method_id"]: r for r in reg.compatibility(no_hist)}
    assert rows["NO_BORROW"]["compatible"] and not rows["FULL_POOL"]["compatible"]


def test_plan_schema(dataset, plan_factory):
    plan = plan_factory(dataset, [{"config_id": "a", "method_id": "PP_FIXED", "role": "primary", "params": {"a0": 0.5}, "label": "PP"}])
    check_plan(plan)
    dup = plan_factory(dataset, [{"config_id": "a", "method_id": "PP_FIXED", "role": "primary", "params": {"a0": 0.5}, "label": "PP"}] * 2)
    with pytest.raises(SchemaError):
        check_plan(dup)


def test_ps_commensurate_compatibility_needs_covariates_and_refuses_record_columns():
    import json
    from pathlib import Path
    reg = MethodRegister()
    ds = json.loads((Path(__file__).resolve().parents[1] / "examples" / "datasets" / "synthetic_pscl_imbalanced_v1.json").read_text())
    row = lambda d: next(r for r in reg.compatibility(d) if r["method_id"] == "PS_COMMENSURATE")
    assert row(ds)["compatible"]
    for covs, why in ((["x1", "outcome"], "record column"), ([], "at least one covariate")):
        bad = json.loads(json.dumps(ds)); bad["participant_level"]["columns"]["covariates"] = covs
        r = row(bad)
        assert not r["compatible"] and any(why in x for x in r["reasons"]), r


def test_ps_commensurate_priors_must_be_complete():
    reg = MethodRegister()
    with pytest.raises(ParamError):
        reg.validate_params("PS_COMMENSURATE", {"tau_prior": {"shape": 2}}, "binary")
    with pytest.raises(ParamError):
        reg.validate_params("PS_COMMENSURATE", {"trt_prior": {"sd": 5}}, "binary")
    reg.validate_params("PS_COMMENSURATE", {"tau_prior": {"dist": "gamma", "shape": 2, "rate": 1}, "route": "matching"}, "binary")


def test_an_approved_plan_records_the_engine_and_the_method_version():
    """What the analyst approves is what runs: a drafted plan carries each configuration's method version and, where the
    method has engines, the engine (the default unless named), inside the plan hash. The gate refuses a configuration
    approved under another major version, and one from before pinning (no method_version) that leaves to its default a
    parameter whose default changed on this endpoint (register default_changes); naming it settles that."""
    import copy
    import json
    from dynborrow import EXAMPLES_DIR
    from dynborrow.engine.runner import ExecutionRefused, approval_issues, gate_plan
    from dynborrow.plans import example_plan
    reg = MethodRegister()
    ds = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_concordant_v1.json").read_text())
    plan = example_plan(ds, dataset_dir=EXAMPLES_DIR / "datasets", status="confirmed")
    by = {c["method_id"]: c for c in plan["configurations"]}
    assert all(c["method_version"] == reg.get(c["method_id"]).version for c in plan["configurations"])
    # summary data: the calculation from the summaries is recorded (tests/test_data_route.py has the records cases)
    assert by["PP_FIXED"]["params"]["engine"] == "analytic" and by["NPP"]["params"]["engine"] == "quadrature"
    assert by["NO_BORROW"]["params"]["engine"] == "analytic" and by["FULL_POOL"]["params"]["engine"] == "analytic"
    assert "engine" not in by["SAM"]["params"]                                  # no engine choice: nothing added
    check_plan(plan)
    assert reg.pin_plan(plan, "binary", ds) == plan                                 # idempotent
    named = reg.pin_configuration({**by["PP_FIXED"], "params": {"a0": 0.5, "engine": "analytic"}}, "binary")
    assert named["params"]["engine"] == "analytic"                             # a named engine is kept
    gate_plan(plan, ds, reg, dataset_dir=EXAMPLES_DIR / "datasets")             # pinned now: passes
    # approved under PP_FIXED 1.2: refused (a major version changes the model or a default)
    old = copy.deepcopy(plan)
    next(c for c in old["configurations"] if c["method_id"] == "PP_FIXED")["method_version"] = "1.2"
    with pytest.raises(ExecutionRefused, match="approved under PP_FIXED 1.2"):
        gate_plan(old, ds, reg, dataset_dir=EXAMPLES_DIR / "datasets")
    # a plan from before pinning (the saved example run): PP_FIXED leaves the engine to its default, which changed on
    # binary in 2.0; refused until approved again or the engine is named
    saved = json.loads((EXAMPLES_DIR / "runs" / "synthetic_concordant_v1" / "plan.json").read_text())
    assert not any("method_version" in c for c in saved["configurations"])
    with pytest.raises(ExecutionRefused, match="approved without a recorded method version"):
        gate_plan(saved, ds, reg, dataset_dir=EXAMPLES_DIR / "datasets")
    pp = next(c for c in saved["configurations"] if c["method_id"] == "PP_FIXED")
    assert "PP_FIXED 2.0 on binary" in approval_issues(pp, reg, "binary")
    # the anchors' default engine changed on every endpoint in 2.0 (closed form -> hdbayes); naming it settles it
    for mid in ("NO_BORROW", "FULL_POOL"):
        a = next(c for c in saved["configurations"] if c["method_id"] == mid)
        assert all(f"{mid} 2.0 on {e}" in approval_issues(a, reg, e) for e in ("binary", "continuous", "survival"))
        assert approval_issues({**a, "params": {"engine": "analytic"}}, reg, "binary") is None
    assert approval_issues({**pp, "params": {**pp["params"], "engine": "analytic"}}, reg, "binary") is None
    # NPP's default engine changed on continuous and survival in 2.0 and on binary in 3.0: the saved plan's NPP, which
    # names no engine, is ambiguous on every endpoint; naming the engine settles it
    npp = next(c for c in saved["configurations"] if c["method_id"] == "NPP")
    assert "NPP 3.0 on binary" in approval_issues(npp, reg, "binary") and "NPP 2.0 on continuous" in approval_issues(npp, reg, "continuous")
    assert approval_issues({**npp, "params": {**npp["params"], "engine": "quadrature"}}, reg, "binary") is None
    # PP_FIXED 3.0 (binary intercept prior): a plan approved under 2.0 is refused, as for any major version
    pp2 = {**by["PP_FIXED"], "method_version": "2.0"}
    assert "approved under PP_FIXED 2.0" in approval_issues(pp2, reg, "binary")
    # unpinned and naming engine hdbayes: the binary model of that engine changed in 3.0 (intercept prior), so naming it
    # does not settle it; the reference engine and the other endpoints (model unchanged) do
    # binary NPP: a setting of another engine, or an a0 grid R would reject, is refused before anything runs
    from dynborrow.register import endpoint_param_issues
    npp_issue = lambda p: endpoint_param_issues("NPP", reg.validate_params("NPP", p, "binary"), "binary")
    assert npp_issue({}) == [] and npp_issue({"engine": "quadrature", "grid_size": 401}) == []
    assert npp_issue({"grid_size": 401}) == ["NPP on binary: grid_size applies only for engine quadrature"]
    assert npp_issue({"engine": "quadrature", "a0_grid": [0, 0.5, 1]}) == ["NPP on binary: a0_grid applies only for engine hdbayes"]
    assert npp_issue({"engine": "quadrature", "mcmc": {"chains": 2}}) == ["NPP on binary: mcmc applies only for engine hdbayes or BayesPPD or NPP"]
    assert "increase strictly" in npp_issue({"a0_grid": [0, 0.5, 0.3, 1]})[0]
    stray = copy.deepcopy(plan)
    next(c for c in stray["configurations"] if c["method_id"] == "NPP")["params"]["a0_grid"] = [0, 0.5, 1]   # summary data: quadrature
    with pytest.raises(ExecutionRefused, match="a0_grid applies only for engine hdbayes"):
        gate_plan(stray, ds, reg, dataset_dir=EXAMPLES_DIR / "datasets")
    hd = {**pp, "params": {**pp["params"], "engine": "hdbayes"}}
    assert "runs engine hdbayes, whose model changed in PP_FIXED 3.0 on binary" in approval_issues(hd, reg, "binary")
    assert approval_issues(hd, reg, "continuous") is None and approval_issues(hd, reg, "survival") is None


def test_register_prose_lists_are_quoted_sentences():
    """assumptions, support_boundaries and validation_evidence are prose. In a YAML flow list an unquoted ", " ends an
    item and an unquoted ": " makes a dict, so a sentence can silently load as pieces. Read the source itself: every item
    is a plain scalar, and every item of a flow list is quoted, so what loads is exactly what is written between quotes."""
    import yaml
    from dynborrow.register import REGISTER_PATH
    root = yaml.compose(REGISTER_PATH.read_text())
    methods = dict((k.value, v) for k, v in root.value)["methods"] if isinstance(root, yaml.MappingNode) else root
    bad = []
    for m in methods.value:
        fields = {k.value: v for k, v in m.value}
        for key in ("assumptions", "support_boundaries", "validation_evidence"):
            node = fields.get(key)
            if node is None:
                continue
            where = f"{fields['method_id'].value}.{key} (line {node.start_mark.line + 1})"
            if not isinstance(node, yaml.SequenceNode):
                bad.append(f"{where}: not a list")
                continue
            for item in node.value:
                if not isinstance(item, yaml.ScalarNode):
                    bad.append(f"{where}: an item loads as a {type(item).__name__}")
                elif node.flow_style and item.style not in ('"', "'"):
                    bad.append(f"{where}: unquoted flow-list item {item.value[:60]!r}")
    assert not bad, "\n".join(bad)


def test_map_sampler_warmup_below_iter():
    """RBesT::gMAP needs iterations after the warmup: SAM and RMAP refuse warmup >= iter, defaults included."""
    from dynborrow.register import MethodRegister, endpoint_param_issues
    reg = MethodRegister()
    issue = lambda m, mc, ep="binary": endpoint_param_issues(m, reg.validate_params(m, {"mcmc": mc, **({"delta": 0.1} if m == "SAM" else {})}, ep), ep)
    assert issue("SAM", {"iter": 500}) and "below iter" in issue("SAM", {"iter": 500})[0]
    assert issue("RMAP", {"warmup": 7000}) and issue("SAM", {"warmup": 6000}, "continuous")
    assert issue("SAM", {"iter": 3000, "warmup": 1000}) == [] and issue("RMAP", {}) == []
    assert issue("SAM", {"iter": 500.0})                       # an integer-valued number passes the schema as an integer
