"""Parameter guide of a plan: for every method the plan runs or asks the analyst about, each main parameter with the value
this plan uses and where it comes from, the range the register accepts, the default, and what the parameter does.

Built by the program from the method register (the parameter schemas and each method's param_guide); no model is
involved, and nothing here changes a plan. The "what it does" sentences live in methods.yaml; the engine runs behind
their directions are in docs/design/PARAMETER_GUIDE.md.
"""
from __future__ import annotations

import json
import re
from typing import Any

from .engine.runner import sensitivity_changes
from .register import MethodRegister
from .screening import ANCHORS, UNSET_DEFAULTS


# a prior is printed with its arguments in the distribution's own order, whatever order the plan's JSON has them in
_DISTS = {"beta": ("Beta", ("a", "b")), "halfnormal": ("HalfNormal", ("scale",)), "gamma": ("Gamma", ("shape", "rate")),
          "normal": ("N", ("mean", "sd"))}


def _is_number(v: Any) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


# time points are shown as entered: a Kaplan-Meier curve can jump between 13.1644 and 13.164399999
TIME_POINTS = {"tau", "t_star"}


def time_point_text(v: Any) -> str:
    if _is_number(v) and not isinstance(v, bool):
        r = repr(float(v))
        return r[:-2] if r.endswith(".0") else r
    return show_value(v)


def show_value(v: Any) -> str:
    """A parameter value as an analyst reads it: Beta(1, 1), HalfNormal(0.5), N(0, 10), a list, a compact number."""
    if isinstance(v, bool):
        return "true" if v else "false"
    if _is_number(v):
        return f"{v:g}"
    if isinstance(v, str):
        return v
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(show_value(x) for x in v) + "]"
    if isinstance(v, dict):
        dist = str(v.get("dist", "normal" if set(v) == {"mean", "sd"} else "")).lower()
        name, args = _DISTS.get(dist, (None, ()))
        if name and set(v) - {"dist"} == set(args) and all(_is_number(v[a]) for a in args):
            return f"{name}({', '.join(f'{v[a]:g}' for a in args)})"
        return json.dumps(v, sort_keys=True, separators=(", ", ": "))
    return str(v)


def _bounds(prop: dict) -> str:
    """The numeric range of a schema property: [0, 1], > 0, >= 1 ... ('' when it has none)."""
    lo, lo_open = (prop["exclusiveMinimum"], True) if "exclusiveMinimum" in prop else (prop.get("minimum"), False)
    hi, hi_open = (prop["exclusiveMaximum"], True) if "exclusiveMaximum" in prop else (prop.get("maximum"), False)
    if lo is not None and hi is not None:
        return f"{'(' if lo_open else '['}{lo:g}, {hi:g}{')' if hi_open else ']'}"
    if lo is not None:
        return f"{'>' if lo_open else '>='} {lo:g}"
    if hi is not None:
        return f"{'<' if hi_open else '<='} {hi:g}"
    return ""


def _alternatives(prop: dict) -> list[str]:
    """The alternatives of an anyOf field, e.g. ['a number > 0', 'unit_information', 'wide']."""
    out = []
    for a in prop.get("anyOf", []):
        if "const" in a:
            out.append(show_value(a["const"]))
        elif "enum" in a:
            out += [show_value(x) for x in a["enum"]]
        elif a.get("type") in ("number", "integer"):
            out.append("a number" + (f" {_bounds(a)}" if _bounds(a) else ""))
    return out


def allowed_text(prop: dict) -> str:
    """What the register accepts for one parameter, from its JSON schema."""
    if "const" in prop:
        return f"fixed at {show_value(prop['const'])}"
    if "enum" in prop:
        return "one of: " + ", ".join(show_value(x) for x in prop["enum"])
    if "oneOf" in prop:
        single = next((alt for alt in prop["oneOf"] if alt.get("type") != "array"), prop["oneOf"][0])
        return allowed_text(single) + ", or a list with one value each"
    kind = prop.get("type")
    if kind == "boolean":
        return "true or false"
    if kind in ("number", "integer"):
        b = _bounds(prop)
        return ("whole number" if kind == "integer" else "number") + (f" in {b}" if b[:1] in "[(" and b else f" {b}" if b else "")
    if kind == "array":
        items = allowed_text(prop.get("items") or {})
        n = prop.get("minItems")
        return (f"{n} values" if n and n == prop.get("maxItems") else "a list") + (f", each a {items}" if items else "")
    if kind == "object" or "properties" in prop:
        sub = prop.get("properties") or {}
        dist = sub.get("dist") or {}
        name = dist.get("const") or (dist.get("enum") or [None])[0] or ("normal" if set(sub) == {"mean", "sd"} else None)
        known, args = _DISTS.get(str(name).lower(), (None, ()))
        parts = [k for k in sub if k != "dist"]
        if known and set(parts) == set(args):
            name, parts = known, list(args)
        limits = [f"{k} {_bounds(sub[k])}" if _bounds(sub[k]) else f"{k}: " + " or ".join(_alternatives(sub[k]))
                  for k in parts if _bounds(sub[k]) or "anyOf" in sub[k]]
        head = f"{name}({', '.join(parts)})" if name else "{" + ", ".join(parts) + "}"
        return head + (" with " + ", ".join(limits) if limits else "")
    return ""


def _mentioned(text: str, word: str) -> bool:
    return re.search(rf"(?<![A-Za-z0-9_]){re.escape(word)}(?![A-Za-z0-9_])", text) is not None


def parameter_guide(plan: dict, dataset: dict, register: MethodRegister | None = None) -> list[dict]:
    """One entry per method: {"method_id", "config_id", "label", "rows", "technical"}.

    rows: one per parameter that has guide text, the ones this plan touches first (set in the plan, asked for, or in a
    grid), then the untouched ones in the schema's order: {"param", "value", "source", "allowed", "default", "effect",
    "grid", "needs_value"}. A parameter that is "used only when" another setting holds is listed only then. source is "set in the plan", "register default", "engine default"
    (neither the plan nor the register sets it: the value reads "not set", or names the engine's rule) or "needs your value" (a blocking missing specification names it).
    grid: the values the plan's sensitivity grid adds for this parameter. technical: the names of the method's other
    parameters: MCMC and numerical-accuracy settings only (tests/test_param_guide.py keeps it to those; anything that
    changes the model or the borrowing, an engine choice included, has guide text).

    Methods come from the plan's configurations (the anchors are left out: their only settings are the engine, adjust and MCMC), then from its missing
    specifications: a method the agent held back because a required value is missing gets its entry too, so the
    analyst sees the range and the meaning of the value being asked for."""
    register = register or MethodRegister()
    endpoint = dataset["endpoint"]["type"]
    grids: dict[tuple[str, str], list] = {}
    for s in plan.get("sensitivity", []) or []:
        for change in sensitivity_changes(s):      # a set of several settings adds each of its values to its parameter
            for key, v in change.items():
                vals = grids.setdefault((s["base_config_id"], key), [])
                if v not in vals:
                    vals.append(v)

    def entry(method_id: str, config: dict | None, asked: set[str]) -> dict | None:
        try:
            method = register.get(method_id)
        except KeyError:
            return None
        schema = method.params_schema_for(endpoint) or {}
        props, required, guide = schema.get("properties") or {}, set(schema.get("required") or []), method.param_guide
        params = (config or {}).get("params") or {}
        from .data_route import ROUTED_METHODS, offered_settings, routed_engine
        routed = routed_engine(method_id, dataset, params) if method_id in ROUTED_METHODS and "engine" in props else None
        if routed:
            # only the settings the engine this plan runs reads (the calculation from the summaries reads fewer); a setting
            # the plan sets anyway is still listed, so the gate's refusal can be read against it
            offered = offered_settings(method_id, endpoint, params.get("engine") or routed)
            if offered is not None:
                props = {k: v for k, v in props.items() if k in offered or k in params}
        try:
            effective = register.validate_params(method_id, params, endpoint)
        except Exception:                  # e.g. a required value is still missing
            effective = dict(params)
        derived_values, set_notes = {}, {}
        if method_id == "SAM" and endpoint in ("binary", "continuous") and params.get("informative_prior") == "map" \
                and len(dataset.get("historical") or []) < 2:
            # SAM 2.0: map asked for with one historical study uses the study itself; the MAP settings are not in force
            effective["informative_prior"] = "pooled_beta" if endpoint == "binary" else "pooled_normal"
            set_notes["informative_prior"] = " (one historical study: the study itself is used, no MAP fit)"
        if method_id == "SAM" and endpoint in ("binary", "continuous") and "informative_prior" not in params:
            # SAM 2.0: the MAP prior by default with two or more historical studies, the study itself with one
            several = len(dataset.get("historical") or []) >= 2
            effective["informative_prior"] = "map" if several else ("pooled_beta" if endpoint == "binary" else "pooled_normal")
            derived_values["informative_prior"] = ("map (two or more historical studies)" if several else
                                                   "the historical study itself (one study)")
        unused = set()
        if method_id in ("SAM", "RMAP") and endpoint in ("binary", "continuous"):
            # the MAP fit's engine defaults (engines/R/14_engine_rmap.R map_with_defaults, 22_engines_continuous.R); one
            # historical study is used directly, with no MAP fit and so no heterogeneity prior
            if len(dataset.get("historical") or []) >= 2:
                derived_values.setdefault("tau_prior", "HalfNormal(1) on the logit scale" if endpoint == "binary"
                                          else "HalfNormal(σ_h / 2), σ_h the external reference SD")
                derived_values.setdefault("n_components", "4")
            else:
                unused = {"tau_prior", "n_components"}
        rows = []
        for key, prop in props.items():
            if key not in guide:
                continue
            only_when = re.search(r"used only when (\w+) = (\w+)", guide[key])
            if only_when and key not in params and key not in asked and str(effective.get(only_when.group(1))) != only_when.group(2):
                continue                   # not in force here; a parameter the plan sets or asks for is always listed
            if key == "engine" and routed and key not in params:
                value, source = f"{routed} (chosen from the data)", "register default"
            elif key in params:
                value, source = (time_point_text(params[key]) if key in TIME_POINTS else show_value(params[key])) + set_notes.get(key, ""), "set in the plan"
            elif key in asked or (config is None and key in required):
                value, source = "—", "needs your value"
            elif "default" in prop:
                value, source = show_value(prop["default"]), "register default"
            else:
                derived = UNSET_DEFAULTS.get((method_id, endpoint)) if key == "delta" else derived_values.get(key)
                value, source = (derived or "not set"), "engine default"
            if key in unused:             # whatever the plan or the register says, the engine does not use it here
                note = "not used: one historical study"
                value = note if value == "not set" else (f"{value}; {note}" if source == "needs your value" else f"{value}, {note}")
            rows.append({"param": key, "value": value, "source": source, "allowed": allowed_text(prop),
                         "default": "required, no default" if key in required else (show_value(prop["default"]) if "default" in prop else "engine default"),
                         "effect": guide[key], "grid": list(grids.get(((config or {}).get("config_id"), key), [])),
                         "needs_value": source == "needs your value"})
        if not rows and not props:
            return None
        rows.sort(key=lambda r: not (r["needs_value"] or r["source"] == "set in the plan" or r["grid"]))   # stable: touched first
        return {"method_id": method_id, "config_id": (config or {}).get("config_id"), "label": (config or {}).get("label") or method.name,
                "rows": rows, "technical": [k for k in props if k not in guide]}

    # every parameter a missing specification asks for, per method (a method can have several open values)
    asked: dict[str, set[str]] = {}
    for m in plan.get("missing_specifications", []) or []:
        text = f"{m.get('field', '')} {m.get('question', '')}"
        for method_id in register.ids():
            if method_id in ANCHORS or not _mentioned(text, method_id):
                continue
            props = (register.get(method_id).params_schema_for(endpoint) or {}).get("properties") or {}
            asked.setdefault(method_id, set()).update(k for k in props if _mentioned(str(m.get("field", "")), k))
    out, seen = [], set()
    for c in plan.get("configurations", []) or []:
        if c["method_id"] in ANCHORS:
            continue
        e = entry(c["method_id"], c, asked.get(c["method_id"], set()))
        if e:
            out.append(e); seen.add(c["method_id"])
    for method_id, keys in asked.items():
        if method_id not in seen:
            e = entry(method_id, None, keys)
            if e:
                out.append(e); seen.add(method_id)
    return out
