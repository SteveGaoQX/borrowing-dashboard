"""Design system for the dashboard: tokens, Bootstrap theme, CSS and small UI helpers (pills, KPI tiles, headers,
empty states, stepper, timeline). Visual language matches the kickoff deck: paper background, navy ink, one blue accent,
a warm secondary accent, serif page titles, mono identifiers."""
from __future__ import annotations

from shiny import ui

INK, ACCENT, ACCENT2, OK, WARN, BAD, MUTED = "#15213B", "#1F5FA8", "#C7612B", "#2F855A", "#B7791F", "#B42318", "#6B7280"
# one colour per method, shared by every chart (same palette as the OC figures)
METHOD_COLORS = {"NO_BORROW": "#6B7280", "FULL_POOL": "#111827", "PP_FIXED": "#9CA3AF", "NPP": "#1F5FA8", "RMAP": "#C7612B", "SAM": "#2F855A",
                 "TEST_THEN_POOL": "#B7791F", "COMMENSURATE": "#7C3AED", "DISCOUNT_PRIOR": "#DB2777", "ELASTIC_PRIOR": "#9D174D", "PSCL": "#0E7490", "PS_PP": "#0369A1", "PS_SAM": "#4D7C0F", "PSKM": "#155E75",
                 "SREC": "#854D0E", "TAN_TWO_STEP": "#9F1239", "CWPP": "#6D28D9"}
STATUS_KIND = {"ready": "ok", "validation_pending": "warn", "implementation_needed": "muted", "research_extension": "muted", "deferred": "muted"}
ROLE_KIND = {"anchor_no_borrowing": "muted", "anchor_full_pooling": "muted", "primary": "info", "comparator": "ink", "sensitivity": "warn"}

FONTS = ui.tags.link(rel="stylesheet", href="https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600&family=Source+Serif+4:wght@600&family=JetBrains+Mono:wght@400;500&display=swap")

CSS = """
:root{--ink:#15213B;--ink-2:#334155;--muted:#6B7280;--paper:#F4F3EE;--card:#FFFFFF;--line:#E4E1D8;--accent:#1F5FA8;--accent-2:#C7612B;
      --ok:#2F855A;--warn:#B7791F;--bad:#B42318;--mono:'JetBrains Mono',ui-monospace,SFMono-Regular,monospace;--serif:'Source Serif 4',Georgia,serif;--sans:'IBM Plex Sans',system-ui,-apple-system,sans-serif}
body{background:var(--paper);color:var(--ink);font-family:var(--sans)}
.navbar{background:var(--ink)!important;border-bottom:none;padding:.4rem 1.25rem;box-shadow:0 1px 0 rgba(255,255,255,.06)}
.navbar .navbar-brand{color:#F6F4EE!important;font-family:var(--serif);font-weight:600;font-size:1.12rem;display:flex;align-items:center;gap:.6rem}
.brand-mark{width:26px;height:26px;border-radius:8px;background:linear-gradient(135deg,#1F5FA8 0%,#C7612B 100%);display:inline-block;flex:none}
.navbar .nav-link{color:#C9D3E6!important;font-weight:500;border-radius:999px;padding:.35rem .95rem;margin:0 .1rem}
.navbar .nav-link:hover{color:#fff!important;background:rgba(255,255,255,.08)}
.navbar .nav-link.active{background:rgba(255,255,255,.16);color:#fff!important}
.navbar-nav .nav-item .nav-link.active{border-bottom:none}
.bslib-page-navbar>.navbar+div, .tab-content{padding-top:.25rem}
.card{border:1px solid var(--line);border-radius:14px;box-shadow:0 1px 2px rgba(21,33,59,.05);background:var(--card);overflow:hidden}
.card-header{background:transparent;border-bottom:1px solid var(--line);font-weight:600;color:var(--ink);font-size:.92rem;padding:.75rem 1.1rem;letter-spacing:.01em}
.card-body{padding:1rem 1.1rem}
.bslib-sidebar-layout>.sidebar{background:#FBFAF6;border-right:1px solid var(--line)}
.bslib-sidebar-layout>.sidebar .sidebar-content{gap:.9rem}
.sidebar label.control-label,.sidebar .form-label{font-size:.78rem;letter-spacing:.06em;text-transform:uppercase;color:var(--muted);font-weight:600;margin-bottom:.25rem}
.page-head{display:flex;flex-direction:column;gap:.3rem;margin:.1rem 0 1rem}
.kicker{font-size:.7rem;letter-spacing:.14em;text-transform:uppercase;color:var(--accent-2);font-weight:600}
.page-title{font-family:var(--serif);font-size:1.7rem;font-weight:600;color:var(--ink);margin:0;line-height:1.15}
.lead-text{color:var(--muted);font-size:.93rem;margin:0;max-width:72ch}
.chips{display:flex;flex-wrap:wrap;gap:.4rem;margin-top:.4rem;align-items:center}
.pill{display:inline-flex;align-items:center;gap:.35rem;padding:.14rem .6rem;border-radius:999px;font-size:.73rem;font-weight:600;letter-spacing:.01em;border:1px solid transparent;white-space:nowrap;line-height:1.4}
.pill-ok{background:#E6F4EA;color:#1E6B3A;border-color:#BFE3CB}
.pill-warn{background:#FDF3E1;color:#8A5A0B;border-color:#F3DDA8}
.pill-bad{background:#FDE8E6;color:#9B1C1C;border-color:#F5C2BD}
.pill-info{background:#E8F0FB;color:#1F4E8C;border-color:#C5D8F2}
.pill-muted{background:#F1F0EB;color:#5B6472;border-color:#E0DDD2}
.pill-ink{background:var(--ink);color:#F6F4EE;border-color:var(--ink)}
.pill .dot{width:7px;height:7px;border-radius:50%;background:currentColor;display:inline-block;opacity:.8}
.kpi{background:var(--card);border:1px solid var(--line);border-radius:14px;padding:.85rem 1.05rem;display:flex;flex-direction:column;gap:.1rem;min-height:96px;box-shadow:0 1px 2px rgba(21,33,59,.05)}
.kpi .label{font-size:.7rem;letter-spacing:.1em;text-transform:uppercase;color:var(--muted);font-weight:600}
.kpi .value{font-family:var(--serif);font-size:1.75rem;font-weight:600;color:var(--ink);line-height:1.15}
.kpi .value small{font-family:var(--sans);font-size:.85rem;color:var(--muted);font-weight:500;margin-left:.3rem}
.kpi .sub{font-size:.78rem;color:var(--muted)}
.kpi.t-accent{border-top:3px solid var(--accent)} .kpi.t-accent2{border-top:3px solid var(--accent-2)} .kpi.t-ok{border-top:3px solid var(--ok)} .kpi.t-warn{border-top:3px solid var(--warn)} .kpi.t-ink{border-top:3px solid var(--ink)}
.tbl{width:100%;border-collapse:separate;border-spacing:0;font-size:.85rem}
.tbl th{font-size:.7rem;letter-spacing:.07em;text-transform:uppercase;color:var(--muted);font-weight:600;text-align:left;padding:.5rem .7rem;border-bottom:1px solid var(--line);background:#FBFAF6;white-space:nowrap}
.tbl td{padding:.5rem .7rem;border-bottom:1px solid #EFEDE6;vertical-align:top}
.tbl tr:last-child td{border-bottom:none}
.tbl td.num{font-variant-numeric:tabular-nums;white-space:nowrap}
.tbl td:first-child{white-space:nowrap}
.mono{font-family:var(--mono);font-size:.8rem}
.muted{color:var(--muted)} .small{font-size:.82rem}
.empty{padding:1.5rem 1rem;text-align:center;color:var(--muted);border:1px dashed var(--line);border-radius:12px;background:#FBFAF6}
.empty .t{font-weight:600;color:var(--ink-2);margin-bottom:.15rem}
.stepper{display:flex;gap:.45rem;align-items:center;flex-wrap:wrap}
.step{display:flex;align-items:center;gap:.45rem;padding:.3rem .8rem .3rem .45rem;border-radius:999px;border:1px solid var(--line);background:#fff;font-size:.8rem;color:var(--muted);font-weight:500}
.step .n{width:20px;height:20px;border-radius:50%;background:#D8D4C8;display:inline-flex;align-items:center;justify-content:center;font-size:.7rem;font-weight:700;color:#fff}
.step.done{border-color:#BFE3CB;background:#E6F4EA;color:#1E6B3A} .step.done .n{background:var(--ok)}
.step.active{border-color:var(--accent);background:#E8F0FB;color:#1F4E8C} .step.active .n{background:var(--accent)}
.step.bad{border-color:#F5C2BD;background:#FDE8E6;color:#9B1C1C} .step.bad .n{background:var(--bad)}
.timeline{list-style:none;padding:0;margin:0}
.timeline li{display:flex;gap:.6rem;padding:.28rem 0;font-size:.85rem;align-items:baseline;border-bottom:1px solid #F1EFE8}
.timeline li:last-child{border-bottom:none}
.timeline .dot{width:9px;height:9px;border-radius:50%;background:var(--ok);flex:none;position:relative;top:0}
.timeline .dot.bad{background:var(--bad)} .timeline .dot.wait{background:#D8D4C8}
.callout{border-left:4px solid var(--accent);background:#F7FAFF;border-radius:10px;padding:.85rem 1.05rem;font-size:.9rem}
.callout.warn{border-left-color:var(--warn);background:#FFFBF2} .callout.bad{border-left-color:var(--bad);background:#FFF5F4} .callout.ok{border-left-color:var(--ok);background:#F3FBF5}
.callout p:last-child{margin-bottom:0}
.btn{border-radius:10px;font-weight:600;letter-spacing:.01em}
.btn-primary{background:var(--accent);border-color:var(--accent)} .btn-primary:hover{background:#174b86;border-color:#174b86}
.btn-success{background:var(--ok);border-color:var(--ok)} .btn-success:hover{background:#276f4b;border-color:#276f4b}
.btn-outline-primary{color:var(--accent);border-color:var(--accent)} .btn-outline-primary:hover{background:var(--accent);border-color:var(--accent)}
.btn-outline-secondary{border-color:#CFCBC0;color:var(--ink-2)}
.form-control,.form-select{border-radius:10px;border-color:#D9D5CA;font-size:.9rem} .form-control:focus,.form-select:focus{border-color:var(--accent);box-shadow:0 0 0 .2rem rgba(31,95,168,.15)}
.accordion-item{border-color:var(--line)} .accordion-button{font-weight:600;font-size:.88rem;color:var(--ink)} .accordion-button:not(.collapsed){background:#F7FAFF;color:var(--accent)}
.method-card .mid{font-family:var(--mono);font-size:.76rem;color:var(--muted)}
.method-card h5{font-size:.98rem;margin:.15rem 0 .35rem;color:var(--ink);line-height:1.3}
.method-card .def{font-size:.8rem;color:var(--ink-2);margin:.15rem 0}
.method-card .def b{color:var(--muted);font-weight:600;font-size:.7rem;letter-spacing:.06em;text-transform:uppercase;margin-right:.3rem}
.doc-section h6{font-size:.7rem;letter-spacing:.1em;text-transform:uppercase;color:var(--muted);font-weight:600;margin:.9rem 0 .35rem}
.doc-section ul{padding-left:1.1rem;margin:0} .doc-section li{margin:.15rem 0;font-size:.88rem}
/* long unbroken tokens (e.g. params_schema_by_endpoint.continuous) must wrap inside the column, not run under the next one */
.doc-section{min-width:0} .doc-section .tbl td{overflow-wrap:anywhere}
.meta{font-size:.8rem;color:var(--muted)}
.shiny-notification{border-radius:12px;border:1px solid var(--line);box-shadow:0 6px 24px rgba(21,33,59,.12)}
.progress{border-radius:999px}
.shiny-data-grid{font-size:.82rem}
.explain-text p{margin-bottom:.55rem;line-height:1.55}
.run-id{font-family:var(--mono);font-size:.85rem;color:var(--ink)}
"""


def make_theme():
    """Bootstrap theme compiled with libsass; falls back to plain Bootstrap (CSS still applies) when Sass is unavailable."""
    try:
        return (ui.Theme(preset="shiny")
                .add_defaults(primary=ACCENT, secondary="#5B6472", success=OK, warning=WARN, danger=BAD, info=ACCENT,
                              **{"body-bg": "#F4F3EE", "body-color": INK, "font-family-sans-serif": "'IBM Plex Sans', system-ui, -apple-system, sans-serif",
                                 "font-family-monospace": "'JetBrains Mono', ui-monospace, SFMono-Regular, monospace", "border-radius": ".75rem",
                                 "navbar-padding-y": ".4rem", "bslib-sidebar-bg": "#FBFAF6"}))
    except Exception:
        return None


# ---- small components ------------------------------------------------------------------------------------------
def pill(text, kind: str = "muted", dot: bool = False):
    return ui.span((ui.span(class_="dot") if dot else None), text, class_=f"pill pill-{kind}")


def status_pill(status: str):
    return pill(status.replace("_", " "), STATUS_KIND.get(status, "muted"), dot=True)


def role_pill(role: str):
    return pill(role.replace("_", " "), ROLE_KIND.get(role, "muted"))


def kpi(label: str, value, sub: str | None = None, tone: str = "accent", unit: str | None = None):
    return ui.div(ui.div(label, class_="label"), ui.div(value, (ui.tags.small(unit) if unit else None), class_="value"),
                  (ui.div(sub, class_="sub") if sub else None), class_=f"kpi t-{tone}")


def page_head(kicker: str, title: str, lead: str | None = None, *chips):
    return ui.div(ui.div(kicker, class_="kicker"), ui.h2(title, class_="page-title"), (ui.p(lead, class_="lead-text") if lead else None),
                  (ui.div(*chips, class_="chips") if chips else None), class_="page-head")


def empty(title: str, hint: str | None = None):
    return ui.div(ui.div(title, class_="t"), (ui.div(hint, class_="small") if hint else None), class_="empty")


def table(rows: list[list], header: list[str], classes: list[str] | None = None):
    """Styled HTML table from already-rendered cells (strings or tags). classes: per-column td class."""
    classes = classes or [""] * len(header)
    thead = ui.tags.thead(ui.tags.tr(*[ui.tags.th(h) for h in header]))
    tbody = ui.tags.tbody(*[ui.tags.tr(*[ui.tags.td(c, class_=classes[j] or None) for j, c in enumerate(r)]) for r in rows])
    return ui.tags.table(thead, tbody, class_="tbl")


def stepper(states: list[tuple[str, str]]):
    """states: [(label, 'done'|'active'|'todo'|'bad'), ...]"""
    return ui.div(*[ui.div(ui.span(str(i + 1), class_="n"), lbl, class_=f"step {st if st != 'todo' else ''}") for i, (lbl, st) in enumerate(states)], class_="stepper")


def timeline(items: list[tuple[str, str]]):
    """items: [(text, 'ok'|'bad'|'wait'), ...]"""
    return ui.tags.ul(*[ui.tags.li(ui.span(class_=f"dot {'' if k == 'ok' else k}"), ui.span(t)) for t, k in items], class_="timeline")


def callout(*children, kind: str = ""):
    return ui.div(*children, class_=f"callout {kind}".strip())
