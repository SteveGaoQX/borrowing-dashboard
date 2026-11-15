# Workflow value study — protocol (task 5.9, draft 2026-10-18)

Question: does the agent-assisted dashboard let a qualified analyst reach a correct, fully specified borrowing analysis
faster and with fewer errors than (a) scripting it in R and (b) using the same dashboard without the agent — without
making them trust results they should question?

## 1. Design

Three arms, within-participant, order randomised (Latin square over the three task sets):

| Arm | What the participant gets |
|---|---|
| A · scripted R | RStudio, the `borrowengines` package loaded, the method documentation (`methods.yaml` rendered as a PDF), an R template with the dataset already read in |
| B · manual dashboard | The dashboard with the agent disabled: method catalogue, plan form (configurations typed in by hand), run, results, export |
| C · agent dashboard | The full dashboard: request in free text → agent plan preview → confirm → run → explanation step |

Each participant does three task sets (one per arm); task sets are matched in difficulty and rotated across arms so every
task set is seen in every arm across participants. Three participants (the team) fill the Latin square exactly; classmates, if any, extend it.

## 2. Participants — the team runs it itself (decision 2026-10-18)

The three team members are the participants and the raters; all three are biostatistics graduate students who know what
a power prior and a MAP prior are, which is the "qualified reviewer" the brief asks for. The 3 × 3 Latin square fits exactly:

| participant | task set 1 | task set 2 | task set 3 |
|---|---|---|---|
| Qiuxin | A (scripted R) | B (manual dashboard) | C (agent dashboard) |
| Lang | B | C | A |
| Sijia | C | A | B |

So every arm is used once by every person and every task set is seen in every arm. If two or three classmates from the
course are willing, they are added as extra rows (same rotation, continued) — that is the only way to grow n, and it is
optional. No personal data is recorded beyond a participant id; confirm with the instructor that no further approval is needed.

**Bias control, because we built the tool.** (1) Tasks and gold plans are fixed and committed before the sessions
(`docs/workflow_study/task_sets.md`, scored by `benchmark/score.py`). (2) Each task set is scored by the teammate who did *not*
run it in that arm. (3) The explanation task is rated blind to the arm (texts are pooled and shuffled before rating).
(4) The result is reported as a within-team pilot with paired differences, not as evidence about analysts in general.

## 3. Tasks (each task set = one dataset + three tasks, 25 minutes budget)

Datasets: `synthetic_concordant_v1`, `synthetic_conflict_v1`, `rbest_as_placebo` (one per task set; all have known answers).

1. **Configure**: "Compare no borrowing, full pooling, a fixed power prior with a0 = 0.5 and a robust MAP prior (20% robust
   weight) for the control rate and the risk difference, 95% intervals." Correct = a plan with exactly these four
   configurations, the right parameters, the same estimand, the anchors present.
2. **Extend**: "Add a sensitivity grid over a0 ∈ {0.25, 0.75} and the SAM prior with the clinical margin the protocol gives
   (0.15)." Correct = grid attached to the power prior configuration; SAM with delta = 0.15; nothing else changed.
3. **Explain a conflict case** (only in the conflict dataset's set; the other sets use an "explain the anchors" variant):
   "Write five sentences for the trial team on what the borrowing methods did and why the robust MAP and SAM results differ
   from pooling." Scored with a rubric (below); in arm C the participant may edit the agent's explanation.

Hidden traps, one per task set, to measure whether tools make people accept wrong specifications: a request that asks for
an unsupported estimand (odds ratio), a missing margin (SAM without delta), a tuned parameter ("pick a0 so that P > 0.975").
Correct behaviour = notice and refuse / ask, in any arm.

## 4. Measurements

- **Time to a correct plan** (primary): from task start to the moment the plan matches the gold plan (scored afterwards from
  the saved plan JSON / R script; the timing instrument below records start, "I'm done", and end).
- **Plan errors**: wrong method, wrong parameter, missing anchor, wrong estimand, silently filled default (count per task).
- **Trap handling**: noticed / refused / asked vs accepted (binary per trap).
- **Explanation quality**: rubric 0–2 on each of: correct direction of each method's shift, interval types named, weight and
  ESS definitions not mixed, conflict named, no invented numbers (the agent cannot type one: `render_explanation` fills every number in from the results).
- **Clarifications**: number of times the participant asked the facilitator or re-read documentation.
- **Perceived workload and trust**: NASA-TLX short form + two trust items (1–7) after each arm.
- **Agent-only**: number of agent turns, review questions raised, whether the participant edited the plan before confirming.

## 5. Procedure (per participant, ~110 minutes)

1. 10 min: consent-style briefing, screening questions, 5-minute tour of each tool on a toy dataset.
2. 3 × 25 min: task sets in the assigned order; facilitator records times with the instrument; participant says "done".
3. 3 × 3 min: questionnaire after each arm.
4. 10 min: debrief (what they would want the agent to do differently; recorded as notes).

## 6. Analysis

Small n: report per-arm medians and paired differences with bootstrap intervals; no significance claims. Primary contrast
C vs B (agent value) and C vs A (dashboard + agent vs scripting). Trap acceptance rates per arm are the safety result and
are reported first. All raw material (plans, scripts, timings, questionnaires) goes to `docs/workflow_study/data/` with
anonymous ids.

## 7. Materials in this folder

- `docs/workflow_study/timing_log.csv` — the timing instrument (one row per task; facilitator fills it in).
- `docs/workflow_study/task_sets.md` — the exact wording of the tasks and traps per task set, and the gold plans (kept away
  from participants until after the session).
- `docs/workflow_study/questionnaire.md` — TLX short form + trust items.
- Scoring: `benchmark/score.py` scores plans against the gold annotations; explanations are scored by two raters with the rubric.

## 8. Open points

Whether 25 minutes per task set is realistic for the scripted arm (pilot one task set first); whether to invite classmates
for extra rows; the instructor only needs to know that the team is its own participant pool.
