# Uploading data from the table template

The Data page accepts one CSV table in a fixed layout. The program checks it, reports every problem with its row and
column, and converts it into the platform's dataset file (the same JSON the bundled examples use, plus the participant
records when there are any). The converted dataset then goes through the full dataset check like every other dataset.
Nothing is guessed: column names are fixed, and the endpoint and its direction are chosen in the upload form.
Code: `src/dynborrow/ingest.py`; tests: `tests/test_ingest.py`.

## Two layouts

Column names are fixed; case and surrounding spaces are ignored and the order is free. `source` is `current` or
`historical`, `arm` is `treatment` or `control`. Exactly one study is the current trial, with both arms; every other study
is a historical control arm (only the control arm borrows), and there must be at least one.

**One row per arm** (summary counts; binary and continuous endpoints):

| Column | Binary | Continuous |
|---|---|---|
| `study` | study label | study label |
| `source` | current / historical | current / historical |
| `arm` | treatment / control | treatment / control |
| `n` | patients (whole number, at least 1) | patients |
| `events` | responders (0 to n) | — |
| `mean`, `sd` | — | arm mean and standard deviation (sd > 0) |

```csv
study,source,arm,n,events
TRIAL,current,treatment,60,23
TRIAL,current,control,30,10
H1,historical,control,100,30
H2,historical,control,80,23
```

**One row per patient** (every endpoint): `id` (unique), `study`, `source`, `arm`, then `outcome` (binary: 0 or 1;
continuous: a number) or `time` and `event` (survival: time > 0, event 1 or censored 0). Every other column is a
covariate and must be numeric, with categories coded as 0/1 columns. Covariates enable the propensity-score methods
(PSCL, PS-SAM); without them binary and continuous records are kept as summary counts only. Survival data always use
this layout.

```csv
id,study,source,arm,outcome,age,male
P001,TRIAL,current,treatment,1,54,1
P002,TRIAL,current,control,0,61,0
E001,EXT1,historical,control,1,58,1
```

## The upload form

Endpoint (binary, continuous, time to event); the outcome's name; whether a higher or a lower outcome is better;
whether the trial is randomized; whether the historical studies measured the same endpoint. For survival also the time
unit and, optionally, the interval cut points of the piecewise-exponential model (for example `0, 3, 6, 12, 24`); left
empty, they are chosen from the data (0, the event-time quantiles that split the events into six groups, and the longest
follow-up rounded up) and the choice is shown after the upload.

The uploaded table stays the dataset's source: changing a setting afterwards converts the same table again, so the
dataset in use always matches the form. If the new settings make the table invalid (say, continuous chosen for a table of
responder counts), the problems are listed and the dataset converted with the earlier settings stays in use. Choosing an
example dataset or uploading a dataset JSON ends this.

## What is checked

Missing columns (with a hint when a column name looks like a misspelling); a column name used twice in the header row; a
data row with more values than the header has names; a column with values but no name (empty unnamed columns, such as a
sheet's trailing commas, are dropped); a file that is not UTF-8 text; labels other than current / historical and
treatment / control; numbers that are not numbers, not whole where they must be, events above n, sd or time not above
zero, outcome or event values other than 0 and 1 (`inf` is not a number here); duplicate patient ids; more than one
current study, a current arm missing, historical treatment arms, no historical study, a historical label equal to the
current trial's; a continuous outcome that only takes 0 and 1 (a warning). Long runs of the same problem in one column
are summarised after five rows. Row numbers are the spreadsheet's: blank rows count, as they do in the sheet.

Ids and study labels are text, never numbers: the records file written from the upload is read back with the `id`,
`study`, `source` and `arm` columns as text, never converted, by every reader (the dataset check, the covariate
assessment and the R engines), so a study `02` stays `02` and matches its study in the dataset, and ids `1` and `01` are
two different patients.

## Templates

The Data page's "Download the template" button gives the bundled example for the chosen endpoint and layout, written in
this layout (`ingest.template_table`), so a downloaded template uploads as it is: binary and continuous summaries are the
concordant synthetic example and the RBesT Crohn's disease example; the patient templates are the participant-level
synthetic examples (binary, continuous, survival).
