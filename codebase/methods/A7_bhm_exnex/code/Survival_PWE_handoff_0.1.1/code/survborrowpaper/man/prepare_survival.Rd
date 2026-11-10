\name{prepare_survival}
\alias{prepare_survival}
\title{Prepare selected control survival observations}
\description{Validate and aggregate single-event right-censored observations into counts and total exposure.}
\usage{
prepare_survival(data, target_study, time_breaks, time_unit,
  data_type = c("individual", "aggregate"), study_col = "study",
  time_col = "time", status_col = "status", event_value = 1,
  censored_value = 0, id_col = NULL, entry_col = NULL,
  arm_col = NULL, control_value = NULL)
}
\arguments{
\item{data}{A data frame or CSV file path.}
\item{target_study}{Label identifying the target study.}
\item{time_breaks}{Increasing boundaries beginning at zero; at least two intervals.}
\item{time_unit}{Explicit unit shared by data, boundaries and hazard priors; no automatic conversion.}
\item{data_type}{Individual records or aggregate study/interval/events/exposure records.}
\item{study_col}{Study column name.}
\item{time_col}{Individual follow-up time column name.}
\item{status_col}{Individual event/censoring column name.}
\item{event_value}{Code denoting an event.}
\item{censored_value}{Code denoting censoring.}
\item{id_col}{Optional participant identifier column; one row per participant within study.}
\item{entry_col}{Optional delayed-entry time column on the same time axis.}
\item{arm_col}{Optional arm column used for explicit selection of control observations.}
\item{control_value}{Label to retain when arm_col is supplied.}
}
\value{A paper_survival_data object containing counts, exposure and input metadata.}
\details{Intervals use (left,right]. Follow-up after the last boundary is administratively truncated. Competing risks, recurrent events and interval censoring are not implemented.}
