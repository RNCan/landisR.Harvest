# The journal is independent of the legacy positive-removal effects table.
.harvest_empty_pnet_requests <- function() data.frame(visit=integer(),cell_id=integer(),species=character(),age=integer(),above=integer(),requested=integer(),prescription=character())

# Group only adjacent events with the same prescription AND treatment.
# Do not coalesce non-adjacent runs: the request journal is chronological.
.harvest_ordered_event_groups <- function(events) {
  n <- nrow(events)
  if (!n) return(list())
  p <- as.character(events$Prescription)
  t <- if ("treatment" %in% names(events)) as.character(events$treatment) else p
  if (anyNA(p) || anyNA(t) || any(!nzchar(p)) || any(!nzchar(t)))
    stop("Invalid ordered Harvest event identity.")
  group <- cumsum(c(TRUE, p[-1L] != p[-n] | t[-1L] != t[-n]))
  unname(split(seq_len(n), group))
}
