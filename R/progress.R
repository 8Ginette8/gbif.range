#############################################################
### Progress line: "running \ 45%"
#############################################################

# One line, rewritten in place with "\r", only with verbose = TRUE in an
# interactive session (nothing in scripts, knitr, R CMD check or logs).
# options(gbif.range.progress = TRUE / FALSE) forces it on or off (tests).
# Display only: no effect on results or on the random numbers.
#
# One bar at a time, owned by the function that started it ('who'). Ticks
# from another function are ignored, so a get_range() called inside
# cv_range(), robustness_range() or species_csvs_to_ranges() shows nothing.
# The percentage is a true share of a known total; with no total yet,
# nothing is drawn.

.pg <- new.env(parent = emptyenv())

.progress_on <- function(verbose) {
  if (!isTRUE(verbose)) return(FALSE)
  opt <- getOption("gbif.range.progress")
  if (!is.null(opt)) return(isTRUE(opt))
  interactive() && !isTRUE(getOption("knitr.in.progress"))
}

# TRUE if this call owns the bar (then end it with .progress_end(who))
.progress_start <- function(who, total = NA_real_, verbose = TRUE) {
  if (!is.null(.pg$who) || !.progress_on(verbose)) return(FALSE)
  .pg$who <- who
  .pg$total <- total
  .pg$done <- 0
  .pg$last <- 0
  .pg$k <- 0L
  .pg$drawn <- FALSE
  TRUE
}

.progress_owns <- function(who) identical(.pg$who, who)

# Set (or reset) the total; the count starts again from 0
.progress_total <- function(who, total) {
  if (!.progress_owns(who)) return(invisible(NULL))
  .pg$total <- total
  .pg$done <- 0
  invisible(NULL)
}

.progress_tick <- function(who, by = 1) {
  if (!.progress_owns(who)) return(invisible(NULL))
  .pg$done <- .pg$done + by
  now <- as.numeric(Sys.time())
  # at most ~10 updates per second
  if (now - .pg$last >= 0.1) {
    .pg$last <- now
    .progress_draw()
  }
  invisible(NULL)
}

.progress_draw <- function() {
  tot <- .pg$total
  if (is.null(tot) || !is.finite(tot) || tot <= 0) return(invisible(NULL))
  pct <- floor(100 * max(0, min(.pg$done, tot)) / tot)
  .pg$k <- .pg$k %% 4L + 1L
  sign <- c("|", "/", "-", "\\")[.pg$k]
  message("\rrunning ", sign, " ", pct, "%", appendLF = FALSE)
  .pg$drawn <- TRUE
  invisible(NULL)
}

# Wipe the line (before any other message, and at the end)
.progress_clear <- function() {
  if (isTRUE(.pg$drawn)) {
    message("\r", strrep(" ", 16), "\r", appendLF = FALSE)
    .pg$drawn <- FALSE
  }
  invisible(NULL)
}

.progress_end <- function(who) {
  if (!.progress_owns(who)) return(invisible(NULL))
  .progress_clear()
  .pg$who <- NULL
  invisible(NULL)
}

# A message printed while a bar may be drawn: wipe the line first
.progress_message <- function(...) {
  .progress_clear()
  message(...)
}
