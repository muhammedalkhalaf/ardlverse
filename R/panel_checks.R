# Input checks shared by panel_ardl() and pnardl(). Lags and differences are
# taken over the rows of a panel, so repeated periods are an error, and gaps
# and incomplete rows are reported instead of being bridged without a message.

.list_some <- function(x, max = 5L) {
  x <- as.character(x)
  paste0(paste(x[seq_len(min(length(x), max))], collapse = ", "),
         if (length(x) > max) ", ..." else "")
}

.check_panel_index <- function(data, id, time) {
  if (!is.data.frame(data)) stop("'data' must be a data frame", call. = FALSE)
  if (!id %in% names(data))
    stop("ID variable '", id, "' not found", call. = FALSE)
  if (!time %in% names(data))
    stop("Time variable '", time, "' not found", call. = FALSE)
  if (anyNA(data[[id]]) || anyNA(data[[time]]))
    stop("'", id, "' and '", time, "' must not have missing values",
         call. = FALSE)
  dup <- duplicated(data.frame(data[[id]], data[[time]]))
  if (any(dup))
    stop("repeated periods within a panel (", id, ", ", time, "): ",
         .list_some(paste(data[[id]], data[[time]])[dup]), call. = FALSE)
  invisible(NULL)
}

# 'data' sorted by id and time
.warn_panel_gaps <- function(data, id, time) {
  periods <- sort(unique(data[[time]]))
  pos <- match(data[[time]], periods)
  g   <- match(data[[id]], unique(data[[id]]))
  gap <- c(FALSE, diff(g) == 0 & diff(pos) > 1)
  if (any(gap))
    warning("gaps in '", time, "' in panel(s) ",
            .list_some(unique(data[[id]][gap])),
            ": lags and differences use the previous available period",
            call. = FALSE)
  if (is.numeric(periods) && length(periods) > 2) {
    d <- diff(periods)
    if (max(d) > 1.5 * min(d))
      warning("'", time, "' is not equally spaced: no panel has a period ",
              "between ", periods[which.max(d)], " and ",
              periods[which.max(d) + 1L],
              "; lags and differences use the previous available period",
              call. = FALSE)
  }
  invisible(NULL)
}

# Incomplete rows at the start or end of a panel are removed with a message;
# inside a panel they are an error (partial sums cannot be continued).
.trim_panel_missing <- function(data, vars, id, time) {
  bad <- !stats::complete.cases(data[, vars, drop = FALSE])
  if (!any(bad)) return(data)
  keep <- unlist(lapply(split(seq_len(nrow(data)),
                              match(data[[id]], unique(data[[id]]))),
                        function(i) {
    ok <- which(!bad[i])
    if (length(ok)) i[seq(min(ok), max(ok))]
  }), use.names = FALSE)
  inside <- keep[bad[keep]]
  if (length(inside))
    stop("missing values inside a panel (", id, ", ", time, "): ",
         .list_some(paste(data[[id]], data[[time]])[inside]),
         "; the periods of each panel must be complete", call. = FALSE)
  message(nrow(data) - length(keep), " row(s) with missing values at the ",
          "start or end of a panel removed")
  data[keep, , drop = FALSE]
}
