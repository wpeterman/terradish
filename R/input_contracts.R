# Formulas may be created in a different frame from the public function call.
.terradish_response <- function(formula, caller)
{
  if (!inherits(formula, "formula") || length(formula) != 3L)
    stop("A formula must have a response on the left-hand side.", call. = FALSE)
  response <- formula[[2L]]
  env <- environment(formula)
  vars <- all.vars(response)
  if (is.null(env) || (length(vars) &&
      !all(vapply(vars, exists, logical(1), envir = env, inherits = TRUE))))
    env <- caller
  eval(response, envir = env)
}

.terradish_rhs <- function(formula)
{
  if (!inherits(formula, "formula"))
    stop("Supply an R formula.", call. = FALSE)
  if (length(formula) == 2L) return(formula)
  stats::as.formula(call("~", formula[[3L]]), env = environment(formula))
}

.check_site_ids <- function(ids, n, label)
{
  if (is.null(ids)) return(NULL)
  ids <- as.character(ids)
  if (length(ids) != n || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop(label, " must contain one unique, nonempty identifier per site.",
         call. = FALSE)
  ids
}

.matrix_site_ids <- function(x, label)
{
  rows <- .check_site_ids(rownames(x), nrow(x), label)
  cols <- .check_site_ids(colnames(x), ncol(x), label)
  if (!is.null(rows) && !is.null(cols) && !identical(rows, cols))
    stop(label, " row and column site labels must have the same order.",
         call. = FALSE)
  if (is.null(rows)) cols else rows
}

.check_site_order <- function(expected, actual, label)
{
  if (!is.null(expected) && !is.null(actual) && !identical(expected, actual))
    stop(label, " site labels must match the focal sites in order.", call. = FALSE)
}

.validate_conductance_graph <- function(factory, graph)
{
  validate <- attr(factory, "validate_surface", exact = TRUE)
  if (is.function(validate)) validate(graph)
  invisible(TRUE)
}
