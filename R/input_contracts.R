# Formulas may be created in a different frame from the public function call.
# The response is read where the formula was created, as in model.frame(),
# and otherwise where the fitting function was called. Only user frames up to
# the global environment are searched, so package objects such as stats::D
# cannot stand in for a missing response.
.terradish_response <- function(formula, caller)
{
  if (!inherits(formula, "formula") || length(formula) != 3L)
    stop("A formula must have a response on the left-hand side.", call. = FALSE)
  response <- formula[[2L]]
  env <- environment(formula)
  vars <- all.vars(response)
  defined <- function(where)
    !is.null(where) && all(vapply(vars, .exists_in_user_frames, logical(1), env = where))
  if (!defined(env)) return(eval(response, envir = caller))
  value <- eval(response, envir = env)
  # Package code that refits a model builds its formula deliberately, so only
  # a user's calling frame can compete with the formula environment.
  user_caller <- !isNamespace(topenv(caller))
  if (user_caller && !identical(env, caller) && defined(caller) &&
      !identical(value, eval(response, envir = caller)))
    stop("The response `", deparse(response, nlines = 1L), "` has different values ",
         "where the formula was created and where it is used. Create the formula ",
         "where the response is defined, or rename one of the objects.", call. = FALSE)
  value
}

.exists_in_user_frames <- function(name, env)
{
  while (!identical(env, emptyenv()))
  {
    if (isNamespace(env) || identical(env, baseenv())) return(FALSE)
    if (exists(name, envir = env, inherits = FALSE)) return(TRUE)
    if (identical(env, globalenv())) return(FALSE)
    env <- parent.env(env)
  }
  FALSE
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

# Labels read from row names identify sites only when every label is unique.
# Repeated labels (for example individuals labeled by population) leave the
# input positional. With `ignore_row_numbers`, integer row names left by
# subsetting or sorting a data frame are treated as row numbers, not IDs.
.inferred_site_ids <- function(ids, ignore_row_numbers = FALSE)
{
  if (is.null(ids)) return(NULL)
  ids <- as.character(ids)
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    return(NULL)
  if (ignore_row_numbers && all(grepl("^[0-9]+$", ids))) return(NULL)
  ids
}

.matrix_site_ids <- function(x, label)
{
  rows <- .inferred_site_ids(rownames(x))
  cols <- .inferred_site_ids(colnames(x))
  if (!is.null(rows) && !is.null(cols) && !identical(rows, cols))
    stop(label, " row and column site labels must have the same order.",
         call. = FALSE)
  if (is.null(rows)) cols else rows
}

.check_site_order <- function(expected, actual, label)
{
  if (!is.null(expected) && !is.null(actual) && !identical(expected, actual))
    stop(label, " site labels must match the focal sites in order. Focal labels ",
         "come from `site_ids` or the coordinate row names given to ",
         "conductance_surface().", call. = FALSE)
}

.validate_conductance_graph <- function(factory, graph)
{
  validate <- attr(factory, "validate_surface", exact = TRUE)
  if (is.function(validate)) validate(graph)
  invisible(TRUE)
}
