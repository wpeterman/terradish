.terradish_algorithm_derivative_chunk <- function(idx, state)
{
  if (!length(idx))
    return(list())

  chunk_state <- vector("list", length(idx))
  rhs_blocks <- vector("list", length(idx))

  for (m in seq_along(idx))
  {
    k <- idx[m]
    dgrad__ddl_dC <- state$C$df__dtheta(k)
    dgrad__ddl_dQnG <- laplacian_derivative_matrix_product(
      dgrad__ddl_dC,
      state$s$adj,
      state$G
    )
    dgrad__ddl_dE <- -state$tG %*% dgrad__ddl_dQnG
    dgrad__dE <- state$subproblem$jacobian_E(dgrad__ddl_dE)

    chunk_state[[m]] <- list(k = k, dgrad__ddl_dE = dgrad__ddl_dE)
    rhs_blocks[[m]] <- graph_rhs_matrix_product(
      state$s$demes,
      state$N,
      dgrad__dE
    )
    if (!isTRUE(state$gauss_newton))
      rhs_blocks[[m]] <- rhs_blocks[[m]] - 2 * dgrad__ddl_dQnG %*% state$dl_dE
  }

  rhs_block <- if (length(rhs_blocks) == 1L) rhs_blocks[[1]] else do.call(cbind, rhs_blocks)
  solve_result <- .terradish_solver_solve(state$solver_state, rhs_block)
  solved_block <- as.matrix(solve_result$solution)
  n_rhs <- ncol(state$Zn)

  out <- lapply(seq_along(idx), function(m)
  {
    k <- chunk_state[[m]]$k
    cols <- ((m - 1L) * n_rhs + 1L):(m * n_rhs)
    dgrad__dQnG <- t(solved_block[, cols, drop = FALSE])
    dgrad__dC <- backpropagate_laplacian_to_conductance(dgrad__dQnG, state$tG, state$s$adj)

    hess_row <- c(crossprod(state$df__dtheta_matrix, c(dgrad__dC)))
    if (!isTRUE(state$gauss_newton))
      for (l in seq_along(state$theta))
        hess_row[l] <- hess_row[l] +
          c(state$dl_dC) %*% state$C$d2f__dtheta_dtheta(k, l)

    partial_X_k <- NULL
    partial_S_k <- NULL
    if (state$partial)
    {
      partial_X_k <- matrix(0, state$N, length(state$theta))
      for (l in seq_along(state$theta))
        partial_X_k[, l] <- c(dgrad__dC) * state$C$df__dx(l) +
          c(state$dl_dC) * state$C$d2f__dtheta_dx(k, l)
      partial_S_k <- state$subproblem$jacobian_S(chunk_state[[m]]$dgrad__ddl_dE)
    }

    list(k = k,
         hess_row = hess_row,
         phi_sensitivity = state$subproblem$jacobian_phi(chunk_state[[m]]$dgrad__ddl_dE),
         partial_X_k = partial_X_k,
         partial_S_k = partial_S_k)
  })
  attr(out, "solver_info") <- solve_result$info
  out
}

.graph_reduced_index <- function(s, n_vertices)
{
  idx <- s$reduced_index
  if (is.null(idx))
    idx <- seq_len(n_vertices - 1L)
  idx
}

.graph_edge_pairs <- function(s, n_vertices)
{
  edge_pairs <- s$edge_pairs
  if (!is.null(edge_pairs))
  {
    edge_pairs <- as.matrix(edge_pairs)
    if (nrow(edge_pairs) == 2L && ncol(edge_pairs) != 2L)
      edge_pairs <- t(edge_pairs)
    storage.mode(edge_pairs) <- "integer"
    return(edge_pairs)
  }

  adj <- s$adj
  if (is.null(adj))
    stop("`terradish_graph` is missing both `edge_pairs` and `adj`")
  edge_pairs <- t(adj) + 1L
  storage.mode(edge_pairs) <- "integer"
  edge_pairs
}

.graph_rhs <- function(s, n_vertices)
{
  rhs <- s$rhs
  if (!is.null(rhs))
    return(rhs)

  rhs <- matrix(-1 / n_vertices, nrow = n_vertices - 1L, ncol = length(s$demes))
  keep <- s$demes < n_vertices
  if (any(keep))
  {
    idx <- cbind(s$demes[keep], which(keep))
    rhs[idx] <- rhs[idx] + 1
  }
  rhs
}

.conductance_df_dtheta_matrix <- function(C, theta)
{
  if (!is.null(C$df__dtheta_matrix))
    return(as.matrix(C$df__dtheta_matrix))

  vapply(
    seq_along(theta),
    function(k) c(C$df__dtheta(k)),
    numeric(length(C$conductance))
  )
}

.graph_reduced_laplacian <- function(s, conductance)
{
  edge_pairs <- .graph_edge_pairs(s, length(conductance))
  if (!is.null(edge_pairs))
    return(forceSymmetric(assemble_reduced_laplacian(conductance, edge_pairs)))

  n_vertices <- length(conductance)
  reduced_index <- .graph_reduced_index(s, n_vertices)
  Q <- s$laplacian
  Q@x[] <- -conductance[s$adj[1,] + 1] - conductance[s$adj[2,] + 1]
  Qd <- Diagonal(n_vertices, x = -rowSums(Q))
  forceSymmetric((Q + Qd)[reduced_index, reduced_index, drop = FALSE])
}

.terradish_notice_state <- new.env(parent = emptyenv())

.terradish_parallel_notice <- function(data, cores, solver, solver_control,
                                      state = .terradish_notice_state) {
  if (cores <= 1L || isTRUE(state$parallel)) return(invisible(NULL))
  resolved <- .terradish_resolve_solver(data, solver, nrow(data$x), solver_control)$type
  ignored <- resolved == "amg" ||
    identical(solver_control$solve_backend, "cholmod_cpp_cached")
  if (nrow(data$x) < 50000L || ignored) {
    message("Parallel derivatives are experimental and use PSOCK workers. Only Hessian and partial solves can run in parallel; AMG and cached CHOLMOD ignore cores. Small graphs can be slower with multiple workers.")
    state$parallel <- TRUE
  }
  invisible(NULL)
}

.terradish_auto_solver_defaults <- function()
{
  list(
    auto_direct_max_vertices = 750000L,
    auto_amg_min_vertices = 1500000L,
    auto_direct_max_rhs = 64L
  )
}

.terradish_resolve_solver <- function(s, solver, n_vertices, solver_control = NULL)
{
  rhs <- .graph_rhs(s, n_vertices)
  n_rhs <- ncol(rhs)

  if (!identical(solver, "auto"))
    return(list(type = solver,
                requested_type = solver,
                solver_control = solver_control,
                reason = NULL,
                n_vertices = as.integer(n_vertices),
                n_rhs = as.integer(n_rhs)))

  control_list <- if (is.null(solver_control)) list() else as.list(solver_control)
  auto_defaults <- .terradish_auto_solver_defaults()
  auto_overrides <- control_list[intersect(names(control_list), names(auto_defaults))]
  auto_control <- modifyList(auto_defaults, auto_overrides)

  if (n_vertices <= as.integer(auto_control$auto_direct_max_vertices))
  {
    resolved <- "direct"
    reason <- "graph_not_large_enough_for_amg"
  }
  else if (n_vertices < as.integer(auto_control$auto_amg_min_vertices))
  {
    resolved <- "direct"
    reason <- "prefer_direct_until_larger_graphs"
  }
  else
  {
    resolved <- "amg"
    reason <- "graph_large_enough_for_amg"
  }

  list(type = resolved,
       requested_type = "auto",
       solver_control = solver_control,
       reason = reason,
       n_vertices = as.integer(n_vertices),
       n_rhs = as.integer(n_rhs))
}

.terradish_amg_reuse_signature <- function(control)
{
  list(
    coarse_enough = as.integer(control$coarse_enough),
    npre = as.integer(control$npre),
    npost = as.integer(control$npost),
    sa_relax = control$sa_relax,
    aggr_eps_strong = control$aggr_eps_strong,
    estimate_spectral_radius = isTRUE(control$estimate_spectral_radius),
    power_iters = as.integer(control$power_iters)
  )
}

.terradish_direct_control_defaults <- function()
{
  list(
    factorization = "auto",
    solve_backend = "matrix",
    reference = "auto",
    residual_tolerance = 1e-8,
    refinement_steps = 3L,
    supernodal_min_vertices = 50000L,
    supernodal_max_rhs = 64L,
    perm = TRUE
  )
}

.terradish_resolve_direct_factorization <- function(control, n_vertices, n_rhs)
{
  factorization <- if (is.null(control$factorization)) "auto" else control$factorization
  factorization <- match.arg(factorization, c("auto", "simplicial_ldl", "simplicial_ll", "supernodal_ll"))

  if (!identical(factorization, "auto"))
    return(factorization)

  if (n_vertices >= as.integer(control$supernodal_min_vertices) &&
      n_rhs <= as.integer(control$supernodal_max_rhs))
    return("supernodal_ll")

  "simplicial_ldl"
}

.terradish_resolve_direct_solve_backend <- function(control)
{
  solve_backend <- if (is.null(control$solve_backend)) "matrix" else control$solve_backend
  match.arg(solve_backend, c("matrix", "cholmod_cpp", "cholmod_cpp_cached"))
}

.terradish_direct_signature <- function(control, factorization, solve_backend)
{
  list(
    factorization = factorization,
    perm = isTRUE(control$perm),
    solve_backend = solve_backend
  )
}

.terradish_solver_warning_is_fatal <- function(message)
{
  grepl("matrix not positive definite", message, ignore.case = TRUE) ||
    grepl("CHOLMOD", message, ignore.case = TRUE)
}

.terradish_with_solver_warning_guard <- function(expr, context)
{
  # Matrix reports CHOLMOD problems such as "matrix not positive definite" as
  # R warnings raised from inside the compiled factorization. The handler
  # below runs while CHOLMOD is still on the C stack, so it must not call
  # stop() there: that would jump out of CHOLMOD before it restores its
  # workspace (the supernodal link lists kept in Matrix's shared CHOLMOD
  # state), and a later supernodal factorization can then loop forever.
  # Instead, record the first fatal warning, muffle it so CHOLMOD finishes
  # normally, and raise the error once the solver call has returned. Matrix
  # may then signal its own error (for example from Cholesky()); that happens
  # after CHOLMOD has returned, so it is caught here and replaced by the
  # terradish message. Errors without a preceding fatal warning pass through.
  # The handler records the message in a local environment, so nothing is
  # assigned outside this function.
  state <- new.env(parent = emptyenv())
  state$fatal_message <- NULL
  result <- tryCatch(
    withCallingHandlers(
      expr,
      warning = function(w)
      {
        message <- conditionMessage(w)
        if (.terradish_solver_warning_is_fatal(message))
        {
          if (is.null(state$fatal_message))
            state$fatal_message <- message
          invokeRestart("muffleWarning")
        }
      }
    ),
    error = function(e)
    {
      if (is.null(state$fatal_message))
        stop(e)
      NULL
    }
  )
  if (!is.null(state$fatal_message))
    stop(
      context,
      " ",
      state$fatal_message,
      " Current conductance values produced a non-positive-definite reduced Laplacian.",
      call. = FALSE
    )
  result
}

.choleski_template <- function(s, factorization)
{
  templates <- s$choleski_templates
  if (!is.null(templates[[factorization]]))
    return(templates[[factorization]])
  if (identical(factorization, "simplicial_ldl") && !is.null(s$choleski))
    return(s$choleski)
  NULL
}

.normalize_solver_control <- function(solver, solver_control)
{
  solver_control <- if (is.null(solver_control)) NULL else as.list(solver_control)

  defaults <- switch(solver,
                     direct = .terradish_direct_control_defaults(),
                     amg = list(tol = 1e-8,
                                maxit = 400L,
                                coarse_enough = 1000L,
                                npre = 1L,
                                npost = 1L,
                                sa_relax = 1,
                                aggr_eps_strong = 0.08,
                                estimate_spectral_radius = TRUE,
                                power_iters = 4L,
                                reuse_preconditioner = TRUE,
                                reuse_preconditioner_max_age = Inf),
                     stop("Unknown solver: ", solver))

  if (identical(solver, "amg") && !is.null(solver_control))
  {
    if (is.null(solver_control$tol) && !is.null(solver_control$tol_final))
      solver_control$tol <- solver_control$tol_final
    if (is.null(solver_control$maxit) && !is.null(solver_control$maxit_final))
      solver_control$maxit <- solver_control$maxit_final
  }

  control <- if (is.null(solver_control))
    defaults
  else
    modifyList(defaults, solver_control)

  if (identical(solver, "amg"))
  {
    max_age <- control$reuse_preconditioner_max_age
    if (length(max_age) != 1L || is.na(max_age) || max_age < 0)
      stop("`solver_control$reuse_preconditioner_max_age` must be a nonnegative number or `Inf`")
  }

  control
}

.terradish_solver_setup <- function(s, conductance, solver, solver_control = NULL, solver_reuse_state = NULL)
{
  requested_solver <- match.arg(solver, c("direct", "auto", "amg"))
  resolution <- .terradish_resolve_solver(s, requested_solver, length(conductance), solver_control = solver_control)
  solver <- resolution$type
  control <- .normalize_solver_control(solver, resolution$solver_control)

  if (solver == "direct")
  {
    if (!is.numeric(control$residual_tolerance) || length(control$residual_tolerance) != 1L ||
        is.na(control$residual_tolerance) || control$residual_tolerance <= 0)
      stop("`solver_control$residual_tolerance` must be positive (or Inf).", call. = FALSE)
    if (!is.numeric(control$refinement_steps) || length(control$refinement_steps) != 1L ||
        !is.finite(control$refinement_steps) || control$refinement_steps < 0 ||
        control$refinement_steps != as.integer(control$refinement_steps))
      stop("`solver_control$refinement_steps` must be a nonnegative integer.", call. = FALSE)
    # Ground a vertex in the high-conductance region on stiff graphs. A
    # low-conductance reference can leave a large, nearly constant potential
    # on the stiff region and lose its small voltage differences. This changes
    # only the gauge of the same Laplacian system, not graph edge weights.
    reference_mode <- match.arg(control$reference, c("auto", "last", "max_conductance"))
    n <- length(conductance)
    valid_conductance <- all(is.finite(conductance) & conductance > 0)
    reference <- if (valid_conductance && (reference_mode == "max_conductance" ||
                     (reference_mode == "auto" && diff(range(log(conductance))) > log(1e6))))
      which.max(conductance) else n
    reference_permutation <- NULL
    if (reference == n)
      Qn <- .graph_reduced_laplacian(s, conductance)
    else
    {
      reference_permutation <- c(setdiff(seq_len(n), reference), reference)
      inverse <- order(reference_permutation)
      pairs <- .graph_edge_pairs(s, n)
      pairs <- matrix(inverse[pairs], ncol = 2)
      pairs <- cbind(pmin(pairs[, 1], pairs[, 2]), pmax(pairs[, 1], pairs[, 2]))
      Qn <- forceSymmetric(assemble_reduced_laplacian(conductance[reference_permutation], pairs))
    }
    factorization <- .terradish_resolve_direct_factorization(control, resolution$n_vertices, resolution$n_rhs)
    solve_backend <- .terradish_resolve_direct_solve_backend(control)
    signature <- .terradish_direct_signature(control, factorization, solve_backend)
    signature$reference <- as.integer(reference)

    if (identical(solve_backend, "cholmod_cpp_cached"))
    {
      can_reuse <- !is.null(solver_reuse_state) &&
        identical(solver_reuse_state$type, "direct") &&
        identical(solver_reuse_state$signature, signature) &&
        !is.null(solver_reuse_state$handle)

      setup_start <- proc.time()[["elapsed"]]
      handle <- .terradish_with_solver_warning_guard(
        if (can_reuse)
        {
          cholmod_direct_update(solver_reuse_state$handle, Qn)
          solver_reuse_state$handle
        }
        else
        {
          cholmod_direct_create(Qn, factorization, isTRUE(control$perm))
        },
        context = "Failed to prepare the direct solver."
      )
      setup_time <- proc.time()[["elapsed"]] - setup_start

      return(list(type = "direct",
                  requested_type = resolution$requested_type,
                  auto_reason = resolution$reason,
                  n_vertices = resolution$n_vertices,
                  n_rhs = resolution$n_rhs,
                  reference_permutation = reference_permutation,
                  reference_vertex = reference,
                  system_matrix = Qn,
                  factor = NULL,
                  handle = handle,
                  factorization = factorization,
                  solve_backend = solve_backend,
                  signature = signature,
                  reused_factor_template = can_reuse,
                  setup_time = setup_time,
                  control = control))
    }

    can_reuse <- !is.null(solver_reuse_state) &&
      identical(solver_reuse_state$type, "direct") &&
      identical(solver_reuse_state$signature, signature) &&
      !is.null(solver_reuse_state$factor)
    template <- if (can_reuse) solver_reuse_state$factor else
      if (reference == n) .choleski_template(s, factorization) else NULL

    setup_start <- proc.time()[["elapsed"]]
    factor <- .terradish_with_solver_warning_guard(
      if (is.null(template))
      {
        switch(factorization,
               simplicial_ldl = Cholesky(Qn, LDL = TRUE, super = FALSE, perm = isTRUE(control$perm)),
               simplicial_ll = Cholesky(Qn, LDL = FALSE, super = FALSE, perm = isTRUE(control$perm)),
               supernodal_ll = Cholesky(Qn, LDL = FALSE, super = TRUE, perm = isTRUE(control$perm)),
               stop("Unknown direct factorization mode: ", factorization))
      }
      else
        update(template, Qn),
      context = "Failed to prepare the direct solver."
    )
    setup_time <- proc.time()[["elapsed"]] - setup_start

    return(list(type = "direct",
                requested_type = resolution$requested_type,
                auto_reason = resolution$reason,
                n_vertices = resolution$n_vertices,
                n_rhs = resolution$n_rhs,
                reference_permutation = reference_permutation,
                reference_vertex = reference,
                system_matrix = Qn,
                factor = factor,
                factorization = factorization,
                solve_backend = solve_backend,
                signature = signature,
                reused_factor_template = can_reuse,
                setup_time = setup_time,
                control = control))
  }

  if (solver == "amg")
  {
    edge_pairs <- .graph_edge_pairs(s, length(conductance))
    signature <- .terradish_amg_reuse_signature(control)
    reuse_age <- as.integer(if (is.null(solver_reuse_state$reuse_age)) 0L else solver_reuse_state$reuse_age)
    reuse_max_age <- control$reuse_preconditioner_max_age
    can_reuse <- isTRUE(control$reuse_preconditioner) &&
      !is.null(solver_reuse_state) &&
      identical(solver_reuse_state$type, "amg") &&
      identical(solver_reuse_state$signature, signature) &&
      identical(as.integer(solver_reuse_state$n_vertices), resolution$n_vertices) &&
      (is.infinite(reuse_max_age) || reuse_age < as.integer(reuse_max_age))

    if (can_reuse)
    {
      amg_reduced_laplacian_rebuild(
        solver_reuse_state$handle,
        conductance,
        edge_pairs
      )
      return(list(type = "amg",
                  requested_type = resolution$requested_type,
                  auto_reason = resolution$reason,
                  n_vertices = resolution$n_vertices,
                  n_rhs = resolution$n_rhs,
                  handle = solver_reuse_state$handle,
                  conductance = conductance,
                  edge_pairs = edge_pairs,
                  control = control,
                  signature = signature,
                  reused_preconditioner = TRUE,
                  reuse_age = reuse_age + 1L))
    }

    return(list(type = "amg",
                requested_type = resolution$requested_type,
                auto_reason = resolution$reason,
                n_vertices = resolution$n_vertices,
                n_rhs = resolution$n_rhs,
                handle = amg_reduced_laplacian_create(
                  conductance,
                  edge_pairs,
                  tol = control$tol,
                  maxit = as.integer(control$maxit),
                  coarse_enough = as.integer(control$coarse_enough),
                  npre = as.integer(control$npre),
                  npost = as.integer(control$npost),
                  sa_relax = control$sa_relax,
                  aggr_eps_strong = control$aggr_eps_strong,
                  estimate_spectral_radius = isTRUE(control$estimate_spectral_radius),
                  power_iters = as.integer(control$power_iters)
                ),
                conductance = conductance,
                edge_pairs = edge_pairs,
                control = control,
                signature = signature,
                reused_preconditioner = FALSE,
                reuse_age = 0L))
  }

  list(type = solver,
       requested_type = resolution$requested_type,
       auto_reason = resolution$reason,
       n_vertices = resolution$n_vertices,
       n_rhs = resolution$n_rhs,
       conductance = conductance,
       edge_pairs = .graph_edge_pairs(s, length(conductance)),
       control = control)
}

.terradish_solver_solve <- function(solver_state, rhs, warm_start = NULL)
{
  common_info <- list(requested_type = solver_state$requested_type,
                      auto_reason = solver_state$auto_reason,
                      n_vertices = solver_state$n_vertices,
                      n_rhs = solver_state$n_rhs)

  if (solver_state$type == "direct")
  {
    permutation <- solver_state$reference_permutation
    if (!is.null(permutation))
    {
      # Every reduced RHS corresponds to a zero-sum full-graph RHS. Supply
      # its omitted row before grounding a different vertex.
      rhs <- rbind(as.matrix(rhs), -colSums(rhs))
      rhs <- rhs[utils::head(permutation, -1L), , drop = FALSE]
    }
    solve_backend <- if (is.null(solver_state$solve_backend))
      "matrix"
    else
      solver_state$solve_backend

    if (identical(solve_backend, "cholmod_cpp_cached"))
    {
      out <- cholmod_direct_solve(solver_state$handle, as.matrix(rhs))
      solution <- out$solution
      solve_time <- out$solve_time
    }
    else if (identical(solve_backend, "cholmod_cpp"))
    {
      out <- cholmod_factor_solve(solver_state$factor, as.matrix(rhs))
      solution <- out$solution
      solve_time <- out$solve_time
    }
    else
    {
      solve_start <- proc.time()[["elapsed"]]
      solution <- .terradish_with_solver_warning_guard(
        solve(solver_state$factor, rhs),
        context = "Failed to solve the reduced Laplacian."
      )
      solve_time <- proc.time()[["elapsed"]] - solve_start
    }

    relative_residual <- NA_real_
    refinement_steps <- 0L
    if (!is.null(solver_state$system_matrix))
    {
      denominator <- pmax(1, apply(abs(as.matrix(rhs)), 2, max))
      tolerance <- solver_state$control$residual_tolerance
      repeat
      {
        residual <- as.matrix(solver_state$system_matrix %*% solution - rhs)
        relative_residual <- max(apply(abs(residual), 2, max) / denominator)
        if (is.finite(relative_residual) && relative_residual <= tolerance)
          break
        if (!is.finite(relative_residual) || refinement_steps >= solver_state$control$refinement_steps)
          stop("Direct graph solve did not meet residual tolerance (", signif(relative_residual, 4),
               " > ", signif(tolerance, 4), "). Reduce conductance contrast or inspect graph conditioning.",
               call. = FALSE)
        refine_start <- proc.time()[["elapsed"]]
        correction <- switch(solve_backend,
          cholmod_cpp_cached = cholmod_direct_solve(solver_state$handle, -residual)$solution,
          cholmod_cpp = cholmod_factor_solve(solver_state$factor, -residual)$solution,
          matrix = solve(solver_state$factor, -residual))
        solution <- solution + correction
        solve_time <- solve_time + proc.time()[["elapsed"]] - refine_start
        refinement_steps <- refinement_steps + 1L
      }
    }
    if (!is.null(permutation))
    {
      solution <- rbind(as.matrix(solution), 0)[order(permutation), , drop = FALSE]
      solution <- sweep(solution[-nrow(solution), , drop = FALSE],
                         2, solution[nrow(solution), ], "-")
    }
    return(list(solution = solution,
                info = c(list(type = "direct",
                              factorization = solver_state$factorization,
                              solve_backend = solve_backend,
                              reference_vertex = solver_state$reference_vertex,
                              relative_residual = relative_residual,
                              residual_tolerance = solver_state$control$residual_tolerance,
                              refinement_steps = refinement_steps,
                              reused_factor_template = isTRUE(solver_state$reused_factor_template),
                              setup_time = solver_state$setup_time,
                              solve_time = solve_time),
                         common_info),
                warm_start = as.matrix(solution)))
  }

  if (solver_state$type == "amg")
  {
    out <- amg_reduced_laplacian_solve(
      solver_state$handle,
      as.matrix(rhs),
      x0 = if (is.null(warm_start)) NULL else as.matrix(warm_start),
      tol = solver_state$control$tol,
      maxit = as.integer(solver_state$control$maxit)
    )
    if (!all(out$converged))
      stop("AMG solver failed to converge for ", sum(!out$converged), " RHS column(s)")
    return(list(solution = out$solution,
                info = c(list(type = "amg",
                              converged = out$converged,
                              iterations = out$iterations,
                              residual_norm = out$residual_norm,
                              target_tol = solver_state$control$tol,
                              target_maxit = solver_state$control$maxit,
                              adaptive_phase = solver_state$control$adaptive_phase,
                              reused_preconditioner = isTRUE(solver_state$reused_preconditioner),
                              reuse_age = as.integer(solver_state$reuse_age),
                              setup_time = out$setup_time,
                              solve_time = out$solve_time,
                              n_reduced = out$n_reduced,
                              nnz = out$nnz),
                         common_info),
                warm_start = out$solution))
  }

  stop("Unknown solver type: ", solver_state$type)
}

.terradish_new_worker_pool <- function(cores, worker_libpaths = .libPaths())
{
  pool <- new.env(parent = emptyenv())
  pool$cores <- as.integer(cores)
  pool$worker_libpaths <- worker_libpaths
  pool$cluster <- NULL
  pool
}

.terradish_worker_pool_cluster <- function(pool, workers)
{
  stopifnot(is.environment(pool))
  workers <- as.integer(workers)
  if (!is.null(pool$cluster) && length(pool$cluster) != workers)
  {
    try(parallel::stopCluster(pool$cluster), silent = TRUE)
    pool$cluster <- NULL
  }
  if (is.null(pool$cluster))
  {
    pool$cluster <- parallel::makeCluster(workers)
    worker_libpaths <- pool$worker_libpaths
    parallel::clusterExport(pool$cluster, "worker_libpaths", envir = environment())
    parallel::clusterEvalQ(pool$cluster, {
      .libPaths(worker_libpaths)
      library(terradish)
      NULL
    })
  }
  pool$cluster
}

.terradish_stop_worker_pool <- function(pool)
{
  if (is.environment(pool) && !is.null(pool$cluster))
  {
    try(parallel::stopCluster(pool$cluster), silent = TRUE)
    pool$cluster <- NULL
  }
  invisible(NULL)
}

.terradish_algorithm_derivative_results <- function(idx, state, cores,
                                                     worker_libpaths = .libPaths(),
                                                     worker_pool = NULL)
{
  n_workers <- min(as.integer(cores), length(idx))
  splits <- split(idx, cut(idx, breaks = n_workers, labels = FALSE))
  if (is.null(worker_pool))
  {
    worker_pool <- .terradish_new_worker_pool(n_workers, worker_libpaths)
    on.exit(.terradish_stop_worker_pool(worker_pool), add = TRUE)
  }
  cl <- .terradish_worker_pool_cluster(worker_pool, length(splits))

  chunks <- parLapply(cl, splits, .terradish_algorithm_derivative_chunk, state = state)
  out <- unlist(chunks, recursive = FALSE)
  attr(out, "solver_info") <- lapply(chunks, attr, "solver_info")
  out
}

.terradish_solver_info_list <- function(info)
{
  if (is.null(info))
    return(list())
  if (!is.null(names(info)) && "type" %in% names(info))
    return(list(info))
  info
}

.terradish_solver_info_value <- function(info, name)
{
  value <- info[[name]]
  if (is.null(value))
    return(0)
  sum(as.numeric(value), na.rm = TRUE)
}

#' Low-level likelihood and derivatives at one parameter value
#'
#' Calculates likelihood, gradient, Hessian, and partial derivatives of a
#' parameterized conductance surface, given a function mapping spatial data to
#' conductance and a function mapping resistance distance (covariance) to
#' the genetic response. This is the evaluation that \code{\link{terradish}}
#' calls at every optimizer step; most users never call it directly. The
#' approach of fitting one parameterized surface is described by Peterman and
#' Pope (2021).
#'
#' @param f A function of class \code{"terradish_conductance_model"}, as
#'   returned by a conductance-model factory such as
#'   \code{\link{loglinear_conductance}} (see
#'   \code{\link{terradish_conductance_model_factory}}).
#' @param g A function of class \code{"terradish_measurement_model"} (see
#'   \code{\link{terradish_measurement_model}}).
#' @param s An object of class \code{"terradish_graph"}
#' @param S A matrix of observed genetic distances or covariance, as required
#'   by \code{g}
#' @param theta Parameters for conductance surface (e.g. inputs to 'f')
#' @param phi Optional warm-start values for the nuisance-parameter subproblem.
#' @param nu Effective Wishart degrees of freedom, passed through to
#'   measurement models that require it.
#' @param objective Compute negative loglikelihood?
#' @param gradient Compute gradient of negative loglikelihood wrt theta?
#' @param hessian Compute Hessian matrix of negative loglikelihood wrt theta?
#' @param partial Compute partial derivatives of negative loglikelihood wrt theta and spatial covariates/observed genetic distances
#' @param nonnegative Force regression-like 'measurement_model' to have nonnegative slope?
#' @param validate Numerical validation via 'numDeriv' (very slow, use for debugging small examples)
#' @param cores Number of worker processes to use for per-parameter derivative calculations. \code{1} evaluates serially.
#' @param curvature Which curvature to return in \code{hessian}. \code{"exact"}
#'   (default) returns the exact Hessian of the negative log-likelihood.
#'   \code{"gauss_newton"} returns the Gauss-Newton / Fisher-information
#'   approximation, obtained by dropping the two residual-weighted
#'   second-derivative terms (the second derivative of the resistance covariance
#'   \eqn{E} and of conductance with respect to \code{theta}). It is an
#'   information-based approximation and is positive semidefinite when the
#'   retained measurement-model curvature is positive semidefinite. It equals
#'   the exact Hessian only when the omitted terms are zero or negligible;
#'   convergence alone does not guarantee equality. A large gap can reflect
#'   residual structure, model mismatch, or numerical instability and should be
#'   investigated rather than assigned a unique cause. It also requires only
#'   first derivatives of the conductance model, which is useful for Gaussian
#'   scale-aware and spline conductance models whose second derivatives are
#'   expensive or unstable. The number of linear solves is the same as for the
#'   exact Hessian.
#' @param solver Linear-system solver. \code{"direct"} uses sparse Cholesky, \code{"amg"} uses algebraic multigrid, and \code{"auto"} chooses between them.
#' @param solver_control Optional named list of solver settings. For \code{solver = "direct"}, supported entries include \code{factorization} (\code{"auto"}, \code{"simplicial_ldl"}, \code{"simplicial_ll"}, or \code{"supernodal_ll"}), \code{solve_backend} (\code{"matrix"} or the experimental \code{"cholmod_cpp"} and \code{"cholmod_cpp_cached"} backends), \code{supernodal_min_vertices}, \code{supernodal_max_rhs}, and \code{perm}. For \code{solver = "auto"}, supported selection entries include \code{auto_direct_max_vertices}, \code{auto_amg_min_vertices}. The legacy \code{auto_direct_max_rhs} is ignored. For \code{solver = "amg"}, supported entries include \code{tol}, \code{maxit}, \code{coarse_enough}, \code{npre}, \code{npost}, \code{sa_relax}, \code{aggr_eps_strong}, \code{estimate_spectral_radius}, \code{power_iters}, and \code{reuse_preconditioner}.
#'   \code{reuse_preconditioner_max_age} can be set to a finite nonnegative
#'   value to periodically rebuild the AMG hierarchy instead of reusing it
#'   indefinitely.
#'   Direct solvers also accept \code{reference = "auto"} (default), which
#'   grounds a maximum-conductance vertex when the conductance ratio exceeds
#'   one million, or \code{"last"} and \code{"max_conductance"}. This changes
#'   the numerical reference potential while preserving the graph and model.
#'   It improves some stiff solves but cannot guarantee accuracy at arbitrary
#'   conductance contrasts.
#'   Direct solves check the maximum absolute residual in each right-hand
#'   side, divided by its maximum absolute input or one, whichever is larger.
#'   \code{residual_tolerance = 1e-8} rejects unresolved systems by default;
#'   \code{Inf} disables this check for diagnosis. A small residual is
#'   necessary but does not guarantee small forward error on an ill-conditioned
#'   graph.
#'   Before rejection, \code{refinement_steps = 3} permits up to three
#'   correction solves using the same factorization and the current residual.
#'   Direct supernodal factorizations can benefit from a threaded BLAS, but the
#'   relevant thread counts are controlled by the external R/BLAS build rather
#'   than by \code{terradish_algorithm()}.
#'   If the direct solver stops with a CHOLMOD or
#'   non-positive-definite reduced Laplacian message, the current conductance
#'   values made the graph numerically singular. Check for missing or infinite
#'   raster covariates, use scaled covariates and moderate starting values near
#'   zero, and try \code{solver = "auto"} or \code{solver = "amg"} while
#'   diagnosing the fit.
#' @param solver_warm_start Optional initial guess for the reduced-system solve. This is primarily useful for iterative solvers when evaluating nearby parameter values.
#' @param solver_reuse_state Optional reusable solver state returned by a prior
#'   \code{terradish_algorithm()} call. This is used to reuse AMG hierarchy
#'   information or compatible direct CHOLMOD factorization state across nearby
#'   evaluations.
#' @param measurement_control Optional \code{\link{NewtonRaphsonControl}} object
#'   used to profile nuisance parameters. The default retains the package's
#'   high-accuracy profiling tolerances.
#' @param worker_pool Optional reusable worker pool created internally by
#'   \code{\link{terradish}}. Most users should leave this as \code{NULL}.
#'
#' @return A list containing at a minimum:
#'  \item{covariance}{rows/columns of the generalized inverse of the graph Laplacian for a subset of target vertices}
#' Additionally, if 'objective == TRUE':
#'  \item{objective}{(if 'objective') the negative loglikelihood}
#'  \item{phi}{(if 'objective') fitted values of the nuisance parameters of 'g'}
#'  \item{subproblem}{(if 'objective') convergence code and iteration count
#'    for the nuisance-parameter profile}
#'  \item{boundary}{(if 'objective') is the solution on the boundary (e.g. no genetic structure)?}
#'  \item{fitted}{(if 'objective') matrix of expected genetic distances among target vertices}
#'  \item{gradient}{(if 'gradient') gradient of negative loglikelihood with respect to theta}
#'  \item{hessian}{(if 'hessian') Hessian matrix of the negative loglikelihood with respect to theta}
#'  \item{partial_X}{(if 'partial') Jacobian of the gradient with respect to the spatial covariates}
#'  \item{partial_S}{(if 'partial') Jacobian of the gradient with respect to the observed genetic distances}
#'
#' @references
#' Peterman WE, Pope NS (2021). The use and misuse of regression models in
#' landscape genetic analyses. Molecular Ecology, 30, 37--47.
#' \doi{10.1111/mec.15716}.
#'
#' @seealso \code{\link{terradish}}, \code{\link{terradish_grid}}
#'
#' @family model fitting
#'
#' @examples
#' \donttest{
#' library(terra)
#'
#' data(melip)
#' covariates <- c(terra::unwrap(melip.altitude),
#'                 terra::unwrap(melip.forestcover))
#' coords <- terra::unwrap(melip.coords)
#' names(covariates) <- c("altitude", "forestcover")
#' # Coarsened so the example runs quickly; name layers, then scale.
#' covariates <- scale_covariates(terra::aggregate(covariates, fact = 3,
#'                                                 na.rm = TRUE))
#' # Keep one site per raster cell (some melip sites share a cell).
#' keep <- !duplicated(terra::cellFromXY(covariates, terra::crds(coords)))
#' Fst <- melip.Fst[keep, keep]
#' surface <- conductance_surface(covariates, coords[keep])
#' conductance_model <- loglinear_conductance(~ altitude + forestcover, surface$x)
#'
#' # One evaluation at theta = (-0.3, 0.3): negative log-likelihood, its
#' # gradient and Hessian with respect to theta, and the profiled nuisance
#' # parameters.
#' value <- terradish_algorithm(conductance_model, leastsquares,
#'                              surface, Fst, theta = c(-0.3, 0.3))
#' value$objective
#' value$gradient
#' value$phi
#' }
#' @export
terradish_algorithm <- function(f, g, s, S, theta, nu = NULL, phi = NULL, objective = TRUE, gradient = TRUE, hessian = TRUE, partial = TRUE, nonnegative = TRUE, validate = FALSE, cores = 1L, curvature = c("exact", "gauss_newton"), solver = c("direct", "auto", "amg"), solver_control = NULL, solver_warm_start = NULL, solver_reuse_state = NULL, measurement_control = NULL, worker_pool = NULL)
{
  stopifnot(inherits(f, c("terradish_conductance_model",
                          "radish_conductance_model")))
  stopifnot(inherits(g, c("terradish_measurement_model",
                          "radish_measurement_model")))
  stopifnot(inherits(s, c("terradish_graph", "radish_graph")))

  stopifnot(is.matrix(S)     )
  stopifnot(is.numeric(theta))

  stopifnot(length(s$demes) == nrow(S)  )
  stopifnot(        nrow(S) == ncol(S)  )
  S <- .validate_measurement_response(g, S)
  solver <- match.arg(solver)
  curvature <- match.arg(curvature)
  gauss_newton <- identical(curvature, "gauss_newton")

  symm <- function(X) (X + t(X))/2

  # conductance
  C <- f(theta)
  df__dtheta_matrix <- .conductance_df_dtheta_matrix(C, theta)

  # Form the Laplacian. "adj" is assumed to contain at a minimum
  # the upper triangular part of the Laplacian (e.g. all edges [i,j]
  # where i < j). Duplicated edges are ignored.
  N     <- length(C$conductance)
  reduced_index <- .graph_reduced_index(s, N)
  Zn   <- .graph_rhs(s, N)
  solver_state <- .terradish_solver_setup(s, C$conductance, solver = solver, solver_control = solver_control, solver_reuse_state = solver_reuse_state)
  solve_main <- .terradish_solver_solve(solver_state, Zn, warm_start = solver_warm_start)
  derivative_solver_info <- list()
  G    <- solve_main$solution
  Gmat <- as.matrix(G)
  tG   <- t(Gmat)
  E    <- graph_rhs_crossprod(s$demes, N, Gmat)

  if (objective || gradient || hessian)
  {
    # measurement model
    E_dense <- as.matrix(E)
    if (is.null(measurement_control))
      measurement_control <- NewtonRaphsonControl(verbose = FALSE,
                                                   ftol = 1e-10,
                                                   ctol = 1e-10)
    subproblem <- radish_subproblem(g = g, E = E_dense, S = S, nu = nu, phi = phi,
                                    nonnegative = nonnegative,
                                    control = measurement_control)
    phi        <- subproblem$phi
    loglik     <- subproblem$loglikelihood

    # gradient calculation
    grad      <- rep(0, length(theta))
    hess      <- matrix(0, length(theta), length(theta))
    phi_sensitivity <- matrix(0, length(phi), length(theta),
                               dimnames = list(rownames(phi), names(theta)))
    partial_X <- NULL
    partial_S <- NULL
    if (gradient || hessian || partial)
    {
      dl_dE    <- subproblem$gradient 
      dl_dQnG  <- dl_dE %*% tG
      dl_dC    <- backpropagate_laplacian_to_conductance(dl_dQnG, tG, s$adj)
      grad <- c(crossprod(df__dtheta_matrix, c(dl_dC)))

      # hessian and mixed partial derivative calculations
      if (hessian || partial)
      {
        if (partial)
        {
          partial_X <- array(0, c(N, length(theta), length(theta)))
          partial_S <- array(0, c(nrow(S), ncol(S), length(theta)))
        }
        idx <- seq_along(theta)
        # Workers attach the installed package and receive `state` by
        # serialization, so this branch is only safe when (a) we really are an
        # installed namespace and (b) the solver state contains no external
        # pointer. Note environmentName() on a namespace returns the bare
        # package name ("terradish"), not "namespace:terradish"; testing for the
        # latter silently disabled this branch entirely.
        serializable_solver <- !identical(solver_state$type, "amg") &&
          !identical(solver_state$solve_backend, "cholmod_cpp_cached")
        can_parallel <- as.integer(cores) > 1L &&
          length(idx) > 1L &&
          serializable_solver &&
          .use_namespace_workers()

        if (can_parallel)
        {
          derivative_state <- list(C = C,
                                   s = s,
                                   G = Gmat,
                                   tG = tG,
                                   Zn = Zn,
                                   solver_state = solver_state,
                                   df__dtheta_matrix = df__dtheta_matrix,
                                   subproblem = subproblem,
                                   dl_dE = dl_dE,
                                   dl_dC = dl_dC,
                                   theta = theta,
                                   partial = partial,
                                   gauss_newton = gauss_newton,
                                   N = N)
          derivative_results <- .terradish_algorithm_derivative_results(
            idx = idx,
            state = derivative_state,
            cores = cores,
            worker_libpaths = .libPaths(),
            worker_pool = worker_pool
          )
        }
        else
        {
          derivative_state <- list(C = C,
                                   s = s,
                                   G = Gmat,
                                   tG = tG,
                                   Zn = Zn,
                                   solver_state = solver_state,
                                   df__dtheta_matrix = df__dtheta_matrix,
                                   subproblem = subproblem,
                                   dl_dE = dl_dE,
                                   dl_dC = dl_dC,
                                   theta = theta,
                                   partial = partial,
                                   gauss_newton = gauss_newton,
                                   N = N)
    derivative_results <- .terradish_algorithm_derivative_chunk(idx, derivative_state)
        }
        derivative_solver_info <- .terradish_solver_info_list(
          attr(derivative_results, "solver_info")
        )

        for (res in derivative_results)
        {
          k <- res$k
          hess[k, ] <- res$hess_row
          phi_sensitivity[, k] <- res$phi_sensitivity
          if (partial)
          {
            partial_X[, k, ] <- res$partial_X_k
            partial_S[, , k] <- res$partial_S_k
          }
        }
        if (gauss_newton)
          hess <- symm(hess)
      }
    }
  }

  # numerical validation
  if (validate)
  {
    num_gradient <- .numderiv_grad(function(theta) 
                                   terradish_algorithm(f = f,
                                                    g = g, 
                                                    s = s,
                                                    S = S, 
                                                    theta = theta)$objective, 
                                   theta, method = "Richardson")

    num_hessian  <- .numderiv_hessian(function(theta) 
                                      terradish_algorithm(f = f,
                                                       g = g, 
                                                      s = s,
                                                      S = S, 
                                                      theta = theta)$objective, 
                                      theta, method = "Richardson")

    warning("Numerical validation of `partial_X` is disabled for formula-based conductance models.",
            call. = FALSE)
    num_partial_X <- NULL

    num_partial_S <- array(t(.numderiv_jacobian(function(S) 
                                                terradish_algorithm(f = f,
                                                                 g = g, 
                                                                 s = s,
                                                                 S = S, 
                                                                 theta = theta)$gradient, 
                                                S, method = "simple")), 
                           c(nrow(S), ncol(S), length(theta)))
  }

  solver_infos <- c(list(solve_main$info), derivative_solver_info)
  algorithm_diagnostics <- list(
    solver_setups = 1L,
    solver_solves = length(solver_infos),
    solver_setup_time = .terradish_solver_info_value(solve_main$info, "setup_time"),
    solver_solve_time = sum(vapply(solver_infos,
                                    .terradish_solver_info_value,
                                    numeric(1),
                                    name = "solve_time"))
  )

  list (covariance    = E,
         objective     = if(!objective) NULL else loglik,
         phi           = if(!objective) NULL else phi,
         subproblem    = if(!objective) NULL else
           list(convergence = subproblem$convergence,
                iters = subproblem$iters),
         phi_hessian   = if(!objective) NULL else subproblem$fit$hessian,
         phi_sensitivity = if(!objective || !hessian) NULL else phi_sensitivity,
         boundary      = if(!objective) NULL else subproblem$boundary,
         no_structure_boundary = if(!objective) NULL else subproblem$no_structure_boundary,
         residual_variance_zero_limit = if(!objective) NULL else subproblem$fit$residual_variance_zero_limit,
         rho_boundary = if(!objective) NULL else subproblem$fit$rho_boundary,
         fitted        = if(!objective) NULL else subproblem$fit$fitted,
         gradient      = if(!gradient) NULL else grad * (1 - subproblem$no_structure_boundary),
         hessian       = if(!hessian) NULL else hess * (1 - subproblem$no_structure_boundary),
         partial_X     = if(!partial) NULL else partial_X * (1 - subproblem$no_structure_boundary),
         partial_S     = if(!partial) NULL else partial_S * (1 - subproblem$no_structure_boundary),
         num_gradient  = if(!validate)  NULL else num_gradient,
         num_hessian   = if(!validate)  NULL else num_hessian,
         num_partial_X = if(!validate)  NULL else num_partial_X,
         num_partial_S = if(!validate)  NULL else num_partial_S,
         solver_info   = solve_main$info,
         algorithm_diagnostics = algorithm_diagnostics,
         solver_warm_start = solve_main$warm_start,
      solver_reuse_state = switch(
            solver_state$type,
            amg = list(
              type = "amg",
             handle = solver_state$handle,
             signature = solver_state$signature,
             reuse_age = solver_state$reuse_age,
             n_vertices = solver_state$n_vertices
           ),
           direct = if (identical(solver_state$solve_backend, "cholmod_cpp_cached"))
           {
             list(
               type = "direct",
               handle = solver_state$handle,
               signature = solver_state$signature
             )
           }
           else
           {
             list(
               type = "direct",
               factor = solver_state$factor,
               signature = solver_state$signature
             )
           },
            NULL
          ))
}

#' Legacy radish algorithm wrapper
#'
#' Deprecated compatibility wrapper retained for legacy code that still calls
#' \code{radish_algorithm()} directly.
#'
#' @param ... Arguments passed through the deprecated
#'   \code{radish_algorithm()} compatibility wrapper to
#'   \code{\link{terradish_algorithm}}.
#' @name legacy_radish_algorithm_wrapper
#' @inherit terradish_algorithm return
#' @keywords internal
NULL

#' @rdname legacy_radish_algorithm_wrapper
#' @export
radish_algorithm <- function(...)
{
  .terradish_deprecate("radish_algorithm", "terradish_algorithm")
  .terradish_forward_call(match.call(), "terradish_algorithm")
}

# Internal compatibility aliases retained for housekeeping-sized refactors.
.radish_algorithm_derivative_chunk <- .terradish_algorithm_derivative_chunk
.radish_auto_solver_defaults <- .terradish_auto_solver_defaults
.radish_resolve_solver <- .terradish_resolve_solver
.radish_amg_reuse_signature <- .terradish_amg_reuse_signature
.radish_direct_control_defaults <- .terradish_direct_control_defaults
.radish_resolve_direct_factorization <- .terradish_resolve_direct_factorization
.radish_direct_signature <- .terradish_direct_signature
.radish_solver_setup <- .terradish_solver_setup
.radish_solver_solve <- .terradish_solver_solve
.radish_algorithm_derivative_results <- .terradish_algorithm_derivative_results
