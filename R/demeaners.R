#' Demeaning backends
#'
#' Objects selecting the algorithm that partials out the fixed-effects (and
#' the variables with varying slopes) in [`feols`], [`feglm`], [`fepois`] and
#' [`demean`].
#' `MapDemeaner()` is fixest's native method of alternating projections.
#' `LsmrDemeaner()` is the preconditioned LSMR solver of the optional package
#' `withinr`.
#'
#' @param fixef_tol Convergence tolerance of the MAP backend.
#' @param fixef_maxiter Maximum number of iterations.
#' @param extraProj,iter_warmup,iter_projAfterAcc,iter_grandAcc Arguments passed
#' to [`demeaning_algo`].
#' @param fixef_atol,fixef_btol Tolerances of the LSMR backend. `withinr` takes
#' a single tolerance: the larger of the two is used.
#' @param preconditioner Preconditioner of the LSMR backend: `"auto"` (the
#' `withinr` default), `"adaptive"`, `"additive"`, `"diagonal"` or `"off"`.
#' Can also be a `withinr::PreconditionerConfig` object, or a built
#' `withinr::Preconditioner()` to reuse.
#' @param local_size `NULL` (default) or the size of the local
#' reorthogonalization window of LSMR.
#'
#' @details
#' The LSMR backend is used when there are two or more fixed-effects, with or
#' without varying slopes. With a single fixed-effect the solution has a closed
#' form and the native backend is always used.
#'
#' The LSMR backend runs on `nthreads` threads. When `nthreads` is 1, which is
#' always the case when fixest is built without OpenMP, the environment variable
#' `WITHINR_NUM_THREADS` gives its number of threads (default is 1).
#'
#' @return
#' A `fixest_demeaner` object, to be passed to the argument `demeaner` of
#' [`feols`], [`feglm`], [`fepois`] or [`demean`].
#'
#' @examples
#'
#' base = setNames(iris, c("y", "x1", "x2", "x3", "species"))
#' base$fe = rep(1:5, 30)
#'
#' feols(y ~ x1 | species + fe, base, demeaner = MapDemeaner(fixef_tol = 1e-8))
#'
#' if(requireNamespace("withinr", quietly = TRUE)){
#'   feols(y ~ x1 | species[x2] + fe, base, demeaner = LsmrDemeaner())
#'   # "lsmr" is a shortcut for LsmrDemeaner()
#'   feols(y ~ x1 | species[x2] + fe, base, demeaner = "lsmr")
#' }
#'
#' @export
MapDemeaner = function(fixef_tol = 1e-6, fixef_maxiter = 10000,
                       extraProj = 0, iter_warmup = 15,
                       iter_projAfterAcc = 40, iter_grandAcc = 4){

  check_arg(fixef_tol, "numeric scalar GT{(10000*.Machine$double.eps)}")
  check_arg(fixef_maxiter, "integer scalar GE{1}")
  check_arg("integer scalar", extraProj, iter_warmup, iter_projAfterAcc, iter_grandAcc)

  res = list(
    fixef_tol = fixef_tol,
    fixef_maxiter = as.integer(fixef_maxiter),
    fixef.algo = demeaning_algo(extraProj, iter_warmup, iter_projAfterAcc,
                                iter_grandAcc, internal = TRUE)
  )

  class(res) = c("fixest_demeaner_map", "fixest_demeaner")
  res
}

#' @rdname MapDemeaner
#' @export
LsmrDemeaner = function(fixef_atol = 1e-6, fixef_btol = 1e-6,
                        fixef_maxiter = 10000, preconditioner = "auto",
                        local_size = NULL){

  fixest_require_withinr()

  check_arg(fixef_atol, fixef_btol, "numeric scalar GT{(10000*.Machine$double.eps)}")
  check_arg(fixef_maxiter, "integer scalar GE{1}")
  check_arg(local_size, "NULL integer scalar GE{1}")
  check_arg(preconditioner, "character scalar | class(within_preconditioner_config, within_preconditioner)")
  if(is.character(preconditioner)){
    check_set_arg(preconditioner, "match(auto, adaptive, additive, diagonal, off)")
  }

  # fixef_tol and fixef.algo: used when the native backend takes over
  # (single fixed-effect)
  res = list(
    fixef_atol = fixef_atol,
    fixef_btol = fixef_btol,
    fixef_tol = max(fixef_atol, fixef_btol),
    fixef_maxiter = as.integer(fixef_maxiter),
    fixef.algo = demeaning_algo(internal = TRUE),
    preconditioner = preconditioner,
    local_size = local_size
  )

  class(res) = c("fixest_demeaner_lsmr", "fixest_demeaner")
  res
}

fixest_require_withinr = function(){
  # NOTA: the name of this function makes it a regular fixest error in feols
  if(!requireNamespace("withinr", quietly = TRUE)){
    stop("The LSMR demeaner requires the package 'withinr'. You can install it with: ",
         "install.packages('withinr', repos = c('https://py-econometrics.r-universe.dev', ",
         "'https://cloud.r-project.org'))")
  }
}

#' @export
print.fixest_demeaner = function(x, ...){
  if(inherits(x, "fixest_demeaner_lsmr")){
    backend = "LSMR"
    args = c("fixef_atol", "fixef_btol", "fixef_maxiter", "preconditioner", "local_size")
  } else {
    backend = "MAP"
    args = c("fixef_tol", "fixef_maxiter")
  }

  cat("<fixest_demeaner: ", backend, ">\n", sep = "")
  for(arg in args){
    value = x[[arg]]
    cat("  ", arg, ": ", if(is.atomic(value)) format(value) else class(value)[1], "\n", sep = "")
  }

  invisible(x)
}

fixest_resolve_demeaner = function(demeaner, explicit_args = NULL){
  # demeaner: the argument `demeaner` of feols/demean
  # explicit_args: the native demeaning arguments explicitly given by the user
  # => returns NULL (native backend with the regular arguments) or a
  #    fixest_demeaner object, whose values replace the regular arguments

  check_arg(demeaner, "NULL character scalar | class(fixest_demeaner)", .up = 1)

  if(is.character(demeaner)){
    check_set_arg(demeaner, "match(map, lsmr)", .up = 1)
    demeaner = if(demeaner == "lsmr") LsmrDemeaner() else NULL
  }

  if(!is.null(demeaner) && length(explicit_args) > 0){
    stop("The argument `demeaner` cannot be combined with ",
         paste0("`", explicit_args, "`", collapse = ", "),
         ": please set the values in MapDemeaner() or LsmrDemeaner() instead.")
  }

  demeaner
}

fixest_demean = function(y, X_raw, r_weights, iterMax, diffMax, r_nb_id_Q,
                         fe_id_list, table_id_I, slope_flag_Q, slope_vars_list,
                         r_init, nthreads, fixef.algo, demeaner = NULL){
  # Same arguments and same return value as cpp_demean

  # single fixed-effect: closed form, the native backend is exact
  if(inherits(demeaner, "fixest_demeaner_lsmr") && length(fe_id_list) > 1){
    lsmr_demean(y, X_raw, r_weights, iterMax, diffMax, fe_id_list, slope_flag_Q,
                slope_vars_list, nthreads, demeaner)
  } else {
    cpp_demean(y, X_raw, r_weights, iterMax, diffMax, r_nb_id_Q,
               fe_id_list, table_id_I, slope_flag_Q, slope_vars_list,
               r_init, nthreads,
               algo_extraProj = fixef.algo$extraProj,
               algo_iter_warmup = fixef.algo$iter_warmup,
               algo_iter_projAfterAcc = fixef.algo$iter_projAfterAcc,
               algo_iter_grandAcc = fixef.algo$iter_grandAcc)
  }
}

lsmr_demean = function(y, X, weights, iterMax, diffMax, fe_id_list, slope_flag,
                       slope_vars, nthreads, demeaner){
  # Same conventions as cpp_demean:
  # - y: vector or list of vectors, X: matrix. Any of them is 0 when absent
  #   (and returned as a scalar 0 for y, a 1 x 1 matrix for X).
  # - slope_flag[q]: number of varying slopes of the q-th fixed-effect,
  #   negative when the fixed-effect itself is excluded
  # - slope_vars: all the variables with varying slopes, in the order of the
  #   fixed-effects (a list, or a vector/matrix when coming from demean)

  if(!is.list(slope_vars)) slope_vars = as.data.frame(slope_vars)

  is_y_list = is.list(y)
  if(is_y_list) y = do.call(cbind, y)
  n_X = if(length(X) > 1) NCOL(X) else 0
  n_y = if(length(y) > 1) NCOL(y) else 0

  n_slopes = abs(slope_flag)
  slope_start = cumsum(n_slopes) - n_slopes
  design = lapply(seq_along(fe_id_list), function(q){
    withinr::Effect(fe_id_list[[q]], intercept = slope_flag[q] >= 0,
                    slopes = slope_vars[slope_start[q] + seq_len(n_slopes[q])])
  })

  preconditioner = demeaner$preconditioner
  res = withinr::within_solve_batch(
    design, cbind(if(n_X > 0) X, if(n_y > 0) y),
    weights = if(length(weights) > 1) weights,
    options = withinr::LsmrOptions(tol = diffMax, maxiter = iterMax,
                                   local_size = demeaner$local_size),
    preconditioner = if(!identical(preconditioner, "auto")) preconditioner,
    threads = if(nthreads > 1) nthreads
  )

  # fixest detects the absence of convergence with iterations >= fixef.iter
  iterations = as.integer(res$iterations)
  iterations[!res$converged] = iterMax

  demeaned = res$demeaned
  y_demean = 0
  if(is_y_list){
    y_demean = lapply(n_X + seq_len(n_y), function(i) demeaned[, i])
  } else if(n_y > 0){
    y_demean = demeaned[, n_X + 1]
  }

  list(X_demean = if(n_X > 0) demeaned[, seq_len(n_X), drop = FALSE] else matrix(0),
       y_demean = y_demean, iterations = iterations, means = 0)
}
