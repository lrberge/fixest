#' LSMR demeaning backend
#'
#' Creates the object to pass to the argument `fixef.algo` of [`feols`], [`feglm`],
#' [`fepois`] and [`demean`] to partial out the fixed-effects (and the variables with
#' varying slopes) with the preconditioned LSMR solver of the optional package `withinr`,
#' instead of fixest's default MAP, the method of alternating projections (see
#' [`demeaning_algo`]).
#'
#' @param preconditioner Preconditioner of LSMR: `"auto"` (the `withinr` default),
#' `"adaptive"`, `"additive"`, `"diagonal"` or `"off"`. Can also be a
#' `withinr::PreconditionerConfig` object.
#' @param local_size `NULL` (default) or the size of the local reorthogonalization
#' window of LSMR.
#'
#' @details
#' LSMR is useful when fixest's default MAP needs many iterations to converge (see the
#' slot `$iterations` of an estimation). This is typically the case when the
#' fixed-effects are sparsely connected, e.g. workers who rarely change firm. When the
#' default MAP converges in a few iterations, it is faster than LSMR.
#'
#' The arguments `fixef.tol` and `fixef.iter` of the estimation functions (`tol` and
#' `iter` in [`demean`]) keep their role: they are the convergence tolerance and the
#' maximum number of iterations of LSMR. The stopping criterion of LSMR differs from the
#' one of fixest's default MAP, so the values of the tolerance are not directly
#' comparable: when the tolerance is not provided, it is equal to `1e-8` with LSMR.
#'
#' LSMR is used when there are two or more fixed-effects, with or without varying
#' slopes. With a single fixed-effect fixest's default MAP is always used.
#'
#' LSMR runs on `nthreads` threads. When `nthreads` is 1, which is always the case when
#' fixest is built without OpenMP, the environment variable `WITHINR_NUM_THREADS` gives
#' its number of threads (default is 1).
#'
#' @return
#' An object of class `demeaning_lsmr`, which is also of class `demeaning_algo`.
#'
#' @seealso
#' [`demeaning_map`] for the settings of fixest's default MAP.
#'
#' @examples
#'
#' base = setNames(iris, c("y", "x1", "x2", "x3", "species"))
#' base$fe = rep(1:5, 30)
#'
#' if(requireNamespace("withinr", quietly = TRUE)){
#'   # "lsmr" is a shortcut for demeaning_lsmr()
#'   feols(y ~ x1 | species[x2] + fe, base, fixef.algo = "lsmr")
#'
#'   feols(y ~ x1 | species[x2] + fe, base, fixef.tol = 1e-10,
#'         fixef.algo = demeaning_lsmr(preconditioner = "additive"))
#' }
#'
#' @export
demeaning_lsmr = function(preconditioner = "auto", local_size = NULL){

  fixest_require_withinr()

  check_arg(local_size, "NULL integer scalar GE{1}")
  check_arg(preconditioner, "character scalar | class(within_preconditioner_config)")
  if(is.character(preconditioner)){
    check_set_arg(preconditioner, "match(auto, adaptive, additive, diagonal, off)")
  }

  res = list(preconditioner = preconditioner, local_size = local_size)
  class(res) = c("demeaning_lsmr", "demeaning_algo")

  res
}

fixest_require_withinr = function(){
  # NOTA: the name of this function makes it a regular fixest error in feols
  if(!requireNamespace("withinr", quietly = TRUE)){
    stop("The LSMR demeaning requires the package 'withinr'. You can install it with: ",
         "install.packages('withinr', repos = c('https://py-econometrics.r-universe.dev', ",
         "'https://cloud.r-project.org'))")
  }
}

setup_fixef_algo = function(fixef.algo){
  # fixef.algo: the argument `fixef.algo` of feols/feglm/demean, already checked
  # => returns a list: the settings of fixest's default MAP or a demeaning_lsmr object

  if(is.character(fixef.algo)){
    check_set_arg(fixef.algo, "match(map, lsmr)", .up = 1)
    fixef.algo = if(fixef.algo == "lsmr") demeaning_lsmr() else NULL
  }

  if(is.null(fixef.algo)){
    fixef.algo = demeaning_algo(internal = TRUE)
  }

  fixef.algo
}

fixest_demean = function(y, X_raw, r_weights, iterMax, diffMax, r_nb_id_Q,
                         fe_id_list, table_id_I, slope_flag_Q, slope_vars_list,
                         r_init, nthreads, fixef.algo){
  # Same arguments and same return value as cpp_demean
  # fixef.algo: the settings of fixest's default MAP or a demeaning_lsmr object

  is_lsmr = inherits(fixef.algo, "demeaning_lsmr")

  if(is_lsmr && length(fe_id_list) > 1){
    return(lsmr_demean(y, X_raw, r_weights, iterMax, diffMax, fe_id_list,
                       slope_flag_Q, slope_vars_list, nthreads, fixef.algo))
  }

  if(is_lsmr){
    # single fixed-effect: fixest's default MAP
    fixef.algo = demeaning_algo(internal = TRUE)
  }

  cpp_demean(y, X_raw, r_weights, iterMax, diffMax, r_nb_id_Q,
             fe_id_list, table_id_I, slope_flag_Q, slope_vars_list,
             r_init, nthreads,
             algo_extraProj = fixef.algo$extraProj,
             algo_iter_warmup = fixef.algo$iter_warmup,
             algo_iter_projAfterAcc = fixef.algo$iter_projAfterAcc,
             algo_iter_grandAcc = fixef.algo$iter_grandAcc)
}

lsmr_demean = function(y, X_raw, r_weights, iterMax, diffMax, fe_id_list,
                       slope_flag_Q, slope_vars_list, nthreads, fixef.algo){
  # The arguments shared with cpp_demean have the same names and the same conventions:
  # - y: vector or list of vectors, X_raw: matrix. Any of them is 0 when absent
  #   (and returned as a scalar 0 for y, a 1 x 1 matrix for X_raw).
  # - r_weights: vector of weights, or a scalar when there is no weight
  # - slope_flag_Q[q]: number of varying slopes of the q-th fixed-effect,
  #   negative when the fixed-effect itself is excluded
  # - slope_vars_list: all the variables with varying slopes, in the order of the
  #   fixed-effects (a list, or a vector/matrix when coming from demean)
  # fixef.algo: a demeaning_lsmr object

  fixest_require_withinr()

  if(!is.list(slope_vars_list)) slope_vars_list = as.data.frame(slope_vars_list)

  # in demean, X_raw can be a list
  if(is.list(X_raw)) X_raw = do.call(cbind, X_raw)
  is_y_list = is.list(y)
  if(is_y_list) y = do.call(cbind, y)
  n_X = if(length(X_raw) > 1) NCOL(X_raw) else 0
  n_y = if(length(y) > 1) NCOL(y) else 0

  n_slopes = abs(slope_flag_Q)
  slope_start = cumsum(n_slopes) - n_slopes
  design = lapply(seq_along(fe_id_list), function(q){
    withinr::Effect(fe_id_list[[q]], intercept = slope_flag_Q[q] >= 0,
                    slopes = slope_vars_list[slope_start[q] + seq_len(n_slopes[q])])
  })

  preconditioner = fixef.algo$preconditioner
  res = withinr::within_solve_batch(
    design, cbind(if(n_X > 0) X_raw, if(n_y > 0) y),
    weights = if(length(r_weights) > 1) r_weights,
    options = withinr::LsmrOptions(tol = diffMax, maxiter = iterMax,
                                   local_size = fixef.algo$local_size),
    preconditioner = if(!identical(preconditioner, "auto")) preconditioner,
    threads = if(nthreads > 1) nthreads
  )

  # fixest detects the absence of convergence with iterations >= fixef.iter
  iterations = as.integer(res$iterations)
  iterations[!res$converged] = iterMax

  demeaned = unname(res$demeaned)
  y_demean = 0
  if(is_y_list){
    y_demean = lapply(n_X + seq_len(n_y), function(i) demeaned[, i])
  } else if(n_y > 0){
    y_demean = demeaned[, n_X + 1]
  }

  list(X_demean = if(n_X > 0) demeaned[, seq_len(n_X), drop = FALSE] else matrix(0),
       y_demean = y_demean, iterations = iterations, means = 0)
}
