#----------------------------------------------#
# Author: fixest contributors
# Purpose: Compare MAP vs within demeaner by
#          printing etable() and timings
#----------------------------------------------#

parse_args = function(args){
  out = list(
    seed = 1L,
    pow = 6L
  )

  for(a in args){
    if(grepl("^--seed=", a)){
      out$seed = as.integer(sub("^--seed=", "", a))
      next
    }
    if(grepl("^--pow=", a)){
      out$pow = as.integer(sub("^--pow=", "", a))
      next
    }
    stop("Unknown argument: ", a)
  }

  if(!is.finite(out$seed)){
    stop("--seed must be finite.")
  }
  if(!is.finite(out$pow) || !(out$pow %in% 4:7)){
    stop("--pow must be an integer in 4:7.")
  }

  out
}

load_fixest = function(){
  if(requireNamespace("pkgload", quietly = TRUE) &&
     file.exists("DESCRIPTION") && dir.exists("R")){
    pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
  } else {
    library(fixest)
  }
}

make_data_benchmark_simple = function(seed, pow){
  # Adapted from _BENCHMARK/Data generation.R ("SIMULATION"): three fixed-effects
  # drawn independently, same variable names as the difficult data
  set.seed(seed)
  n = 10^pow

  id_indiv = sample.int(n / 20, n, replace = TRUE)
  id_firm = sample.int(floor(sqrt(n)), n, replace = TRUE)
  id_year = sample.int(floor(n^0.33), n, replace = TRUE)

  x1 = rnorm(n)
  x2 = x1^2
  mu = x1 + 0.05 * x2 + rnorm(n / 20)[id_indiv] + rnorm(floor(sqrt(n)))[id_firm] +
    rnorm(floor(n^0.33))[id_year]
  # negative binomial with theta = 0.5, as MASS::rnegbin
  y = log(rpois(n, exp(mu) * rgamma(n, 0.5) / 0.5) + 1)
  w = 0.5 + runif(n)

  data.frame(
    y = y,
    x1 = x1,
    x2 = x2,
    id_indiv = id_indiv,
    id_firm = id_firm,
    id_year = id_year,
    w = w
  )
}

make_data_benchmark_difficult = function(seed, pow){
  # Adapted from _BENCHMARK/Data generation.R ("Difficult Data")
  set.seed(seed)
  n = 10^pow
  nb_indiv = n / 20
  nb_firm = round(n / 160)
  nb_year = round(n^0.3)

  id_indiv = sample.int(nb_indiv, n, replace = TRUE)
  id_firm = pmin(sample(0:20, n, TRUE) + pmax(1, id_indiv %/% 8 - 10), nb_firm)
  id_year = sample.int(nb_year, n, replace = TRUE)

  x1 = 5 * cos(id_indiv) + 5 * sin(id_firm) + 5 * sin(id_year) + runif(n)
  x2 = cos(id_indiv) + sin(id_firm) + sin(id_year) + rnorm(n)
  y = 3 * x1 + 5 * x2 + cos(id_indiv) + cos(id_firm)^2 + sin(id_year) + rnorm(n)
  w = 0.5 + runif(n)

  data.frame(
    y = y,
    x1 = x1,
    x2 = x2,
    id_indiv = id_indiv,
    id_firm = id_firm,
    id_year = id_year,
    w = w
  )
}

elapsed_seconds = function(expr){
  t0 = proc.time()
  val = force(expr)
  t1 = proc.time()
  list(value = val, elapsed = as.numeric((t1 - t0)[["elapsed"]]))
}

run_pair = function(dgp, label, fml, data, weights = NULL){
  args = list(fml = fml, data = data, demeaner = MapDemeaner())
  if(!is.null(weights)){
    args$weights = weights
  }
  map_run = elapsed_seconds(do.call(feols, args))

  args$demeaner = LsmrDemeaner(preconditioner = "additive")
  within_run = elapsed_seconds(do.call(feols, args))

  cat("\n==============================\n")
  cat("Data: ", dgp, ", model: ", label, "\n", sep = "")
  cat("==============================\n")
  print(etable(map_run$value, within_run$value,
               headers = c("MAP", "within"), digits = 6))

  data.frame(
    dgp = dgp,
    model = label,
    backend = c("MAP", "within"),
    elapsed_seconds = c(map_run$elapsed, within_run$elapsed),
    stringsAsFactors = FALSE
  )
}

main = function(){
  cfg = parse_args(commandArgs(trailingOnly = TRUE))

  if(!requireNamespace("withinr", quietly = TRUE)){
    stop("The package 'withinr' is required. Install it first.")
  }

  load_fixest()
  setFixest_notes(FALSE)

  all_dgps = list(simple = make_data_benchmark_simple,
                  difficult = make_data_benchmark_difficult)

  all_models = list(
    feols_1fe_weighted   = list(fml = y ~ x1 + x2 | id_indiv, weights = ~w),
    feols_2fe_weighted   = list(fml = y ~ x1 + x2 | id_indiv + id_firm, weights = ~w),
    feols_3fe_weighted   = list(fml = y ~ x1 + x2 | id_indiv + id_firm + id_year, weights = ~w),
    feols_3fe_unweighted = list(fml = y ~ x1 + x2 | id_indiv + id_firm + id_year),
    # varying slopes
    feols_2fe_1slope     = list(fml = y ~ x1 | id_indiv + id_firm[x2]),
    feols_3fe_2slopes    = list(fml = y ~ x1 | id_indiv + id_firm[x2] + id_year[x2])
  )

  cat("seed=", cfg$seed, ", n=10^", cfg$pow, "\n", sep = "")

  timings = list()
  for(dgp in names(all_dgps)){
    dat = all_dgps[[dgp]](cfg$seed, cfg$pow)

    # warm-up: the first estimations of a session carry one-off costs
    for(demeaner in list(MapDemeaner(), LsmrDemeaner())){
      feols(y ~ x1 | id_indiv + id_firm, dat[1:10000, ], demeaner = demeaner)
    }

    for(model in names(all_models)){
      timings[[length(timings) + 1]] = run_pair(dgp, model, all_models[[model]]$fml, dat,
                                                 all_models[[model]]$weights)
    }
  }

  timing_df = do.call(rbind, timings)
  rownames(timing_df) = NULL

  cat("\n==============================\n")
  cat("Timings (seconds)\n")
  cat("==============================\n")
  print(timing_df, row.names = FALSE, digits = 6)
}

main()
