fixest_demean = function(y, X_raw, r_weights, iterMax, diffMax, r_nb_id_Q,
                         fe_id_list, table_id_I, slope_flag_Q, slope_vars_list,
                         r_init, nthreads, fixef.algo){
  # Same arguments and same return value as cpp_demean
  # fixef.algo: the settings of the demeaning algorithm

  cpp_demean(y, X_raw, r_weights, iterMax, diffMax, r_nb_id_Q,
             fe_id_list, table_id_I, slope_flag_Q, slope_vars_list,
             r_init, nthreads,
             algo_extraProj = fixef.algo$extraProj,
             algo_iter_warmup = fixef.algo$iter_warmup,
             algo_iter_projAfterAcc = fixef.algo$iter_projAfterAcc,
             algo_iter_grandAcc = fixef.algo$iter_grandAcc)
}
