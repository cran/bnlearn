
# nonparametric bootstrap for structure learning.
bootstrap.backend = function(data, statistic, R, m, algorithm,
    algorithm.args = list(), statistic.args = list(), cluster = NULL,
    shuffle = TRUE, debug = FALSE) {

  # individual bootstrap estimate after structure learning.
  bootstrap.replicate = function(r, data, m, algorithm, algorithm.args,
      statistic, statistic.args, shuffle, debug) {

    if (debug) {

      cat("----------------------------------------------------------------\n")
      cat("* bootstrap replicate", r, ".\n")

    }#THEN

    # generate the r-th bootstrap sample by resampling with replacement.
    resampling = sample(nrow(data), m, replace = TRUE)
    # shuffle the variables in the data as well.
    if (shuffle)
      shuffling = sample(ncol(data), ncol(data))
    else
      shuffling = TRUE

    # user-provided lists of manipulated observations for the mbde score must
    # be remapped to match the bootstrap sample.
    if (!is.null(algorithm.args$score) && (algorithm.args$score == "mbde") &&
          !is.null(algorithm.args$exp)) {

      algorithm.args$exp = lapply(algorithm.args$exp,
                             function(x) which(resampling %in% x))

    }#THEN

    # generate the bootstrap sample.
    replicate = data[resampling, shuffling, drop = FALSE]

    if (debug)
      cat("* learning bayesian network structure.\n")

    # learn the network structure from the bootstrap sample.
    bn = do.call(algorithm, c(list(x = replicate), algorithm.args))

    if (debug) {

      print(bn)
      cat("* computing user-defined statistic.\n")

    }#THEN

    # apply the user-defined function to the newly-learned bayesian network.
    estimate = do.call(statistic, c(list(bn), statistic.args))

    if (debug) {

      cat("  > the function returned:\n")
      print(estimate)

    }#THEN

    return(estimate)

  }#BOOTSTRAP.REPLICATE

  if (!is.null(cluster)) {

    estimates = parallel::parLapplyLB(cluster, seq(R), bootstrap.replicate,
                  data = data, m = m, algorithm = algorithm,
                  algorithm.args = algorithm.args, statistic = statistic,
                  statistic.args = statistic.args, shuffle = shuffle,
                  debug = debug)

  }#THEN
  else {

    estimates = lapply(seq(R), bootstrap.replicate, data = data, m = m,
                  algorithm = algorithm, algorithm.args = algorithm.args,
                  statistic = statistic, statistic.args = statistic.args,
                  shuffle = shuffle, debug = debug)

  }#ELSE

  return(estimates)

}#BOOTSTRAP.BACKEND

