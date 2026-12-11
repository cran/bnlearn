
# compute the mean vector and the lower-triangular Cholesky factor of the
# covariance matrix of a Gaussian BN, in topological order.
gbn2cholesky.backend = function(fitted) {

  sorted = topological.ordering(fitted)
  nnodes = length(sorted)
  mu = structure(rep(0, nnodes), names = names(fitted))
  C = matrix(0, nrow = nnodes, ncol = nnodes, dimnames = list(sorted, sorted))

  for (node in sorted) {

    pars = fitted[[node]]$parents
    coefs = fitted[[node]]$coefficients
    stderr = fitted[[node]]$sd

    mu[node] = sum(c(1, mu[pars]) * coefs[c("(Intercept)", pars)])
    C[node, node] = stderr
    C[node, ] = C[node, ] + t(coefs[pars]) %*% C[pars, ]

  }#FOR

  return(list(mu = mu, chol = C))

}#GBN2CHOLESKY.BACKEND

# transform the local distributions in a Gaussian BN into the multivariate
# normal that is the global distribution.
gbn2mvnorm.backend = function(fitted) {

  names = names(fitted)
  mvn = gbn2cholesky.backend(fitted)
  sigma = (mvn$chol %*% t(mvn$chol))[names, names, drop = FALSE]

  return(list(mu = mvn$mu, sigma = sigma))

}#GBN2MVNORM.BACKEND

# factorize a multivariate normal distribution into the local distributions
# that make up a Gaussian BN.
mvnorm2gbn.backend = function(dag, mu, sigma) {

  nodes = names(dag$nodes)
  params = structure(vector(length(nodes), mode = "list"), names = nodes)

  for (node in nodes) {

    pars = dag$nodes[[node]]$parents

    if (length(pars) == 0) {

      coefs = numeric(0)
      variance = sigma[node, node]

    }#THEN
    else {

      # regress the node on its parents, which may be collinear.
      coefs = as.numeric(pseudoinverse(sigma[pars, pars, drop = FALSE]) %*%
                sigma[pars, node])
      variance = sigma[node, node] - sum(sigma[node, pars] * coefs)

    }#ELSE

    intercept = mu[node] - sum(mu[pars] * coefs)
    coefs = structure(c(intercept, coefs), names = c("(Intercept)", pars))
    # floating point errors may make a zero residual variance negative.
    params[[node]] = list(coef = coefs, sd = sqrt(max(variance, 0)))

  }#FOR

  # construct the Gaussian BN.
  fitted = custom.fit.backend(x = dag, dist = params, ordinal = character(0),
             debug = FALSE)

  return(fitted)

}#MVNORM2GBN.BACKEND

# compute the pseudoinverse of a symmetric, positive semidefinite matrix.
pseudoinverse = function(sigma) {

  decomp = svd(sigma)
  positive = decomp$d > max(.Machine$double.eps * decomp$d[1L], 0)

  if (!any(positive))
    return(matrix(0, nrow = nrow(sigma), ncol = ncol(sigma)))

  ginv = decomp$v[, positive, drop = FALSE] %*%
           ((1 / decomp$d[positive]) * t(decomp$u[, positive, drop = FALSE]))

  return(ginv)

}#PSEUDOINVERSE

# compute a conditional multivariate distribution from the joint.
conditional.mvnorm = function(mu, sigma, to, from, value) {

  # use a pseudoinverse, computed in the same way as in the C implementation.
  ginv = pseudoinverse(sigma[from, from, drop = FALSE])

  mu[to] + sigma[to, from, drop = FALSE] %*%
    ginv %*% as.numeric(value - mu[from])

}#CONDITIONAL.MVNORM

