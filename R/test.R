
# conditional and unconditional independence tests (vectorized in x, scalar
# in y).
indep.test = function(x, y, sx, data, test, extra.args = list(), alpha = 1,
    learning = TRUE, debug = FALSE) {

  # drop the latent (fully-unobserved) variables from the conditioning set for
  # the built-in tests, they cannot be conditioned on.
  if (test %notin% available.omnibus.tests)
    sx = setdiff(sx, names(which(attr(data, "metadata")$latent.nodes)))

  .Call(call_indep_test,
        x = x,
        y = y,
        sx = sx,
        data = data,
        test = test,
        alpha = alpha,
        extra.args = extra.args,
        learning = learning,
        debug = debug)

}#INDEP.TEST

# test against all possible subsets of the conditioning set (scalar in both x
# and y).
allsubs.test = function(x, y, sx, fixed = character(0), data, test,
    extra.args = list(), alpha = 1, min = 0, max = length(sx), debug = FALSE) {

  # drop latent (fully-unobserved) variables from the conditioning candidates
  # and from the fixed conditioning set for built-in tests.
  if (test %notin% available.omnibus.tests) {

    latent = names(which(attr(data, "metadata")$latent.nodes))
    sx = setdiff(sx, latent)
    fixed = setdiff(fixed, latent)

  }#THEN

  .Call(call_allsubs_test,
        x = x,
        y = y,
        sx = c(fixed, sx),
        fixed = fixed,
        data = data,
        test = test,
        alpha = alpha,
        extra.args = extra.args,
        min = as.integer(min),
        max = as.integer(min(max, length(sx))),
        debug = debug)

}#ALLSUBS.TEST

# test each variable in turn given the rest as a conditioning set.
roundrobin.test = function(x, z, fixed, data, test, extra.args = list(),
    alpha = 1, debug = FALSE) {

  # drop latent (fully-unobserved) variables from the conditioning candidates
  # and from the fixed conditioning set for built-in tests.
  if (test %notin% available.omnibus.tests) {

    latent = names(which(attr(data, "metadata")$latent.nodes))
    z = setdiff(z, latent)
    fixed = setdiff(fixed, latent)

  }#THEN

  if (length(z) == 0)
    return(structure(numeric(0), names = character(0)))

  .Call(call_roundrobin_test,
        x = x,
        z = z,
        fixed = fixed,
        data = data,
        test = test,
        alpha = alpha,
        extra.args = extra.args,
        debug = debug)

}#ROUNDROBIN.TEST

