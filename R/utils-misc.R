# always use plain double quotes.
sQuote = function(x) {

  paste(paste0('"', x, '"'), collapse = ", ")

}#SQUOTE

# match any of the classes against the class attribute; unlike inherits(), it
# does not load the packages that define S4 classes.
is = function(x, class) any(class(x) %in% class)

# get all the subsets of a given size.
subsets = function(elems, size) {

  # allow empty subsets (i.e. subsets of empty sets).
  if ((length(elems) == 0) || (size == 0))
    return(matrix(character(0), nrow = 0, ncol = 0))

  .Call(call_subsets,
        elems = elems,
        size = as.integer(size))

}#SUBSETS

# return the array whose size is smaller.
smaller = function(a, b) {

  if (length(a) < length(b))
    return(a)
  else
    return(b)

}#SMALLER

# count the true elements in a logical vector (NAs propagate).
how.many = sum

# build an array containing the configurations of the variables.
configurations = function(data, factor = TRUE, all = TRUE) {

  .Call(call_configurations,
        data = data,
        factor = factor,
        all = all)

}#CONFIGURATIONS

# negated inclusion operator, in base R from 4.6.0.
if (!exists("%notin%", envir = baseenv()))
  `%notin%` = function(x, table) match(x, table, nomatch = 0L) == 0L

# remove extraneous attributes.
noattr = function(x, ok) {

  if (missing(ok)) {

    if (!is.null(attr(x, "dim")))
      ok = c("dim", "dimnames")
    else if (is.factor(x))
      ok = c("class", "levels")
    else
      ok = character(0)

  }#THEN

  x.attr = attributes(x)
  attributes(x) = x.attr[names(x.attr) %in% ok]

  return(x)

}#NOATTR

# remove the names from the dimensions of a CPT, and the dimension name from
# marginal tables; setting the dimensions drops the dimnames, so restore them.
cptattr = function(cpt) {

  dnn = dimnames(cpt)
  # marginal tables have no dimension names (and a single dimension).
  if (length(dim(cpt)) == 1)
    dnn = unname(dnn)

  dim(cpt) = unname(dim(cpt))
  dimnames(cpt) = dnn

  return(cpt)

}#CPTATTR

# conditional standard deviation.
cgsd = function(x, configs = NULL, p = 1L) {

  .Call(call_cgsd,
        x = x,
        strata = configs,
        nparams = p)

}#CGSD

# wrapper around coefficients() to avoid dispatch.
.coefficients = function(x) {

  if (is(x, "penfit")) {

    # discard zero coefficients from LASSO models.
    if ((x@lambda2 == 0) &&(x@lambda1 > 0))
      c(x@unpenalized, x@penalized[x@penalized != 0])
    else
      c(x@unpenalized, x@penalized)

  }#THEN
  else {

    coefficients(x)

  }#ELSE

}#.COEFFICIENTS

# wrapper around residuals() to avoid dispatch.
.residuals = function(x) {

  if (is(x, "penfit"))
    x@residuals
  else
    residuals(x)

}#.RESIDUALS

# wrapper around fitted() to avoid dispatch.
.fitted = function(x) {

  if (is(x, "penfit"))
    x@fitted
  else
    fitted(x)

}#.FITTED

# standard deviation of the residuals, computed as in the rest of bnlearn.
.sigma = function(x) {

  resid = .residuals(x)

  return(cgsd(resid[!is.na(resid)], p = length(.coefficients(x))))

}#.SIGMA

# subset an n-dimensional matrix in a programmatic way.
ndsubset = function(x, indices) {

  if (length(dim(x)) > 1) {

    index = as.list(structure(rep(TRUE, length(dim(x))), names = names(dimnames(x))))
    index[names(indices)] = indices

  }#THEN
  else {

    index = indices

  }#ELSE

  do.call(`[`, c(list(x), index))

}#NDSUBSET

# make sure rounded probabilities sum up to one (largest remainder method).
lrm.round = function(prob, digits = 3) {

  # scale the probabilities so that the last significant digit is at 10^0.
  scaled = prob * 10^digits
  # separate integer and fractional parts, and the lost probability mass
  integer.part = floor(scaled)
  fractional.part = scaled - integer.part
  # if the resulting number are round, the probabilities are already rounded.
  if (isTRUE(all.equal(scaled, integer.part)))
    return(prob)
  # compute the lost probability mass, and where to add it back.
  lost.prob = sum(scaled) - sum(integer.part)
  add.back = order(fractional.part, decreasing = TRUE)[1:lost.prob]
  # add it back.
  integer.part[add.back] = integer.part[add.back] + 1

  # rescale back before returning.
  return(integer.part / 10^digits)

}#LRM.ROUND

# add some tolerance when computing differences, as we do in the C code.
robust.score.difference = function(new, old) {

  # if both scores are -Inf, the new score is not any better than the old one
  # and the difference should be negative (instead of NaN).
  if ((new == -Inf) && (old == -Inf))
    return(-Inf)

  # if the old score is -Inf and the new one is finite, the new one is better
  # and the difference should be positive.
  if ((new != -Inf) && (old == -Inf))
    return(abs(new))

  if (abs(new - old) < sqrt(.Machine$double.eps))
    return(0)
  else
    return(new - old)

}#ROBUST.SCORE.DIFFERENCE

# centre and standardize a vector, even when all elements are equal.
.scale = function(x) {

  centered = x - mean(x)
  sd = cgsd(centered)

  if (sd == 0)
    return(centered)
  else
    return(centered / sd)

}#.SCALE
