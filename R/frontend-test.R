
# perform a single conditional independence test.
ci.test = function(x, y, z, data, test, ...) {

  if (missing(x))
    stop("one or both of the variables to test are missing.")

  # normalize the arguments into a data set with the tested variables in the
  # first two columns and the conditioning variables in the following ones.
  if (is.string(x)) {

    args = check.ci.test.character(x = x, y = y, z = z, data = data)

  }#THEN
  else if (is.data.frame(x)) {

    if (!missing(y) || !missing(z))
      warning("'y' and 'z' will be ignored.")
    if (!missing(data))
      warning("'data' will be ignored.")
    if (ncol(x) < 2)
      stop("'x' must have at least two columns.")

    nodes = names(x)
    args = check.ci.test.character(x = nodes[1], y = nodes[2],
             z = nodes[-(1:2)], data = x)

  }#THEN
  else if (is.vector(x)) {

    if (!missing(data))
      warning("'data' will be ignored.")

    args = check.ci.test.vector(x = x, y = y, z = z,
             xlab = deparse(substitute(x)), ylab = deparse(substitute(y)),
             zlab = deparse(substitute(z)))

  }#THEN
  else {

    stop("x must be either a factor object, a numeric vector, a character string or a data frame.")

  }#ELSE

  return(ci.test.backend(data = args$data, test = test,
           extra.args = list(...), formula = args$formula))

}#CI.TEST

# reset the global test counter.
reset.test.counter = function() {

  invisible(.Call(call_reset_test_counter))

}#RESET.TEST.COUNTER

# increment the global test counter.
increment.test.counter = function(i = 1) {

  if (!is.real.number(i))
    stop("the increment must be a single real number.")

  invisible(.Call(call_increment_test_counter, i))

}#INCREMENT.TEST.COUNTER

# return the global test counter.
test.counter = function() {

  return(.Call(call_get_test_counter))

}#TEST.COUNTER
