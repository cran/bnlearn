
# compute a single conditional independence test and assemble an "htest" object.
ci.test.backend = function(data, test, extra.args, formula) {

  nodes = names(data)

  # check the test label and its optional arguments.
  test = check.test(test, data = data)
  extra.args = check.test.args(test = test, extra.args = extra.args, data = data)

  # create the htest object.
  htest = indep.test(x = nodes[1], y = nodes[2], sx = nodes[-(1:2)],
            data = data, test = test, extra.args = extra.args, alpha = 1,
            learning = FALSE)
  htest$method = test.labels[test]
  htest$data.name = formula

  return(htest)

}#CI.TEST.BACKEND
