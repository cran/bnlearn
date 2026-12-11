
# check the bn against the data it's used with.
check.bn.vs.data = function(bn, data, reorder = FALSE) {

  # the number of variables must be the same.
  if (length(names(bn$nodes)) != ncol(data))
    stop("the network and the data have different numbers of variables.")
  # the variables must be the same.
  if (length(setdiff(names(bn$nodes), names(data))) != 0)
    stop("the variables in the data and in the network do not match.")

  # reorder the columns in the data to match the nodes in the network.
  if (reorder)
    data = reorder.data.and.metadata(data, bn)

  return(data)

}#CHECK.BN.VS.DATA

# check bn.fit metadata against the data it's used with.
check.fit.vs.data = function(fitted, data, subset, reorder = FALSE) {

  fitted.names = names(fitted)
  # check which type of data we are dealing with.
  dtype = data.type(data)

  if (missing(subset)) {

    # the number of variables must be the same.
    if (length(fitted.names) != ncol(data))
      stop("the network and the data have different numbers of variables.")
    # the variables must be the same.
    if (length(setdiff(fitted.names , names(data))) != 0)
      stop("the variables in the data and in the network do not match.")

    subset = fitted.names

  }#THEN
  else {

    # the number of variables must not exceed that of the network.
    if (length(subset) > length(fitted.names))
      stop("the data have more variables than the network.")
    # all the variables in the subset must be present in the data.
    absent = (subset %notin% names(data))
    if (any(absent))
      stop("required variables '", paste(subset[absent], collapse = " "),
           "' are not present in the data.")
    # all the variables in the subset must also be present in the network.
    absent = (subset %notin% fitted.names)
    if (any(absent))
      stop("required variables '", paste(subset[absent], collapse = " "),
           "' are not present in the network.")

  }#ELSE

  .Call(call_fitted_vs_data,
        fitted = fitted,
        data = data,
        subset = subset)

  # reorder the columns in the data to match the nodes in the network.
  if (reorder)
    data = reorder.data.and.metadata(data, fitted)

  return(data)

}#CHECK.FIT.VS.DATA

# reorder the columns in the data while keeping the metadata in sync.
reorder.data.and.metadata = function(data, network) {

  # get the order of the variables in the network.
  if (is(network, "bn"))
    nodes = names(network$nodes)
  else if (is(network, "bn.fit"))
    nodes = names(network)

  # extract and reorder the metadata before they are dropped by subsetting.
  metadata = attr(data, "metadata")
  metadata$complete.nodes = metadata$complete.nodes[nodes]
  metadata$latent.nodes = metadata$latent.nodes[nodes]

  # reorder the columns and reattach the metadata.
  data = data[, nodes, drop = FALSE]
  attr(data, "metadata") = metadata

  return(data)

}#REORDER.DATA.AND.METADATA

