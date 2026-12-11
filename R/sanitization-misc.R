
# check labels for various arguments.
check.label = function(arg, choices, labels, argname, see) {

  if (!is.string(arg))
    stop("the ", argname, " must be a single character string.")

  if (arg %in% choices)
    return(invisible(NULL))

  # concatenate valid values, optionally with labels.
  if (missing(labels)) {

    choices = sQuote(choices)

  }#THEN
  else {

    labels = paste("(", labels[choices], ")", sep = "")
    choices = paste('"', choices, '"', sep = "")
    nl = length(labels)
    choices = paste(choices, labels, collapse = ", ")

  }#ELSE

  # mention the most relevant manual page.
  if (missing(see))
    see = character(0)
  else
    see = paste(" See ?", see, " for details.", sep = "")

  # build the error message.
  errmsg = paste("valid ", argname, "(s) are ", choices, ".", see, sep = "")

  # make sure the error message is not truncated if possible at all.
  errlen = unlist(options("warning.length"), use.names = FALSE)
  options("warning.length" = max(1000, min(8170, nchar(errmsg) + 20)))
  on.exit(options("warning.length" = errlen))

  stop(errmsg)

}#CHECK.LABEL

# warn about unused arguments and remove them.
check.unused.args = function(dots, used.args) {

  if (is(dots, "list")) {

    args = names(dots)

    # optional arguments can only be matched by name.
    if ((length(dots) > 0) &&
        (is.null(args) || any(is.na(args)) || any(args == "")))
      stop("optional arguments must be named.")
    if (anyDuplicated(args))
      stop("duplicated optional argument(s): ",
        sQuote(unique(args[duplicated(args)])), ".")

  }#THEN
  else {

    args = dots

  }#ELSE

  unused = args %notin% used.args

  if (any(unused))
    warning("unused argument(s): ", sQuote(args[unused]), ".")

  # remove unused args to avoid problems later on (like conflicts in partial
  # name matching).
  if (is(dots, "list"))
    dots = dots[intersect(args, used.args)]
  else
    dots = dots[used.args]

  return(dots)

}#CHECK.UNUSED.ARGS

# check that a list of optional arguments has unique, non-empty names.
check.args.list = function(args, argname) {

  if (!is.list(args))
    stop(argname, " must be a list of named arguments.")

  if (length(args) > 0) {

    labels = names(args)

    if (is.null(labels) || any(is.na(labels)) || any(labels == "") ||
        anyDuplicated(labels))
      stop(argname, " must be a list of named arguments.")

  }#THEN

  return(args)

}#CHECK.ARGS.LIST

# check whether a package is loaded.
check.and.load.package = function(pkg) {

  # silence all warnings while looking for suggested packages.
  warning.level  = as.numeric(options("warn"))
  options("warn" = -1)
  on.exit(options("warn" = warning.level))

  if (!requireNamespace(pkg))
    stop("this function requires the ", pkg, " package.")

}#CHECK.AND.LOAD.PACKAGE

# reverse lookup for optional arguments.
has.argument = function(label, arg, lookup) {

  arg %in% lookup[[label]]

}#HAS.ARGUMENT
