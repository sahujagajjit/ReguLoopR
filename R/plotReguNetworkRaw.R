# Raw network visualization entry point.
# Source plotReguNetwork.R first; this file intentionally contains no duplicate
# plotting engine and delegates to the shared geometry implementation.
if (!exists("plotReguNetworkRaw", mode = "function")) {
  stop("Source plotReguNetwork.R before plotReguNetworkRaw.R.", call. = FALSE)
}
