#' apLCMS2: feature tables from raw LC-MS metabolomics data
#'
#' The package turns raw LC-MS files (mzXML, mzML, mzData or netCDF) into one table with the intensity
#' of every feature in every file. It gives the same results as apLCMS 6.6.9 by Tianwei Yu, is faster,
#' and needs fewer other packages.
#'
#' @section Which function to use:
#' \itemize{
#'   \item \code{\link{cdf.to.ftr}}: the standard untargeted workflow. Start here.
#'   \item \code{\link{semi.sup}}: also uses a table of known features.
#'   \item \code{\link{semi.sup.learn}}: known features, with peaks selected by machine learning.
#'   \item \code{\link{two.step.hybrid}}: studies that were measured in several batches.
#'   \item \code{\link{target.search}}: searches only for the features in a given table.
#' }
#'
#' @section Steps of the standard workflow and where the code is:
#' \enumerate{
#'   \item Read a raw file: \code{\link{load.lcms}}.
#'   \item Group the signals by m/z and remove noise: \code{\link{proc.cdf}}, with adaptive.bin and cont.index.
#'   \item Find the peaks in every group: \code{\link{prof.to.features}}.
#'   \item Correct the retention times across files: \code{\link{adjust.time}}.
#'   \item Align the peaks of all files into one table: \code{\link{feature.align}}.
#'   \item Search the raw files again for peaks that were missed: \code{\link{recover.weaker}}.
#' }
#' Code shared by the workflows is in utils_workflow.R (saved results, known features) and
#' utils_parallel.R (several processor cores).
#'
#' @references
#' Yu T, Park Y, Johnson JM, Jones DP (2009). apLCMS: adaptive processing of high-resolution LC/MS data.
#' Bioinformatics 25(15):1930-36.
#'
#' Yu T, Peng H (2010). BMC Bioinformatics 11:559.
#'
#' Yu T, Park Y, Li S, Jones DP (2013). J. Proteome Res. 12(3):1419-27.
#'
#' @importFrom graphics abline boxplot hist lines par points text
#' @importFrom grDevices topo.colors
#' @importFrom methods new
#' @importFrom mzR close header openMSfile peaks
#' @importFrom splines interpSpline
#' @importFrom stats approx binomial density dexp dist dnorm glm ksmooth lm median na.omit predict quantile runif sd weighted.mean
#' @importFrom utils read.table write.table
#' @keywords internal
"_PACKAGE"
