#' Convert a number of cdf files in the same directory to a feature table
#'
#' This is a wrapper function, which calls four other functions to convert a number of cdf files to a feature table. All cdf files to be processed must be in a single folder.
#'
#' @param folder The folder where all CDF files to be processed are located. For example "C:/CDF/this_experiment"
#' @param file.pattern The pattern in the names of the files to be processed. The default is ".cdf". Other formats supported by mzR package can also be used, e.g. "mzML" etc.
#' @param n.nodes The number of raw files that are processed at the same time. Each one uses a processor core and memory.
#' @param min.exp If a feature is to be included in the final feature table, it must be present in at least this number of spectra.
#' @param min.pres This is a parameter of thr run filter, to be passed to the function proc.cdf(). Please see the help for proc.cdf() for details.
#' @param min.run This is a parameter of thr run filter, to be passed to the function proc.cdf(). Please see the help for proc.cdf() for details.
#' @param mz.tol The user can provide the m/z tolerance level for peak identification. This value is expressed as the percentage of the m/z value. This value, multiplied by the m/z value, becomes the cutoff level. Please see the help for proc.cdf() for details.
#' @param baseline.correct.noise.percentile The perenctile of signal strength of those EIC that don't pass the run filter, to be used as the baseline threshold of signal strength. This parameter is passed to proc.cdf()
#' @param shape.model The mathematical model for the shape of a peak. There are two choices - bi-Gaussian and Gaussian. When the peaks are asymmetric, the bi-Gaussian is better. The default is bi-Gaussian.
#' @param BIC.factor the factor that is multiplied on the number of parameters to modify the BIC criterion. If larger than 1, models with more peaks are penalized more.
#' @param baseline.correct This is a parameter in peak detection. After grouping the observations, the highest observation in each group is found. If the highest is lower than this value, the entire group will be deleted. The default value is NA, which allows the program to search for the cutoff level. Please see the help for proc.cdf() for details.
#' @param peak.estim.method the bi-Gaussian peak parameter estimation method, to be passed to subroutine prof.to.features. Two possible values: moment and EM.
#' @param min.bw The minimum bandwidth in the smoother in prof.to.features(). Please see the help file for prof.to.features() for details.
#' @param max.bw The maximum bandwidth in the smoother in prof.to.features(). Please see the help file for prof.to.features() for details.
#' @param sd.cut A parameter for the prof.to.features() function. A vector of two. Features with standard deviation outside the range defined by the two numbers are eliminated.
#' @param sigma.ratio.lim A parameter for the prof.to.features() function. A vector of two. It enforces the belief of the range of the ratio between the left-standard deviation and the righ-standard deviation of the bi-Gaussian fuction used to fit the data. Note: as in the original apLCMS, this function does not hand the value to prof.to.features(), whose default c(0.1, 10) always applies.
#' @param component.eliminate In fitting mixture of bi-Gaussian (or Gaussian) model of an EIC, when a component accounts for a proportion of intensities less than this value, the component will be ignored.
#' @param moment.power The power parameter for data transformation when fitting the bi-Gaussian or Gaussian mixture model in an EIC.
#' @param subs If not all the CDF files in the folder are to be processed, the user can define a subset using this parameter. For example, subs=15:30, or subs=c(2,4,6,8)
#' @param align.chr.tol The user can provide the elution time tolerance level to override the program's selection. This value is in the same unit as the elution time, normaly seconds. Please see the help for match.time() for details.
#' @param align.mz.tol The user can provide the m/z tolerance level for peak alignment to override the program's selection. This value is expressed as the percentage of the m/z value. This value, multiplied by the m/z value, becomes the cutoff level.Please see the help for feature.align() for details.
#' @param max.align.mz.diff As the m/z tolerance in alignment is expressed in relative terms (ppm), it may not be suitable when the m/z range is wide. This parameter limits the tolerance in absolute terms. It mostly influences feature matching in higher m/z range.
#' @param pre.process Logical. If true, the program will not perform time correction and alignment. It will only generate peak tables for each spectra and save the files. It allows manually dividing the task to multiple machines.
#' @param recover.mz.range A parameter of the recover.weaker() function. The m/z around the feature m/z to search for observations. The default value is NA, in which case 1.5 times the m/z tolerance in the aligned object will be used.
#' @param recover.chr.range A parameter of the recover.weaker() function. The retention time around the feature retention time to search for observations. The default value is NA, in which case 0.5 times the retention time tolerance in the aligned object will be used.
#' @param use.observed.range A parameter of the recover.weaker() function. If the value is TRUE, the actual range of the observed locations of the feature in all the spectra will be used.
#' @param recover.min.count The minimum time point count for a series of point in the EIC for it to be considered a true feature.
#' @param intensity.weighted Whether to weight the local density by signal intensities in the initial peak detection.
#'
#' @details The wrapper function calls five other functions to perform the feature table generation. Every spectrum (cdf file) first goes through proc.cdf() and prof.to.feature() to generate a spectrum-level peak table. The eluction time correction is done by match.time(). Then the peaks are aligned across spectra by feature.align(). For features deteced in a portion of the spectra, weaker signals in other spectra are recovered by recover.weaker().
#' From version 4, the parameter mz.tol can no longer be NA. This is to allow the program better process data other than FTLCMS. It is recommended that the user use the machine's claimed accuracy. For FTMS, 1e-5 is recommended.
#'
#' @return A list is returned.
#'   \item{features}{ A list object, each component of which being the peak table from a single spectrum.}
#'   \item{features2}{A list object, each component of which being the peak table from a single spectrum, after elution time correction.}
#'   \item{aligned.ftrs}{ Feature table BEFORE weak signal recovery.}
#'   \item{final.ftrs}{Feature table after weak signal recovery. This is the end product of the function.}
#'   \item{pk.times}{ Table of feature elution time BEFORE weak signal recovery.}
#'   \item{final.times}{Table of feature elution time after weak signal recovery.}
#'   \item{mz.tol}{The input mz.tol value by the user.}
#'   \item{align.mz.tol}{The m/z tolerance level in the alignment across spectra, either input from the user or automatically selected when the user input is NA.}
#'   \item{align.chr.tol}{The retention time tolerance level in the alignment across spectra, either input from the user or automatically selected when the user input is NA.}
#'
#' @author Tianwei Yu
#'
#' @seealso proc.cdf, prof.to.feature, adjust.time, feature.align, recover.weaker
#'
#' @export cdf.to.ftr
cdf.to.ftr <- function(folder, file.pattern = ".mzXML", n.nodes = 4, min.exp = 2, min.pres = 0.5, min.run = 12, mz.tol = 1e-5, baseline.correct.noise.percentile = 0.05, shape.model = "bi-Gaussian", BIC.factor = 2, baseline.correct = 0, peak.estim.method = "moment", min.bw = NA, max.bw = NA, sd.cut = c(0.01, 500), sigma.ratio.lim = c(0.01, 100), component.eliminate = 0.01, moment.power = 1, subs = NULL, align.mz.tol = NA, align.chr.tol = NA, max.align.mz.diff = 0.01, pre.process = FALSE, recover.mz.range = NA, recover.chr.range = NA, use.observed.range = TRUE, recover.min.count = 3, intensity.weighted = FALSE) {
    # 1. Find the raw files. Results are saved in the same folder, so that an interrupted run continues.
    # The settings and everything that is printed are saved there too.
    settings <- as.list(environment())
    setwd(folder)
    save_settings(settings, "cdf.to.ftr.settings.txt")
    log.file <- file(paste0("cdf.to.ftr.runlog_", format(Sys.time(), "%Y%m%d-%H%M%S"), ".txt"), open = "wt")
    n.sinks <- sink.number()
    sink(log.file, split = TRUE)
    sink(log.file, type = "message")
    on.exit({
        sink(type = "message")
        while (sink.number() > n.sinks) sink()
        close(log.file)
    })
    files <- list_raw_files(file.pattern, subs)
    dir.create("error_files", showWarnings = FALSE)

    # 2. The names of the saved files contain the settings, so different settings never share results
    suf.prof <- paste(min.pres, min.run, mz.tol, baseline.correct, sep = "_")
    suf <- paste(suf.prof, shape.model, sd.cut[1], sd.cut[2], component.eliminate, moment.power, sep = "_")
    if (shape.model == "bi-Gaussian") suf <- paste(suf, sigma.ratio.lim[1], sigma.ratio.lim[2], sep = "_")

    # 3. Detect the peaks of each file that has no saved peak table yet
    message("***************************** profile data --> feature lists *****************************")
    feature.files <- cache_name(files, suf, min.bw, max.bw, ".feature")
    profile.files <- cache_name(files, suf.prof, ".profile")
    to.do <- which(!(feature.files %in% dir()))
    detect_features(files[to.do], profile.files[to.do], feature.files[to.do], n.nodes = n.nodes,
        make.profile = function(i) {
            proc.cdf(files[to.do[i]], min.pres = min.pres, min.run = min.run, tol = mz.tol, baseline.correct = baseline.correct, baseline.correct.noise.percentile = baseline.correct.noise.percentile, do.plot = FALSE, intensity.weighted = intensity.weighted)
        },
        make.features = function(this.prof) {
            # sigma.ratio.lim is not handed over, as in the original package: its default c(0.1, 10) applies
            prof.to.features(this.prof, min.bw = min.bw, max.bw = max.bw, sd.cut = sd.cut, shape.model = shape.model, estim.method = peak.estim.method, do.plot = FALSE, component.eliminate = component.eliminate, power = moment.power, BIC.factor = BIC.factor)
        })

    # 4. Load the peak tables. Files that could not be processed were moved away and are left out.
    kept <- files %in% dir()
    files <- files[kept]
    features <- lapply(feature.files[kept], load_object, "this.feature")
    if (pre.process) return(invisible(NULL))

    # 5. Correct the retention times across files
    message("****************************** time correction ***************************************")
    suf <- paste(suf, align.mz.tol, align.chr.tol, subs[1], subs[length(subs)], sep = "_")
    f2 <- load_or_compute(paste("time_correct_done_", suf, ".bin", sep = ""), "f2",
        adjust.time(features, mz.tol = align.mz.tol, chr.tol = align.chr.tol, find.tol.max.d = 10 * mz.tol, max.align.mz.diff = max.align.mz.diff, n.nodes = n.nodes))

    # 6. Align the peaks of all files into one feature table
    message("****************************  aligning features **************************************")
    suf <- paste(suf, min.exp, sep = "_")
    aligned <- load_or_compute(paste("aligned_done_", suf, ".bin", sep = ""), "aligned",
        feature.align(f2, min.exp = min.exp, mz.tol = align.mz.tol, chr.tol = align.chr.tol, find.tol.max.d = 10 * mz.tol, max.align.mz.diff = max.align.mz.diff, n.nodes = n.nodes))

    # 7. Search the raw data of each file for features that were missed in that file
    message("**************************** recovering weaker signals *******************************")
    suf <- paste(suf, recover.mz.range, recover.chr.range, use.observed.range, sep = "_")
    recover.files <- cache_name(files, suf, ".recover")
    recovered <- recover_files(files, recover.files, aligned$aligned.ftrs, aligned$pk.times, features, f2, n.nodes,
        align.mz.tol = aligned$mz.tol, align.chr.tol = aligned$chr.tol, mz.range = recover.mz.range, chr.range = recover.chr.range, use.observed.range = use.observed.range, orig.tol = mz.tol, min.bw = min.bw, max.bw = max.bw, bandwidth = .5, recover.min.count = recover.min.count)

    # 8. Put the recovered intensities and retention times into the feature table
    final.ftrs <- aligned$aligned.ftrs
    final.times <- aligned$pk.times
    for (i in seq_along(files)) {
        final.ftrs[, i + 4] <- recovered[[i]]$this.ftrs
        final.times[, i + 4] <- recovered[[i]]$this.times
    }

    # 9. Return the tables before and after the recovery
    column.names <- c("mz", "time", "mz.min", "mz.max", files)
    colnames(aligned$aligned.ftrs) <- colnames(aligned$pk.times) <- column.names
    colnames(final.ftrs) <- colnames(final.times) <- column.names

    rec <- new("list")
    rec$features <- lapply(recovered, `[[`, "this.f1")
    rec$features2 <- lapply(recovered, `[[`, "this.f2")
    rec$aligned.ftrs <- aligned$aligned.ftrs
    rec$pk.times <- aligned$pk.times
    rec$final.ftrs <- final.ftrs
    rec$final.times <- final.times
    rec$align.mz.tol <- aligned$mz.tol
    rec$align.chr.tol <- aligned$chr.tol
    rec$mz.tol <- mz.tol
    return(rec)
}
