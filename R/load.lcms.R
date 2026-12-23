#' Loading LC/MS data.
#'
#' This is an internal function. It loads LC/MS data into memory.
#'
#' @param filename The CDF file name.
#'
#' @details The function uses functionality provided by the mzR package from Bioconductor.
#'
#' @return A list is returned.
#'   \item{masses}{ The vector of m/z values. }
#'   \item{labels}{ The vector of retention times. }
#'   \item{intensi}{ The vector of intensity values. }
#'   \item{times}{ The vector of unique time points. }
#'
#' @references Bioinformatics. 25(15):1930-36. BMC Bioinformatics. 11:559.
#'
#' @author Tianwei Yu
#'
#' @export load.lcms
load.lcms <- function(filename) {
    # 2. Split filename to check file extension
    splitname <- strsplit(filename, "\\.")[[1]]
    # 3. If file is a CDF file
    if (tolower(splitname[length(splitname)]) == "cdf") {
        # 4. Open using netCDF backend for compatibility
        mz.conn <- openMSfile(filename, backend = "netCDF")
    } else {
        # 5. Otherwise open using default backend
        mz.conn <- openMSfile(filename)
    }

    # 6. Initialize per-segment containers for m/z, intensity and retention time labels
    masses <- intensi <- labels <- new("list")
    # 9. Extract retention time for each scan
    b <- header(mz.conn)$retentionTime

    # 10. Create segments of 200 scans for batch processing
    segs <- seq(0, length(b), by = 200)
    # 11. Add last segment if scans not divisible by 200
    if ((length(b) %% 200) != 0) segs <- c(segs, length(b))

    # 12. Loop over each segment
    for (n in 2:length(segs)) {
        # 13. Retrieve peak matrices for scans in segment
        a <- peaks(mz.conn, scans = (segs[n - 1] + 1):segs[n])

        # 14. Scans without a peak matrix are marked as NA
        has.peaks <- !vapply(a, function(this.a) is.null(nrow(this.a)), TRUE)
        b[segs[n - 1] + which(!has.peaks)] <- NA

        # 15. Stack the scans of this segment and drop peaks with near-zero intensity
        n.peaks <- vapply(a[has.peaks], nrow, 1L)
        a <- do.call(rbind, a[has.peaks])
        if (!is.null(a)) {
            this.labels <- rep(b[segs[n - 1] + which(has.peaks)], n.peaks)
            keep <- a[, 2] > 1e-10
            masses[[n - 1]] <- a[keep, 1]
            intensi[[n - 1]] <- a[keep, 2]
            labels[[n - 1]] <- this.labels[keep]
        }
    }
    # 16. Join the segments
    masses <- unlist(masses, use.names = FALSE)
    intensi <- unlist(intensi, use.names = FALSE)
    labels <- unlist(labels, use.names = FALSE)
    # 29. Remove scans flagged as NA to get valid times
    times <- b[!is.na(b)]
    # 30. Close the mass spectrometry file connection
    close(mz.conn)

    # 31. Return assembled data
    return(list(masses = masses, labels = labels, intensi = intensi, times = times))
}
