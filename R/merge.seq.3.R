#' An internal function.
#'
#' This is a internal function. It shouldn't be called by the end user.
#'
#' @param a vector of retention time.
#' @param mz vector of m/z ratio.
#' @param inte vector of signal strength.
#'
#' @references Bioinformatics. 25(15):1930-36. BMC Bioinformatics. 11:559.
#'
#' @author Tianwei Yu
#'
#' @keywords internal
merge.seq.3 <- function(a, mz, inte) {
    # 1. Find where retention time changes (a is ordered)
    l <- length(a)
    ends <- if (l > 1) c(which(a[-l] != a[-1]), l) else l
    n <- length(ends)
    starts <- c(1L, ends[-n] + 1L)

    # 2. Times seen once keep their own m/z and intensity
    new.int <- inte[starts]
    new.mz <- mz[starts]

    # 3. Times seen more than once: sum the intensities, take the (median) m/z of the highest one
    if (n < l) {
        for (i in which(ends > starts)) {
            this.sel <- starts[i]:ends[i]
            this.int <- inte[this.sel]
            new.int[i] <- sum(this.int)
            this.top <- which(this.int == max(this.int))
            new.mz[i] <- if (length(this.top) == 1) mz[this.sel[this.top]] else median(mz[this.sel[this.top]])
        }
    }
    # 4. Return merged m/z, time, and intensity
    new.a <- a[ends]
    return(cbind(new.mz, new.a, new.int))
}
