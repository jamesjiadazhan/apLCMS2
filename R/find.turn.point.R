#' Find peaks and valleys of a curve.
#'
#' This is an internal function which is not supposed to be directly accessed by the user. Finds the peaks and valleys of a smooth curve.
#'
#' @param y The y values of a curve in x-y plane.
#'
#'
#' @return A list object:
#'   \item{pks}{The peak positions.}
#'   \item{vlys}{The valley positions}
#'
#' @references Bioinformatics. 25(15):1930-36. BMC Bioinformatics. 11:559.
#'
#' @author Tianwei Yu
#'
#' @export find.turn.point
find.turn.point <- function(y) {
    # 1. Remove missing values from input series
    if (anyNA(y)) y <- y[!is.na(y)]
    l <- length(y)
    x <- new("list")

    # 2. If the series is constant, define middle as peak and ends as valleys
    if (l > 0 && all(y == y[1])) {
        x$pks <- round(l / 2)
        x$vlys <- c(1, l)
        return(x)
    }

    # 3. Compare each point with its neighbors: a peak is higher than the left and not lower than the right neighbor;
    #    a valley is lower than the right and not higher than the left neighbor. The ends have no outer neighbor.
    up <- y[-1] > y[-l]
    pks <- which(c(TRUE, up) & c(!up, TRUE))
    vlys <- which(c(TRUE, !up) & c(up, FALSE))
    # 4. The last point is a valley when it does not rise above its left neighbor
    if (l > 1 && !up[l - 1]) vlys <- c(vlys, l)

    # 5. Include the ends as valleys if they are not peaks
    if (pks[1] != 1) vlys <- c(1, vlys)
    if (pks[length(pks)] != l) vlys <- c(vlys, l)

    # 6. Ensure at least two valley points when only one peak exists
    if (length(pks) == 1) vlys <- c(1, l)
    x$pks <- pks
    x$vlys <- vlys
    return(x)
}
