#' Generate feature table from noise-removed LC/MS profile
#'
#' Each LC/MS profile is first processed by the function proc.cdf() to remove noise and reduce data size. A matrix containing m/z value, retention time, intensity, and group number is output from proc.cdf(). This matrix is then fed to the function prof.to.features() to generate a feature list. Every detected feature is summarized into a single row in the output matrix from this function.
#'
#' @param a The matrix output from proc.cdf(). It contains columns of m/z value, retention time, intensity and group number.
#' @param bandwidth A value between zero and one. Multiplying this value to the length of the signal along the time axis helps determine the bandwidth in the kernel smoother used for peak identification. See the details section.
#' @param min.bw The minimum bandwidth to use in the kernel smoother. See the details section.
#' @param max.bw The maximum bandwidth to use in the kernel smoother. See the details section.
#' @param sd.cut A vector of two. Features with standard deviation outside the range defined by the two numbers are eliminated.
#' @param sigma.ratio.lim A vector of two. It enforces the belief of the range of the ratio between the left-standard deviation and the righ-standard deviation of the bi-Gaussian fuction used to fit the data.
#' @param shape.model The mathematical model for the shape of a peak. There are two choices - "bi-Gaussian" and "Gaussian". When the peaks are asymmetric, the bi-Gaussian is better. The default is "bi-Gaussian".
#' @param estim.method The estimation method for the bi-Gaussian peak model. Two possible values: moment and EM.
#' @param do.plot Whether to generate diagnostic plots.
#' @param power The power parameter for data transformation when fitting the bi-Gaussian or Gaussian mixture model in an EIC.
#' @param component.eliminate In fitting mixture of bi-Gaussian (or Gaussian) model of an EIC, when a component accounts for a proportion of intensities less than this value, the component will be ignored.
#' @param BIC.factor the factor that is multiplied on the number of parameters to modify the BIC criterion. If larger than 1, models with more peaks are penalized more.
#'
#' @details This function generates the feature table from the noise-removed profile. The m/z values are already grouped by the function proc.cdf() to generate EICs. The task of this function is to look at every EIC and determine (1) how many peaks there are, and (2) the location, spread and area of each peak.
#' For the first task, when a series of signals is found at an m/z group, kernel smoother is fit along the time axis to determine whether there is one single peak or multiple peaks. The bandwidth of the kernel smoother is determined as follows: multiply the length of the signals by the bandwidth parameter. If the resulting value is between the parameters min.bw and max.bw, use that value; else if the value is below min.bw, use min.bw; else if the value is above max.bw, use max.bw. The default values of min.bw and max.bw are NA, in which case min.bw is set to be 1/30 of the retention time range, and max.bw is set to be 1/15 of the retention time range.
#' A modified EM algorithm which allows missing completely at random at certain time points is used for the evaluation of the peak location and area. If a single peak is detected by the kernel smoother, the maximum likelihood normal curve is fitted. If multiple peaks are detected, the EM algorithm finds the normal mixture that best explain the data.
#'
#' @return A matrix is returned. The columns are: m/z value, retention time, spread (standard deviation of the estimated normal curve), and estimated total signal strength (total area of the estimated normal curve).
#'
#' @author Tianwei Yu
#'
#' @seealso proc.cdf
#'
#' @examples
#' data(prof)
#' this.feature<-prof.to.features(prof[[1]])
#' this.feature[1:5,]
#'
#' @export prof.to.features
prof.to.features <- function(a, bandwidth = 0.5, min.bw = NA, max.bw = NA, sd.cut = c(0.1, 100), sigma.ratio.lim = c(0.1, 10), shape.model = "bi-Gaussian", estim.method = "moment", do.plot = TRUE, power = 1, component.eliminate = 0.01, BIC.factor = 2) {
    # 2. Validate options for shape and estimation; abort early on invalid input
    if (sum(shape.model %in% c("bi-Gaussian", "Gaussian")) == 0) {
        print("Error: peak shape model has to be Gaussian or bi-Gaussian")
        return(0)
    }
    if (sum(estim.method %in% c("moment", "EM")) == 0) {
        print("Error: peak model estimation method has to be moment or EM")
        return(0)
    }

    #####################
    # 3. Internal helper: EM-style estimator for a single bi-Gaussian curve split at location a
    bigauss.esti.EM <- function(t, x, max.iter = 50, epsilon = 0.005, power = 1, do.plot = FALSE, truth = NA, sigma.ratio.lim = c(0.3, 1)) {
        ## function takes into x and t, and then computes the value of
        ## sigma.1, sigma.2 and a using iterative method. the returned
        ## values include estimated sigmas, a and a boolean variable on
        ## whether the termination criteria is satified upon the end of the
        ## program.

        # 4. Remove near-zero intensities; handle trivial cases with 0–1 point
        sel <- which(x > 1e-10)
        if (length(sel) == 0) {
            return(c(median(t), 1, 1, 0))
        }
        if (length(sel) == 1) {
            return(c(t[sel], 1, 1, 0))
        }
        t <- t[sel]
        x <- x[sel]

        ## this function takes the value intensity level x, retention time t
        ## and assumed breaking point a, calculates the square estimated of
        ## sigma.1 and sigma.2.

        # 5. Closed-form updates for left/right variances given split point a
        solve.sigma <- function(x, t, a) {
            ## this function prepares the parameters required for latter
            ## compuation. u, v, and sum of x.
            prep.uv <- function(x, t, a) {
                temp <- (t - a)^2 * x
                u <- sum(temp * as.numeric(t < a))
                v <- sum(temp * as.numeric(t >= a))
                return(list(
                    u = u,
                    v = v,
                    x.sum = sum(x)
                ))
            }
            tt <- prep.uv(x, t, a)
            sigma.1 <- tt$u / tt$x.sum * ((tt$v / tt$u)^(1 / 3) + 1)
            sigma.2 <- tt$v / tt$x.sum * ((tt$u / tt$v)^(1 / 3) + 1)
            return(list(
                sigma.1 = sigma.1,
                sigma.2 = sigma.2
            ))
        }

        ## thif function solves the value of a using the x, t, a from the
        ## previous step, and sigma.1, and sigma.2
        # 6. One-step optimal split point given current variances
        solve.a <- function(x, t, a, sigma.1, sigma.2) {
            w <- x * (as.numeric(t < a) / sigma.1 + as.numeric(t >= a) / sigma.2)
            return(sum(t * w) / sum(w))
        }

        ## epsilon is the threshold for continuing the iteration. change in
        ## a smaller than epsilon will terminate the iteration.
        ## epsilon <- min(diff(sort(t)))/2

        # 7. Initialize split point at mode; run fixed-point iterations until convergence
        a.old <- t[which(x == max(x))[1]]
        a.new <- a.old
        change <- 10 * epsilon

        ## n.iter is the number of iteration covered so far.
        n.iter <- 0

        while ((change > epsilon) & (n.iter < max.iter)) {
            a.old <- a.new
            n.iter <- n.iter + 1
            sigma <- solve.sigma(x, t, a.old)
            if (n.iter == 1) sigma[is.na(sigma)] <- as.numeric(sigma[which(!is.na(sigma))])[1] / 10
            a.new <- solve.a(x, t, a.old, sigma$sigma.1, sigma$sigma.2)
            change <- abs(a.old - a.new)
        }
        # 8. Transform estimated split and variances into a piecewise Gaussian scale factor
        d <- x
        sigma$sigma.2 <- sqrt(sigma$sigma.2)
        sigma$sigma.1 <- sqrt(sigma$sigma.1)

        d[t < a.new] <- dnorm(t[t < a.new], mean = a.new, sd = sigma$sigma.1) * sigma$sigma.1
        d[t >= a.new] <- dnorm(t[t >= a.new], mean = a.new, sd = sigma$sigma.2) * sigma$sigma.2
        scale <- exp(sum(d[d > 1e-3]^2 * log(x[d > 1e-3] / d[d > 1e-3])) / sum(d[d > 1e-3]^2))
        return(c(a.new, sigma$sigma.1, sigma$sigma.2, scale))
    }

    # Internal helper: width of the time interval represented by each point
    quad.width <- function(x) {
        l <- length(x)
        if (l == 2) return(rep(x[2] - x[1], 2))
        c(x[2] - x[1], (x[3:l] - x[1:(l - 2)]) / 2, x[l] - x[l - 1])
    }

    # Internal helper: height of every component (columns) at every time point (rows).
    # Left of its center a component uses s1, right of it s2. x is in increasing order.
    component.heights <- function(x, m, s1, s2, delta, fit, skip.zero = FALSE) {
        n <- length(m)
        if (!anyNA(m) && !is.unsorted(m) && !(skip.zero && (anyNA(s1) || anyNA(s2)))) {
            # centers in order: every column has a single switch from s1 to s2
            l <- length(x)
            n.left <- findInterval(m, x, left.open = TRUE)
            for (i in 1:n) {
                k <- n.left[i]
                if (k > 0 && !(skip.zero && s1[i] == 0)) {
                    sel <- 1:k
                    fit[sel, i] <- dnorm(x[sel], mean = m[i], sd = s1[i]) * s1[i] * delta[i]
                }
                if (k < l && !(skip.zero && s2[i] == 0)) {
                    sel <- (k + 1):l
                    fit[sel, i] <- dnorm(x[sel], mean = m[i], sd = s2[i]) * s2[i] * delta[i]
                }
            }
            return(fit)
        }
        # centers out of order: go interval by interval, later intervals overwrite earlier ones
        cuts <- c(-Inf, m, Inf)
        for (j in 2:length(cuts)) {
            sel <- which(x >= cuts[j - 1] & x < cuts[j])
            use.s1 <- which(1:n >= (j - 1))
            s.to.use <- s2
            s.to.use[use.s1] <- s1[use.s1]
            for (i in 1:n) {
                if (!skip.zero || s.to.use[i] != 0) {
                    fit[sel, i] <- dnorm(x[sel], mean = m[i], sd = s.to.use[i]) * s.to.use[i] * delta[i]
                }
            }
        }
        fit
    }

    # 9. Internal helper: moment-based estimator for a single bi-Gaussian curve
    bigauss.esti <- function(x, y, power = 1, do.plot = FALSE, truth = NA, sigma.ratio.lim = c(0.3, 3)) {
        sel <- which(y > 1e-10)
        if (length(sel) < 2) {
            to.return <- c(median(x), 1, 1, 0)
        } else {
            x <- x[sel]
            y <- y[sel]

            y.0 <- y
            if (do.plot) plot(x, y)
            if (do.plot & !is.na(truth[1])) {
                true.y1 <- dnorm(x[x < truth[1]], mean = truth[1], sd = truth[2]) * truth[2] * truth[4]
                true.y2 <- dnorm(x[x >= truth[1]], mean = truth[1], sd = truth[3]) * truth[3] * truth[4]
                lines(x, c(true.y1, true.y2), col = "green")
            }
            # 10. Optional power transform to stabilize variance before moments
            max.y.0 <- max(y.0, na.rm = TRUE)
            y <- (y / max.y.0)^power

            # 11. Numerical quadrature weights (approximate) for integrals
            l <- length(x)
            min.d <- min(x[-1] - x[-l])
            dx <- quad.width(x)
            dx[dx > 4 * min.d] <- 4 * min.d

            # 12. Cumulative integrals to enable fast left/right moment computations at all split points
            y.dx <- y * dx
            x.y.dx <- y * x * dx
            xsqr.y.dx <- y * x^2 * dx
            y.cum <- cumsum(y.dx)
            x.y.cum <- cumsum(x.y.dx)
            xsqr.y.cum <- cumsum(xsqr.y.dx)

            back <- l:1 # reverse cum sum
            y.cum.rev <- cumsum(y.dx[back])[back]
            x.y.cum.rev <- cumsum(x.y.dx[back])[back]
            xsqr.y.cum.rev <- cumsum(xsqr.y.dx[back])[back]

            # 13. Candidate split region restricted by allowed sigma ratio range
            sel <- which(y.cum >= sigma.ratio.lim[1] / (sigma.ratio.lim[1] + 1) * y.cum[l])
            if (length(sel) > 0) {
                start <- max(1, min(sel))
            } else {
                start <- 1
            }
            sel <- which(y.cum <= sigma.ratio.lim[2] / (sigma.ratio.lim[2] + 1) * y.cum[l])
            if (length(sel) > 0) {
                end <- min(l - 1, max(sel))
            } else {
                end <- l - 1
            }
            # 14. Compute left/right moments and choose split m to balance scale/variance
            if (end <= start) {
                m <- min(mean(x[start:end]), x[max(which(y.cum.rev > 0))])
            } else {
                left <- start:end
                right <- left + 1L
                m.candi <- x[left] + (x[right] - x[left]) / 2

                s1 <- sqrt((xsqr.y.cum[left] + m.candi^2 * y.cum[left] - 2 * m.candi * x.y.cum[left]) / y.cum[left])
                s2 <- sqrt((xsqr.y.cum.rev[right] + m.candi^2 * y.cum.rev[right] - 2 * m.candi * x.y.cum.rev[right]) / y.cum.rev[right])

                d <- log(s1 / s2) - log(y.cum[left] / y.cum.rev[right])
                if (min(d, na.rm = TRUE) * max(d, na.rm = TRUE) < 0) {
                    sel <- c(which(d == max(d[d < 0]))[1], which(d == min(d[d >= 0])))
                    m <- (sum(abs(d[sel]) * m.candi[sel])) / (sum(abs(d[sel])))
                } else {
                    d <- abs(d)
                    m <- m.candi[which(d == min(d, na.rm = TRUE))[1]]
                }
            }

            if (do.plot) abline(v = m)

            # 15. Left/right standard deviations around chosen split and back-transform if needed
            sel1 <- which(x < m)
            sel2 <- which(x >= m)
            m.y.dx <- (x - m)^2 * y * dx
            s1 <- sqrt(sum(m.y.dx[sel1]) / sum(y.dx[sel1]))
            s2 <- sqrt(sum(m.y.dx[sel2]) / sum(y.dx[sel2]))


            if (power != 1) {
                s1 <- s1 * sqrt(power)
                s2 <- s2 * sqrt(power)
            }

            # 16. Build piecewise Gaussian proxy density and compute scale via least-squares-on-log
            d1 <- dnorm(x[sel1], sd = s1, mean = m)
            d2 <- dnorm(x[sel2], sd = s2, mean = m)
            d <- c(d1 * s1, d2 * s2) # notice this "density" doesnt integrate to 1. Rather it integrates to (s1+s2)/2
            y <- y.0

            d.sqr <- d^2
            dy.ratio <- d.sqr * log(y / d)
            dy.ratio[!is.finite(dy.ratio)] <- 0

            scale <- exp(sum(dy.ratio) / sum(d.sqr))

            if (do.plot) {
                fit.1 <- d * scale
                lines(x[y > 0], fit.1, col = "red")
            }

            to.return <- c(m, s1, s2, scale)
            if (sum(is.na(to.return)) > 0) {
                m <- sum(x * y) / sum(y)
                s1 <- s2 <- sum(y * (x - m)^2) / sum(y)
                scale <- sum(y) / s1
                to.return <- c(m, s1, s2, scale)
            }
        }
        return(to.return)
    }

    ##############
    # 17. Internal helper: fit mixture of asymmetric Gaussians to a smoothed EIC with BIC-driven bandwidth selection
    bigauss.mix <- function(x, y, power = 1, do.plot = FALSE, sigma.ratio.lim = c(0.1, 10), bw = c(15, 30, 60), eliminate = .05, max.iter = 25, estim.method, BIC.factor = 2) {
        all.bw <- bw[order(bw)]

        x.0 <- x
        y.0 <- y

        # 18. Pre-filter to positive intensities and sort by time
        sel <- y > 1e-5
        x <- x[sel]
        y <- y[sel]
        sel <- order(x)
        y <- y[sel]
        x <- x[sel]
        results <- new("list")
        smoother.pk.rec <- smoother.vly.rec <- new("list")
        bic.rec <- all.bw

        if (do.plot) {
            par(mfrow = c(ceiling(length(all.bw) / 2), 2))
            par(mar = c(1, 1, 1, 1))
        }

        last.num.pks <- Inf

        # 19. Scan bandwidths (coarse-to-fine) to stabilize peak count; keep the last setting whenever count changes
        for (bw.n in length(all.bw):1) {
            bw <- all.bw[bw.n]
            this.smooth <- ksmooth(x.0, y.0, kernel = "normal", bandwidth = bw)
            turns <- find.turn.point(this.smooth$y)
            pks <- this.smooth$x[turns$pks]
            vlys <- c(-Inf, this.smooth$x[turns$vlys], Inf)

            smoother.pk.rec[[bw.n]] <- pks
            smoother.vly.rec[[bw.n]] <- vlys
            if (length(pks) != last.num.pks) {
                last.num.pks <- length(pks)
                l <- length(x)
                dx <- quad.width(x)

                # 20. Initialize each component by local left/right moment estimates within [valley,peak,valley]
                m <- s1 <- s2 <- delta <- pks
                for (i in 1:length(m)) {
                    sel.1 <- which(x >= max(vlys[vlys < m[i]]) & x < m[i])
                    s1[i] <- sqrt(sum((x[sel.1] - m[i])^2 * y[sel.1] * dx[sel.1]) / sum(y[sel.1] * dx[sel.1]))

                    sel.2 <- which(x >= m[i] & x < min(vlys[vlys > m[i]]))
                    s2[i] <- sqrt(sum((x[sel.2] - m[i])^2 * y[sel.2] * dx[sel.2]) / sum(y[sel.2] * dx[sel.2]))

                    delta[i] <- (sum(y[sel.1] * dx[sel.1]) + sum(y[sel.2] * dx[sel.2])) / ((sum(dnorm(x[sel.1], mean = m[i], sd = s1[i])) * s1[i] / 2) + (sum(dnorm(x[sel.2], mean = m[i], sd = s2[i])) * s2[i] / 2))
                }
                delta[is.na(delta)] <- 1e-10
                s1[is.na(s1)] <- 1e-10
                s2[is.na(s2)] <- 1e-10


                fit <- matrix(0, ncol = length(m), nrow = length(x)) # this is the matrix of fitted values

                this.change = Inf
                counter = 0

                # 21. EM-like refinement with component elimination when contribution is too small (eliminate)
                while (this.change > 0.1 & counter <= max.iter) {
                    counter <- counter + 1
                    old.m <- m

                    # E step
                    fit <- component.heights(x, m, s1, s2, delta, fit)
                    fit[is.na(fit)] <- 0
                    sum.fit <- rowSums(fit)

                    # Elimination step
                    fit <- fit / sum.fit
                    fit2 <- fit * y
                    perc.explained <- colSums(fit2) / sum(y)
                    max.erase <- max(1, round(length(perc.explained) / 5))

                    to.erase <- which(perc.explained <= min(eliminate, perc.explained[order(perc.explained, na.last = FALSE)[max.erase]]))


                    if (length(to.erase) > 0) {
                        m <- m[-to.erase]
                        s1 <- s1[-to.erase]
                        s2 <- s2[-to.erase]
                        delta <- delta[-to.erase]
                        fit <- fit[, -to.erase]
                        if (is.null(ncol(fit))) fit <- matrix(fit, ncol = 1)
                        sum.fit <- rowSums(fit)
                        fit <- fit / sum.fit
                        old.m <- old.m[-to.erase]
                    }

                    # M step
                    for (i in 1:length(m)) {                    
                        this.y <- y * fit[, i]
                        if (estim.method == "moment") {
                            this.fit <- bigauss.esti(x, this.y, power = power, do.plot = FALSE, sigma.ratio.lim = sigma.ratio.lim)
                        } else {
                            this.fit <- bigauss.esti.EM(x, this.y, power = power, do.plot = FALSE, sigma.ratio.lim = sigma.ratio.lim)
                        }
                        m[i] <- this.fit[1]
                        s1[i] <- this.fit[2]
                        s2[i] <- this.fit[3]
                        delta[i] <- this.fit[4]
                    }
                    delta[is.na(delta)] <- 0

                    # amount of change
                    this.change <- sum((old.m - m)^2)
                }
                fit <- component.heights(x, m, s1, s2, delta, fit * 0, skip.zero = TRUE)

                if (do.plot) {
                    plot(x, y, cex = .1, main = paste("bw=", bw))
                    sum.fit <- apply(fit, 1, sum)
                    lines(x, sum.fit)
                    abline(v = m)
                    cols <- c("red", "green", "blue", "cyan", "brown", "black", rep("grey", 100))
                    for (i in 1:length(m)) {                    
                        lines(x, fit[, i], col = cols[i])
                    }
                }
                # 22. Compute area proxy per component and BIC for model selection across bandwidths
                area <- delta * (s1 + s2) / 2
                rss <- sum((y - rowSums(fit))^2)
                l <- length(x)
                bic <- l * log(rss / l) + 4 * length(m) * log(l) * BIC.factor
                results[[bw.n]] <- cbind(m, s1, s2, delta, area)
                bic.rec[bw.n] <- bic
            } else {
                results[[bw.n]] <- NA
                bic.rec[bw.n] <- Inf
                results[[bw.n]] <- results[[bw.n + 1]]
            }
        }
        # 23. Select the best bandwidth setting; return parameters and diagnostics
        sel <- which(bic.rec == min(bic.rec, na.rm = TRUE))
        if (length(sel) > 1) sel <- sel[which(all.bw[sel] == max(all.bw[sel]))]
        rec <- new("list")
        rec$param <- results[[sel]]
        rec$smoother.pks <- smoother.pk.rec
        rec$smoother.vlys <- smoother.vly.rec
        rec$all.param <- results
        rec$bic <- bic.rec
        return(rec)
    }

    #############
    # 24. Internal helper: Gaussian mixture alternative (symmetric), BIC-driven selection
    normix <- function(that.curve, pks, vlys, ignore = 0.1, max.iter = 50, prob.cut = 1e-2) {
        x <- that.curve[, 1]
        y <- that.curve[, 2]

        if (length(pks) == 1) {
            miu <- sum(x * y) / sum(y)
            sigma <- sqrt(sum(y * (x - miu)^2) / sum(y))
            fitted <- dnorm(x, mean = miu, sd = sigma)
            this.sel <- y > 0 & fitted / dnorm(miu, mean = miu, sd = sigma) > prob.cut
            sc <- exp(sum(fitted[this.sel]^2 * log(y[this.sel] / fitted[this.sel]) / sum(fitted[this.sel]^2)))
        } else {
            pks <- pks[order(pks)]
            vlys <- vlys[order(vlys)]
            l <- length(pks)
            miu <- sigma <- sc <- pks
            w <- matrix(0, nrow = l, ncol = length(x))

            for (m in 1:l) {
                this.low <- max(vlys[vlys <= pks[m]])
                this.high <- min(vlys[vlys >= pks[m]])
                this.x <- x[x >= this.low & x <= this.high]
                this.y <- y[x >= this.low & x <= this.high]

                miu[m] <- sum(this.x * this.y) / sum(this.y)

                sigma[m] <- sqrt(sum(this.y * (this.x - miu[m])^2) / sum(this.y))

                fitted <- dnorm(this.x, mean = miu[m], sd = sigma[m])
                this.sel <- this.y > 0 & fitted / dnorm(miu[m], mean = miu[m], sd = sigma[m]) > prob.cut
                sc[m] <- exp(sum(fitted[this.sel]^2 * log(this.y[this.sel] / fitted[this.sel]) / sum(fitted[this.sel]^2)))
            }

            # 25. Remove components with invalid parameters; then iteratively refine with weighted updates
            to.erase <- which(is.na(miu) | is.na(sigma) | sigma == 0 | is.na(sc))
            if (length(to.erase) > 0) {
                l <- l - length(to.erase)
                miu <- miu[-to.erase]
                sigma <- sigma[-to.erase]
                sc <- sc[-to.erase]
                w <- w[-to.erase, ]
            }

            direc <- 1
            diff <- 1000
            iter <- 0

            while (diff > 0.05 & iter < max.iter) {
                iter <- iter + 1
                if (l == 1) {
                    miu <- sum(x * y) / sum(y)
                    sigma <- sqrt(sum(y * (x - miu)^2) / sum(y))
                    fitted <- dnorm(x, mean = miu, sd = sigma)
                    this.sel <- y > 0 & fitted / dnorm(miu, mean = miu, sd = sigma) > prob.cut
                    sc <- exp(sum(fitted[this.sel]^2 * log(y[this.sel] / fitted[this.sel]) / sum(fitted[this.sel]^2)))
                    # sc<-lm(y[this.sel]~fitted[this.sel]+0)$coef
                    break;
                }
                miu.0 <- miu
                sigma.0 <- sigma
                sc.0 <- sc

                all.w <- y * 0
                for (m in 1:l) {
                    all.w <- all.w + dnorm(x, mean = miu[m], sd = sigma[m]) * sc[m]
                }

                for (m in 1:l) {
                    w[m, ] <- dnorm(x, mean = miu[m], sd = sigma[m]) * sc[m] / all.w
                }

                if (sum(is.na(w)) > 0) break;

                for (m in 1:l) {
                    this.y <- y * w[m, ]
                    miu[m] <- sum(x * this.y) / sum(this.y)
                    sigma[m] <- sqrt(sum(this.y * (x - miu[m])^2) / sum(this.y))
                    fitted <- dnorm(x, mean = miu[m], sd = sigma[m])
                    this.sel <- this.y > 0 & fitted / dnorm(miu[m], mean = miu[m], sd = sigma[m]) > prob.cut
                    sc[m] <- exp(sum(fitted[this.sel]^2 * log(this.y[this.sel] / fitted[this.sel]) / sum(fitted[this.sel]^2)))
                }
                diff <- sum((miu.0 - miu)^2)

                www <- w
                for (m in 1:l) {                
                    www[m, ] <- www[m, ] * y
                }
                www <- apply(www, 1, sum)
                www[which(is.na(sc))] <- 0
                www <- www / sum(www)
                max.erase <- max(1, round(l / 5))

                to.erase <- which(www <= min(ignore, www[order(www, na.last = FALSE)[max.erase]]))

                if (length(to.erase) > 0) {
                    l <- l - length(to.erase)
                    miu <- miu[-to.erase]
                    sigma <- sigma[-to.erase]
                    sc <- sc[-to.erase]
                    w <- w[-to.erase, ]
                    diff <- 1000
                }
            }
        }
        l <- length(miu)
        if (l == 1) {
            rec <- matrix(c(miu, sigma, sc), nrow = 1)
        } else {
            rec <- cbind(miu, sigma, sc)
        }
        colnames(rec) <- c("miu", "sigma", "scale")
        return(rec)
    }

    ##########
    # 26. Internal helper: BIC wrapper for symmetric Gaussian mixture; scans smoothing bandwidths
    normix.bic <- function(x, y, power = 2, do.plot = FALSE, bw = c(15, 30, 60), eliminate = .05, max.iter = 50, BIC.factor = 2) {
        all.bw <- bw[order(bw)]
        sel <- y > 1e-5
        x <- x[sel]
        y <- y[sel]
        sel <- order(x)
        y <- y[sel]
        x <- x[sel]
        results <- new("list")
        smoother.pk.rec <- smoother.vly.rec <- new("list")
        bic.rec <- all.bw

        if (do.plot) {
            par(mfrow = c(ceiling(length(all.bw) / 2), 2))
            par(mar = c(1, 1, 1, 1))
        }

        last.num.pks <- Inf

        for (bw.n in length(all.bw):1) {
            bw <- all.bw[bw.n]
            this.smooth <- ksmooth(x, y, kernel = "normal", bandwidth = bw)
            turns <- find.turn.point(this.smooth$y)
            pks <- this.smooth$x[turns$pks]
            vlys <- c(-Inf, this.smooth$x[turns$vlys], Inf)

            smoother.pk.rec[[bw.n]] <- pks
            smoother.vly.rec[[bw.n]] <- vlys
            if (length(pks) != last.num.pks) {
                last.num.pks <- length(pks)
                aaa <- normix(cbind(x, y), pks = pks, vlys = vlys, ignore = eliminate, max.iter = max.iter)

                total.fit <- x * 0
                for (i in 1:nrow(aaa)) {
                    total.fit <- total.fit + dnorm(x, mean = aaa[i, 1], sd = aaa[i, 2]) * aaa[i, 3]
                }

                if (do.plot) {
                    plot(x, y, cex = .1, main = paste("bw=", bw))
                    abline(v = aaa[, 1])
                    cols <- c("red", "green", "blue", "cyan", "brown", "black", rep("grey", 100))
                    for (i in 1:nrow(aaa)) {
                        lines(x, dnorm(x, mean = aaa[i, 1], sd = aaa[i, 2]) * aaa[i, 3], col = cols[i])
                    }
                }

                rss <- sum((y - total.fit)^2)
                l <- length(x)
                bic <- l * log(rss / l) + 3 * nrow(aaa) * log(l) * BIC.factor
                results[[bw.n]] <- aaa
                bic.rec[bw.n] <- bic
            } else {
                bic.rec[bw.n] <- Inf
                results[[bw.n]] <- results[[bw.n + 1]]
            }
        }
        sel <- which(bic.rec == min(bic.rec))
        if (length(sel) > 1) sel <- sel[which(all.bw[sel] == max(all.bw[sel]))]
        rec <- new("list")
        rec$param <- results[[sel]]
        rec$smoother.pks <- smoother.pk.rec
        rec$smoother.vlys <- smoother.vly.rec
        rec$all.param <- results
        rec$bic <- bic.rec
        return(rec)
    }

    ##########

    # 27. Set default bandwidth range based on overall retention time span when not provided
    if (is.na(min.bw)) min.bw <- diff(range(a[, 2], na.rm = TRUE)) / 60
    if (is.na(max.bw)) max.bw <- diff(range(a[, 2], na.rm = TRUE)) / 15
    if (min.bw >= max.bw) min.bw <- max.bw / 4

    # 28. Build full reference time grid and weights for integration/interpolation
    base.curve <- unique(a[, 2])
    all.span <- range(base.curve)
    base.curve <- base.curve[order(base.curve)]
    base.curve <- cbind(base.curve, base.curve * 0)
    all.times <- base.curve[, 1]
    if (all.times[1] > 0) all.times <- c(0, all.times)
    all.times <- c(all.times, 2 * all.times[length(all.times)] - all.times[length(all.times) - 1])
    all.times <- (all.times[1:(length(all.times) - 1)] + all.times[2:length(all.times)]) / 2
    all.times <- all.times[2:length(all.times)] - all.times[1:(length(all.times) - 1)]

    # 29. Initialize output feature matrix and iterate through each EIC group in input matrix a
    feature.list <- new("list")
    nrowa <- nrow(a)

    a.breaks <- c(0, which(a[1:(nrowa - 1), 4] != a[2:nrowa, 4]), nrowa)
    n.eic <- length(a.breaks) - 1
    mz.sd.rec <- rep(NA_real_, n.eic + 1)

    for (nnn in 1:n.eic) {
        # 30. Extract one EIC; sort by time; record m/z variability for diagnostics
        this <- a[(a.breaks[nnn] + 1):a.breaks[nnn + 1], ]
        if (is.null(nrow(this))) this <- matrix(this, nrow = 1)
        this <- this[order(this[, 2]), ]
        if (is.null(nrow(this))) this <- matrix(this, nrow = 1)
        mz.sd.rec[nnn + 1] <- sd(this[, 1])

        # 31. For very short traces, approximate area via interpolation; otherwise do full deconvolution
        this.count.1 <- nrow(this)
        if (this.count.1 <= 10) {
            if (this.count.1 > 1) {
                this.inte <- interpol.area(this[, 2], this[, 3], base.curve[, 1], all.times)
                xxx <- c(median(this[, 1]), median(this[, 2]), sd(this[, 2]), sd(this[, 2]), this.inte)
            } else {
                this.time.weights <- all.times[which(base.curve[, 1] %in% this[2])]
                xxx <- c(this[1], this[2], NA, NA, this[3] * this.time.weights)
            }
            feature.list[[nnn]] <- xxx
        } else {
            # 32. Build complete time grid for smoother and copy observed intensities to it
            this.span <- range(this[, 2])
            this.curve <- base.curve[base.curve[, 1] >= this.span[1] & base.curve[, 1] <= this.span[2], ]
            this.curve[this.curve[, 1] %in% this[, 2], 2] <- this[, 3]

            # 33. Construct bandwidth candidates around data-driven baseline and fit either bi-Gaussian or Gaussian mixture; convert outputs to sd1, sd2 and area proxy
            bw <- min(max(bandwidth * (this.span[2] - this.span[1]), min.bw), max.bw)
            bw <- seq(bw, 2 * bw, length.out = 3)
            if (bw[1] > 1.5 * min.bw) bw <- c(max(min.bw, bw[1] / 2), bw)

            if (shape.model == "Gaussian") {
                xxx <- normix.bic(this.curve[, 1], this.curve[, 2], power = power, bw = bw, eliminate = component.eliminate, BIC.factor = BIC.factor)$param
                if (nrow(xxx) == 1) {
                    xxx <- c(xxx[1, 1:2], xxx[1, 2], xxx[1, 3])
                } else {
                    xxx <- cbind(xxx[, 1:2], xxx[, 2], xxx[, 3])
                }
            } else {
                xxx <- bigauss.mix(this.curve[, 1], this.curve[, 2], sigma.ratio.lim = sigma.ratio.lim, bw = bw, power = power, estim.method = estim.method, eliminate = component.eliminate, BIC.factor = BIC.factor)$param[, c(1, 2, 3, 5)]
            }

            # 34. Append one row per detected component; choose m/z by nearest observed time point to component center
            if (is.null(nrow(xxx))) {
                feature.list[[nnn]] <- c(median(this[, 1]), xxx)
            } else {
                this.mz <- rep(0, nrow(xxx))
                for (m in 1:nrow(xxx)) {
                    this.d <- abs(this[, 2] - xxx[m, 1])
                    this.mz[m] <- mean(this[which(this.d == min(this.d)), 1])
                }
                feature.list[[nnn]] <- t(cbind(this.mz, xxx))
            }
        }

        # message(nnn)
    }
    # 35. Finalize feature table: stack the EICs, order by mz/time, and filter on sd limits
    this.features <- matrix(unlist(feature.list, use.names = FALSE), ncol = 5, byrow = TRUE)
    colnames(this.features) <- c("mz", "pos", "sd1", "sd2", "area")
    this.features <- this.features[order(this.features[, 1], this.features[, 2]), ]
    this.features <- this.features[which(pmin(this.features[, 3], this.features[, 4]) > sd.cut[1] & pmax(this.features[, 3], this.features[, 4]) < sd.cut[2]), ]
    rownames(this.features) <- NULL

    # 36. Optional overview plots for QC: m/z SD, RT SD, and peak strength distributions
    if (do.plot) {
        par(mfrow = c(2, 2))
        plot(c(-1, 1), c(-1, 1), type = "n", xlab = "", ylab = "", main = "", axes = FALSE)
        text(x = 0, y = 0, "Estimate peak \n area/location", cex = 1.5)
        hist(mz.sd.rec, xlab = "m/z SD", ylab = "Frequency", main = "m/z SD distribution")
        hist(c(this.features[, 3], this.features[, 4]), xlab = "Retention time SD", ylab = "Frequency", main = "Retention time SD distribution")
        hist(log10(this.features[, 5]), xlab = "peak strength (log scale)", ylab = "Frequency", main = "Peak strength distribution")
    }

    # 37. Return assembled feature matrix
    return(this.features)
}
