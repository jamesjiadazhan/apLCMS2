# Steps shared by cdf.to.ftr(), semi.sup(), semi.sup.learn(), target.search() and two.step.hybrid():
# finding the raw files, saving and reloading intermediate results, and handling the known feature table.

#' List the raw data files of the current folder
#'
#' @param file.pattern text that identifies the files, such as ".mzXML".
#' @param subs optional positions of the files to use, after sorting by name.
#'
#' @return File names in alphabetical order.
#' @keywords internal
list_raw_files <- function(file.pattern, subs = NULL) {
    files <- dir(pattern = file.pattern, ignore.case = TRUE)
    files <- files[order(files)]
    if (!is.null(subs)) {
        if (!is.na(subs[1])) files <- files[subs]
    }
    if (length(files) == 0) stop("no file matches ", file.pattern, " in ", getwd(), call. = FALSE)
    files
}

#' Name of the saved intermediate result of each raw file
#'
#' @param files raw data file names.
#' @param ... the settings that were used and the type of result.
#'
#' @return The part of each file name before the first dot, in lower case, followed by the settings.
#' @keywords internal
cache_name <- function(files, ...) {
    paste(vapply(strsplit(tolower(files), "\\."), `[`, "", 1), ..., sep = "_")
}

#' Reuse a saved result, or compute and save it
#'
#' @param file.name file that holds the result.
#' @param object.name name of the object inside that file.
#' @param value the computation. It only runs when the file does not exist yet.
#'
#' @return The saved or computed result.
#' @keywords internal
load_or_compute <- function(file.name, object.name, value) {
    if (file.name %in% dir()) return(load_object(file.name, object.name))
    holder <- new.env()
    assign(object.name, value, envir = holder)
    save_complete(object.name, file.name, envir = holder)
    get(object.name, envir = holder)
}

#' Save objects without ever leaving a half-written file
#'
#' Writes to a temporary file first and renames it when it is complete. A run that is interrupted
#' while saving therefore never leaves a damaged file that a later run would try to read.
#'
#' @param object.names names of the objects to save.
#' @param file.name the file to write.
#' @param envir the environment that holds the objects.
#' @keywords internal
save_complete <- function(object.names, file.name, envir = parent.frame()) {
    unfinished <- paste0(file.name, ".part", Sys.getpid())
    on.exit(unlink(unfinished))
    save(list = object.names, envir = envir, file = unfinished)
    if (!file.rename(unfinished, file.name)) stop("could not write ", file.name, call. = FALSE)
    invisible(file.name)
}

#' Read one object from an R data file
#'
#' @param file.name the file.
#' @param object.name name of the object inside the file.
#' @keywords internal
load_object <- function(file.name, object.name) {
    holder <- new.env()
    load(file.name, envir = holder)
    get(object.name, envir = holder)
}

#' Detect the peaks of raw files and save them
#'
#' Saves the noise-filtered data (".profile") and the peak table (".feature") of each file. A file that
#' cannot be processed is moved to the folder "error_files", and the other files continue.
#'
#' @param files the raw data files that still need to be processed.
#' @param profile.files,feature.files names of the two result files of each raw file.
#' @param make.profile function that returns the noise-filtered data of the i-th file.
#' @param make.features function that turns the noise-filtered data into a peak table.
#' @param n.nodes number of files that are processed at the same time.
#' @keywords internal
detect_features <- function(files, profile.files, feature.files, make.profile, make.features, n.nodes) {
    message("number of files to process: ", length(files))
    problems <- run_parallel(seq_along(files), function(i) {
        set_aside <- function(error) {
            if (file.copy(from = files[i], to = "error_files")) file.remove(files[i])
            as.character(error)
        }
        this.prof <- try(make.profile(i), silent = TRUE)
        if (inherits(this.prof, "try-error")) return(set_aside(this.prof))
        save_complete("this.prof", profile.files[i])

        this.feature <- try(make.features(this.prof), silent = TRUE)
        if (inherits(this.feature, "try-error")) return(set_aside(this.feature))
        save_complete("this.feature", feature.files[i])
        ""
    }, n.nodes, progress = "files")

    for (i in which(problems != "")) message("Moved to error_files: ", files[i], ". ", problems[[i]])
}

#' Search the raw files for weak peaks that were missed
#'
#' Runs recover.weaker() for every file that has no saved result yet. A saved result that does not fit
#' the feature table, for example from an interrupted run, is computed again.
#'
#' @param files raw data files.
#' @param recover.files names of the saved result of each raw file.
#' @param aligned.ftrs,pk.times feature table and retention time table.
#' @param features,f2 peaks of each file before and after the time correction.
#' @param n.nodes number of files that are processed at the same time.
#' @param ... further arguments of recover.weaker().
#'
#' @return A list with the result of recover.weaker() for each file.
#' @keywords internal
recover_files <- function(files, recover.files, aligned.ftrs, pk.times, features, f2, n.nodes, ...) {
    recover_one <- function(j) {
        this.recovered <- try(recover.weaker(filename = files[j], loc = j, aligned.ftrs = aligned.ftrs, pk.times = pk.times, this.f1 = features[[j]], this.f2 = f2[[j]], ...), silent = TRUE)
        if (inherits(this.recovered, "try-error")) return(as.character(this.recovered))
        save_complete("this.recovered", recover.files[j])
        ""
    }
    recover_several <- function(to.do) {
        message("number of files to process: ", length(to.do))
        problems <- unlist(run_parallel(to.do, recover_one, n.nodes, progress = "files"))
        failed <- which(problems != "")
        if (length(failed) > 0) {
            write.table(data.frame(file = files[to.do[failed]], error = trimws(gsub("[[:space:]]+", " ", problems[failed]))),
                file = "recover.weaker_failures.log", sep = "\t", row.names = FALSE)
            stop("weak peak recovery failed for ", length(failed), " file(s): ", paste(files[to.do[failed]], collapse = ", "),
                ". The errors are in recover.weaker_failures.log. Finished files are kept for the next run.", call. = FALSE)
        }
    }

    recover_several(which(!(recover.files %in% dir())))
    recovered <- lapply(recover.files, load_object, "this.recovered")
    outdated <- which(vapply(recovered, function(r) length(r$this.ftrs) != nrow(aligned.ftrs), TRUE))
    if (length(outdated) > 0) {
        message("Saved results that do not fit the feature table are computed again")
        recover_several(outdated)
        recovered[outdated] <- lapply(recover.files[outdated], load_object, "this.recovered")
    }
    recovered
}

#' Save the settings of a run
#'
#' @param settings list with the arguments.
#' @param file.name the text file to write.
#' @keywords internal
save_settings <- function(settings, file.name) {
    settings <- settings[lengths(settings) > 0]
    n <- max(lengths(settings))
    write.table(as.data.frame(lapply(settings, rep_len, n)), file = file.name, row.names = FALSE)
}

#' Remove repeated peaks from a peak table
#'
#' @param new.table a peak table with m/z in column 1, retention time in column 2 and area in column 5.
#'
#' @return The table sorted by m/z, retention time and area, with each repeated row kept once.
#' @keywords internal
remove_duplicate_peaks <- function(new.table) {
    new.table <- new.table[order(new.table[, 1], new.table[, 2], new.table[, 5]), ]
    l <- nrow(new.table)
    # without close neighbors there is nothing to remove
    if (l < 2) return(new.table)
    close <- abs(new.table[-1, 1] - new.table[-l, 1]) < 1e-10
    if (!anyNA(close) && !any(close)) return(new.table)

    n <- 1
    m <- 2
    to.remove <- rep(0, l)
    while (m <= l) {
        # rows with missing values are never treated as repeated
        if (isTRUE(all(abs(new.table[m, c(1, 2, 5)] - new.table[n, c(1, 2, 5)]) < 1e-10))) {
            to.remove[m] <- 1
        } else {
            n <- m
        }
        m <- m + 1
    }
    if (sum(to.remove) > 0) new.table <- new.table[-which(to.remove == 1), ]
    new.table
}

#' Position of the closest value
#'
#' @param x values to look up.
#' @param reference values to search. The first position is returned when several are equally close.
#'
#' @return For every x the position of the closest reference value, or NA when x or any reference
#'   value is missing.
#' @keywords internal
nearest_position <- function(x, reference) {
    if (anyNA(reference)) return(rep(NA_integer_, length(x)))
    first <- which(!duplicated(reference))
    first <- first[order(reference[first])]
    sorted <- reference[first]
    below <- pmax(findInterval(x, sorted), 1)
    above <- pmin(below + 1, length(sorted))
    d.below <- abs(sorted[below] - x)
    d.above <- abs(sorted[above] - x)
    ifelse(d.below < d.above, first[below], ifelse(d.above < d.below, first[above], pmin(first[below], first[above])))
}

#' Pair aligned features with the known feature table
#'
#' Features and known entries are candidates when their m/z values agree. Within every connected set of
#' candidates, pairs are chosen one to one by the closest retention time.
#'
#' @param ftrs aligned feature table, with m/z in column 1 and retention time in column 2.
#' @param known.table known feature table, with m/z in column 6 and retention time in column 11.
#' @param match.tol.ppm m/z tolerance in ppm.
#' @param max.time.diff largest retention time difference of a pair.
#' @param missing.time.diff difference that is assumed when a retention time is unknown.
#'
#' @return A two-column matrix with the row numbers of the feature ("new") and the entry ("known").
#' @keywords internal
pair_with_known <- function(ftrs, known.table, match.tol.ppm, max.time.diff, missing.time.diff = max.time.diff) {
    new.mz <- ftrs[, 1]
    known.mz <- known.table[, 6]
    # all positions in "mz" that are close to any of the values "centers"
    close_to <- function(centers, mz, tol) unique(unlist(lapply(centers, function(x) which(abs(mz - x) < tol))))

    known.assigned <- rep(0, nrow(known.table))
    new.assigned <- rep(0, nrow(ftrs))
    pairs <- new("list")

    for (i in which(mass.match(new.mz, known.mz, match.tol.ppm) > 0)) {
        if (new.assigned[i] != 0) next

        # 1. Extend the candidate set until no further feature is close enough in m/z
        old.sel.new <- i
        this.mz.thres <- new.mz[i] * match.tol.ppm / 1e6
        sel.known <- close_to(new.mz[i], known.mz, this.mz.thres)
        sel.new <- close_to(known.mz[sel.known], new.mz, this.mz.thres)
        while (length(sel.new) > length(old.sel.new)) {
            old.sel.new <- sel.new
            sel.known <- close_to(new.mz[sel.new], known.mz, this.mz.thres)
            sel.new <- close_to(known.mz[sel.known], new.mz, this.mz.thres)
        }

        # 2. Retention time differences of all candidate pairs. Pairs with too different m/z are excluded.
        time.matched <- abs(outer(known.table[sel.known, 11], ftrs[sel.new, 2], "-"))
        mass.matched <- abs(outer(known.mz[sel.known], new.mz[sel.new], "-"))
        time.matched[!(mass.matched / median(known.mz[sel.known]) <= match.tol.ppm * 1e-6)] <- 1e10
        time.matched[is.na(time.matched)] <- missing.time.diff

        # 3. One-to-one pairs by the smallest difference
        both.matched <- find.match(time.matched, unacceptable = max.time.diff)
        for (m in 1:length(sel.new)) {
            k <- which(both.matched[, m] == 1)
            if (length(k) == 1) {
                if (known.assigned[sel.known[k]] == 0) {
                    new.assigned[sel.new[m]] <- 1
                    known.assigned[sel.known[k]] <- 1
                    pairs[[length(pairs) + 1]] <- c(sel.new[m], sel.known[k])
                }
            }
        }
    }
    pairs <- if (length(pairs) > 0) do.call(rbind, pairs) else matrix(0, ncol = 2, nrow = 0)
    storage.mode(pairs) <- "double"
    colnames(pairs) <- c("new", "known")
    pairs
}

#' Add the unmatched known features to an aligned feature table
#'
#' The added rows have zero intensity, so that the recovery step searches for them in the raw data.
#'
#' @param aligned result of feature.align().
#' @param known.table known feature table.
#' @param pairs result of pair_with_known().
#'
#' @return A list with aligned.ftrs, pk.times and new.known.pairing, all including the added rows.
#' @keywords internal
add_unmatched_known <- function(aligned, known.table, pairs) {
    sel <- 1:nrow(known.table)
    if (nrow(pairs) > 0) sel <- sel[-(pairs[, 2])]

    to.add.ftrs <- matrix(0, ncol = ncol(aligned$aligned.ftrs), nrow = length(sel))
    to.add.times <- matrix(NA, ncol = ncol(aligned$aligned.ftrs), nrow = length(sel))
    # m/z, retention time, smallest m/z and largest m/z
    to.add.ftrs[, 1:4] <- to.add.times[, 1:4] <- as.matrix(known.table[sel, c(6, 11, 9, 10)])

    merged <- new("list")
    merged$aligned.ftrs <- rbind(aligned$aligned.ftrs, to.add.ftrs)
    merged$pk.times <- rbind(aligned$pk.times, to.add.times)
    merged$new.known.pairing <- rbind(pairs, cbind(seq_along(sel) + nrow(aligned$aligned.ftrs), sel))
    merged
}

#' Check that optional packages are installed
#'
#' @param packages package names.
#' @param purpose what they are needed for, used in the error message.
#' @keywords internal
need_packages <- function(packages, purpose) {
    missing <- packages[!vapply(packages, requireNamespace, TRUE, quietly = TRUE)]
    if (length(missing) > 0) {
        stop(purpose, " needs these packages: ", paste(missing, collapse = ", "),
            ". Install them with install.packages().", call. = FALSE)
    }
}
