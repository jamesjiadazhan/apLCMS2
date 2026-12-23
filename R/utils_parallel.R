# Parallel processing shared by all workflows.
#
# The original package used foreach, doParallel, iterators and snow for this. The base package
# "parallel" does the same job, so none of them is needed any more.

#' Apply a function to every element, on several processor cores
#'
#' On macOS and Linux each task runs in a copy of the current R session (a fork), so large tables
#' are shared and do not have to be sent to the workers. On Windows a cluster of R sessions is used.
#' Every worker draws its own random numbers. Text that the tasks print is not shown.
#'
#' @param X a vector or list. One task is run for each element.
#' @param FUN the function applied to each element.
#' @param n.nodes the largest number of tasks that run at the same time.
#' @param small.tasks FALSE: a free core takes the next task, which suits a few long tasks such as
#'   raw data files. TRUE: the tasks are divided beforehand, which suits many short tasks.
#' @param progress name of the tasks, such as "files", to show how many are done. NULL shows nothing.
#'
#' @return A list with the result of every task, in the order of X. An error in any task stops the
#'   whole call, so that results cannot go missing unnoticed.
#'
#' @keywords internal
run_parallel <- function(X, FUN, n.nodes = 1, small.tasks = FALSE, progress = NULL) {
    n.nodes <- max(1, min(n.nodes, length(X)))
    if (n.nodes == 1) {
        return(lapply(seq_along(X), function(i) {
            value <- FUN(X[[i]])
            if (!is.null(progress)) message(i, " of ", length(X), " ", progress, " done")
            value
        }))
    }

    if (.Platform$OS.type == "windows") {
        cl <- parallel::makeCluster(n.nodes)
        on.exit(parallel::stopCluster(cl))
        parallel::clusterCall(cl, loadNamespace, "apLCMS2")
        if (small.tasks) return(parallel::parLapply(cl, X, FUN))
        return(parallel::clusterApplyLB(cl, X, FUN))
    }

    # Workers cannot report to the main session before they finish, so they count finished tasks in a
    # small file and write the progress to the screen themselves
    counter <- tempfile()
    file.create(counter)
    on.exit(unlink(counter))
    worker <- function(x) {
        utils::capture.output(value <- suppressMessages(FUN(x)))
        if (!is.null(progress)) {
            cat("x", file = counter, append = TRUE)
            sink(type = "message")
            message(file.size(counter), " of ", length(X), " ", progress, " done")
        }
        # The result is wrapped in a list: a bare NULL then means that the worker was lost
        list(value)
    }
    results <- suppressWarnings(parallel::mclapply(X, worker, mc.cores = n.nodes, mc.preschedule = small.tasks))
    for (r in results) {
        if (inherits(r, "try-error")) stop("a parallel task failed: ", as.character(r), call. = FALSE)
        if (is.null(r)) stop("a parallel worker stopped before it finished, possibly because memory ran out. Try a smaller n.nodes.", call. = FALSE)
    }
    lapply(results, function(r) r[[1]])
}
