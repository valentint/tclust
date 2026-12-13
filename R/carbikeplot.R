#' Car-bike plot of the best relevant clustering solutions
#'
#' @description
#' Takes the output of \code{\link{tclustICsol}} (an object containing the
#' best relevant solutions) and produces the car-bike plot, a concise summary
#' of those solutions. The horizontal axis shows the restriction factor
#' \eqn{c} (or the trimming level \eqn{\alpha}) and the vertical axis the
#' number of groups \eqn{k}.
#'
#' For each solution a rectangle (the "car") is drawn over the interval of
#' values of \eqn{c} (\eqn{\alpha}) for which the solution is best and stable,
#' and a horizontal line departs from the rectangle over the values for which
#' the solution is only stable. At the best value of \eqn{c} (\eqn{\alpha})
#' for the solution a circle shows two numbers: the rank of the solution
#' among the non-spurious solutions and its rank among all solutions,
#' spurious ones included.
#'
#' The first best solutions (generally 2 or 3) are usually best and stable for
#' many values of \eqn{c} and therefore have large rectangles, often with
#' horizontal lines departing from them ("cars"). Local minor solutions,
#' associated with particular values of \eqn{c} (\eqn{\alpha}) and \eqn{k},
#' usually have no rectangle or line and appear as circles only ("bikes").
#' Rectangles are coloured from cyan (smallest area) to blue (largest area).
#'
#' If \code{obj} contains several information criteria, the solutions are
#' taken from \code{CLACLAbs}, then \code{MIXMIXbs}, then \code{MIXCLAbs},
#' whichever is found first.
#'
#' @param obj An object of class \code{"tclustICsol"}, as returned by
#'   \code{\link{tclustICsol}}.
#' @param SpuriousSolutions Logical. Whether spurious solutions are included
#'   in the plot. Default \code{FALSE}.
#' @param minCarHeight Minimum height of the rectangles, a number in the open
#'   interval (0, 1). Default \code{0.1}.
#'
#' @return Invisibly, a matrix with one row per best solution
#'   (\code{nrow(obj$CLACLAbs)}, \code{nrow(obj$MIXMIXbs)} or
#'   \code{nrow(obj$MIXCLAbs)}) and two columns: \code{k}, the number of groups
#'   of the solution, and \code{area}, the area of its "car" rectangle. The
#'   bigger the area, the better the solution in terms of relevance and
#'   stability; this rule of thumb can be used to select the optimal solutions
#'   in a semi-automatic way. Solutions that are not drawn (spurious
#'   solutions when \code{SpuriousSolutions = FALSE}) have area 0.
#'
#' @references
#' Cerioli, A., Garcia-Escudero, L.A., Mayo-Iscar, A. and Riani, M. (2018).
#' Finding the number of groups in model-based clustering via constrained
#' likelihoods. \emph{Journal of Computational and Graphical Statistics},
#' 27(2), 404--416. \doi{10.1080/10618600.2017.1390469}
#'
#' @seealso \code{\link{tclustIC}}, \code{\link{tclustICsol}},
#'   \code{\link{tclust}}
#'
#' @examples
#' \donttest{
#' data(geyser2)
#' out <- tclustIC(geyser2, whichIC = "MIXMIX", alpha = 0.1)
#' sol <- tclustICsol(out, whichIC = "MIXMIX", nsol = 6)
#' area <- carbikeplot(sol)
#' area
#' }
#'
#' @export
#' @importFrom graphics plot.new plot.window axis box title text polygon segments par
#' @importFrom grDevices rgb
carbikeplot <- function(obj, SpuriousSolutions = FALSE, minCarHeight = 0.1)
{
    if(!inherits(obj, "tclustICsol"))
        stop("First input argument must be an object of class 'tclustICsol'.")
    if(!is.logical(SpuriousSolutions) || length(SpuriousSolutions) != 1L ||
       is.na(SpuriousSolutions))
        stop("'SpuriousSolutions' must be TRUE or FALSE.")
    if(!is.numeric(minCarHeight) || length(minCarHeight) != 1L ||
       is.na(minCarHeight) || minCarHeight <= 0 || minCarHeight >= 1)
        stop("'minCarHeight' must be a number in the interval (0, 1).")

    ## Values of k, c and alpha that have been considered
    kk <- obj$kk
    cc <- as.vector(obj$cc)
    alpha <- as.vector(obj$alpha)

    ## Best solutions (list-matrix with columns k, c, c (uniformly better),
    ## c (stable), Solution)
    ICbs <- if(!is.null(obj$CLACLAbs)) obj$CLACLAbs
            else if(!is.null(obj$MIXMIXbs)) obj$MIXMIXbs
            else if(!is.null(obj$MIXCLAbs)) obj$MIXCLAbs
            else stop("Input object must contain one of the components ",
                      "'MIXMIXbs', 'MIXCLAbs' or 'CLACLAbs'.")

    if(length(cc) > 1L && length(alpha) == 1L) {
        cloop <- TRUE
        cORalpha <- cc
    } else if(length(cc) == 1L && length(alpha) > 1L) {
        cloop <- FALSE
        cORalpha <- sort(alpha)
    } else
        stop("Exactly one of 'cc' and 'alpha' must have length greater than one.")

    lcc <- length(cORalpha)
    ngroups <- max(kk)
    numsol <- nrow(ICbs)

    ## Position of a value of c (alpha) on the grid cORalpha
    ## (MATLAB: find(cORalpha == v)), with a tolerance for floating point.
    posOf <- function(v) {
        d <- abs(cORalpha - v)
        j <- which.min(d)
        if(length(j) == 0L || d[j] > sqrt(.Machine$double.eps) * max(1, abs(v)))
            stop("Value ", format(v), " is not among the values of ",
                 if(cloop) "'cc'" else "'alpha'", " of the input object.")
        j
    }

    isTrue <- vapply(seq_len(numsol),
                     function(i) identical(as.character(ICbs[[i, 5]]), "true"),
                     logical(1))
    ksol <- vapply(seq_len(numsol), function(i) as.numeric(ICbs[[i, 1]]), numeric(1))

    ## First pass: geometry and area of every solution to be drawn
    area <- numeric(numsol)
    geom <- vector("list", numsol)
    for(i in seq_len(numsol)) {
        if(!(isTrue[i] || SpuriousSolutions))
            next

        kbest <- ksol[i]
        cbest <- posOf(ICbs[[i, 2]])

        cbetter <- ICbs[[i, 3]]
        if(length(cbetter) == 0L) {
            minindc <- maxindc <- cbest
        } else {
            minindc <- posOf(min(cbetter))
            maxindc <- posOf(max(cbetter))
        }

        cstable <- ICbs[[i, 4]]
        if(length(cstable) == 0L) {
            minindstablec <- maxindstablec <- cbest
        } else {
            minindstablec <- posOf(min(cstable))
            maxindstablec <- posOf(max(cstable))
        }

        hcar <- 0.5 * (1 - min(1 - minCarHeight, i / numsol))
        area[i] <- ((maxindc - minindc) * hcar) / (numsol * maxindc)

        geom[[i]] <- list(kbest = kbest, cbest = cbest,
                          minindc = minindc, maxindc = maxindc, hcar = hcar,
                          minl = min(minindc, minindstablec),
                          maxl = max(maxindc, maxindstablec),
                          label = paste0(sum(isTrue[seq_len(i)]), ",", i))
    }

    ## Colours of the cars: rescale |area| to [1, 0] (FSDA rescaleFS(x, 1, 0)),
    ## so the largest area is blue rgb(0, 0, 1) and the smallest cyan rgb(0, 1, 1).
    ## Cars with zero area stay white.
    A <- abs(area)
    rng <- range(A)
    if(rng[2] > rng[1])
        A <- 1 - (A - rng[1]) / (rng[2] - rng[1])
    A <- pmin(pmax(A, 0), 1)
    carcol <- ifelse(area > 0, rgb(0, A, 1), "white")

    ## Set up the plot
    rotate <- lcc > 5
    op <- par(mar = c(if(rotate) 6.5 else 5, 5, 2, 2) + 0.1)
    on.exit(par(op))

    plot.new()
    plot.window(xlim = if(cloop) c(0, lcc + 1) else c(lcc + 1, 0),
                ylim = c(0, ngroups + 1), xaxs = "i", yaxs = "i")
    box()
    axis(2, at = 0:ngroups, las = 1, cex.axis = 1.2)

    xlab <- paste0(if(cloop) "c=" else "\u03b1=",
                   format(cORalpha, trim = TRUE, drop0trailing = TRUE))
    if(rotate) {
        axis(1, at = seq_len(lcc), labels = FALSE)
        text(seq_len(lcc), par("usr")[3] - 0.04 * (ngroups + 1), labels = xlab,
             srt = 45, adj = c(1, 1), xpd = TRUE, cex = 1.1)
    } else {
        axis(1, at = seq_len(lcc), labels = xlab, cex.axis = 1.2)
    }
    title(xlab = if(cloop) "Restriction factor c" else expression("Trimming level " * alpha),
          line = if(rotate) 5 else 3, cex.lab = 1.3)
    title(ylab = "Number of groups k", line = 3, cex.lab = 1.3)

    ## Second pass: draw cars, circles, stability lines and labels
    for(i in seq_len(numsol)) {
        g <- geom[[i]]
        if(is.null(g))
            next

        .roundrect(g$minindc, g$kbest, g$maxindc - g$minindc, g$hcar,
                   col = carcol[i], curvature = 0.2)
        .ellipse(g$cbest, g$kbest + 0.25, 0.25, 0.25, col = "white")
        segments(g$minl, g$kbest, g$maxl, g$kbest)
        text(g$cbest, g$kbest + 0.25, g$label, cex = 1.1)
    }

    invisible(cbind(k = ksol, area = area))
}

## Rectangle with rounded corners, as MATLAB rectangle(..., 'Curvature', [cv cv]):
## the corner radii are cv * w / 2 horizontally and cv * h / 2 vertically.
.roundrect <- function(x, y, w, h, col = "white", border = "black",
                       curvature = 0.2, n = 12)
{
    rx <- curvature * w / 2
    ry <- curvature * h / 2
    if(rx <= 0 || ry <= 0) {
        polygon(c(x, x + w, x + w, x), c(y, y, y + h, y + h),
                col = col, border = border)
        return(invisible(NULL))
    }
    th <- seq(0, pi / 2, length.out = n)
    xs <- c(x + w - rx + rx * cos(th),            # top right
            x + rx + rx * cos(th + pi / 2),       # top left
            x + rx + rx * cos(th + pi),           # bottom left
            x + w - rx + rx * cos(th + 3 * pi / 2)) # bottom right
    ys <- c(y + h - ry + ry * sin(th),
            y + h - ry + ry * sin(th + pi / 2),
            y + ry + ry * sin(th + pi),
            y + ry + ry * sin(th + 3 * pi / 2))
    polygon(xs, ys, col = col, border = border)
    invisible(NULL)
}

## Ellipse in user coordinates (MATLAB rectangle with 'Curvature', [1 1])
.ellipse <- function(xc, yc, rx, ry, col = "white", border = "black", n = 60)
{
    th <- seq(0, 2 * pi, length.out = n)
    polygon(xc + rx * cos(th), yc + ry * sin(th), col = col, border = border)
    invisible(NULL)
}
