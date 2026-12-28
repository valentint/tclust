## Tests for the common principal axes constraint in tclust() (arguments cpc, cpcmajor)
## and for the internal routine tclust_restrcommonpc(), a port of FSDA's restrcommonpc.m.

library(tclust)

## ---- Helpers -----------------------------------------------------------------
expect_error <- function(expr, pattern) {
    msg <- tryCatch({ force(expr); NULL }, error = function(e) conditionMessage(e))
    if(is.null(msg))
        stop("expected an error matching '", pattern, "', but there was none")
    if(!grepl(pattern, msg, fixed = TRUE))
        stop("error message '", msg, "' does not contain '", pattern, "'")
    invisible(TRUE)
}
rot <- function(theta) matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), 2)
deg <- function(d) d * pi / 180
axis_angle <- function(e) (atan2(e[2], e[1]) * 180 / pi) %% 180           # angle of an undirected axis
major_angle <- function(S) axis_angle(eigen(S, symmetric = TRUE)$vectors[, 1])
angdiff <- function(a, b) { d <- abs(a - b) %% 180; pmin(d, 180 - d) }     # difference between two axes
## Number of eigenvectors of S1 which are also eigenvectors of S2
n_shared <- function(S1, S2, tol = 1e-6) {
    E1 <- eigen(S1, symmetric = TRUE)$vectors
    E2 <- eigen(S2, symmetric = TRUE)$vectors
    sum(apply(abs(crossprod(E1, E2)), 1, max) > 1 - tol)
}
rcpc <- tclust:::tclust_restrcommonpc

## ---- 1. restrcommonpc, default mode ----------------------------------------------
set.seed(1)
p <- 3; k <- 2
S <- array(0, c(p, p, k))
for(j in 1:k) { A <- matrix(rnorm(p * p), p); S[, , j] <- A %*% t(A) }
nj <- c(120, 80)

r <- rcpc(S, nj, ncomp = 1)
stopifnot(dim(r$U) == c(p, p, k), dim(r$Lambda) == c(p, k), length(r$margin) == k)
for(j in 1:k) {
    U <- r$U[, , j]
    stopifnot(isTRUE(all.equal(crossprod(U), diag(p))))                      # orthogonal
    Q <- t(U) %*% S[, , j] %*% U
    stopifnot(isTRUE(all.equal(r$Lambda[, j], diag(Q))))                     # variances along the axes
    stopifnot(max(abs(Q[2:p, 2:p][upper.tri(Q[2:p, 2:p])])) < 1e-8)          # free axes are eigenvectors
}
stopifnot(isTRUE(all.equal(r$U[, 1, 1], r$U[, 1, 2])))                       # common first axis
M <- (nj[1] * S[, , 1] + nj[2] * S[, , 2]) / sum(nj)
stopifnot(isTRUE(all.equal(abs(sum(eigen(M)$vectors[, 1] * r$U[, 1, 1])), 1))) # leading axis of pooled matrix
stopifnot(isTRUE(all.equal(abs(sum(r$u * r$U[, 1, 1])), 1)))

## two common axes
p4 <- 4
S4 <- array(0, c(p4, p4, 3))
for(j in 1:3) { A <- matrix(rnorm(p4 * p4), p4); S4[, , j] <- A %*% t(A) }
r2 <- rcpc(S4, c(50, 30, 20), ncomp = 2)
for(j in 2:3)
    stopifnot(isTRUE(all.equal(r2$U[, 1:2, 1], r2$U[, 1:2, j])))
stopifnot(length(r2$margin) == 0, length(r2$u) == 0)

## ---- 2. restrcommonpc, majoraxis mode, p = 2 (exact grid scan) ---------------------
## Group 1: major axis at 45 degrees; group 2: major axis at 110 degrees, smaller
S2 <- array(0, c(2, 2, 2))
S2[, , 1] <- matrix(c(1, 0.9, 0.9, 1), 2)
S2[, , 2] <- rot(deg(110)) %*% diag(c(0.2, 0.02)) %*% t(rot(deg(110)))
n2 <- c(600, 100)

## default mode: the common axis follows group 1 and is a minor axis of group 2
rd <- rcpc(S2, n2, 1)
stopifnot(!rd$feasible, rd$margin[1] > 0, rd$margin[2] < 0)
stopifnot(angdiff(axis_angle(rd$u), 45) < 10)

## majoraxis mode: the axis lies in the intersection (65, 90) of the two 90-degree arcs,
##  at the end nearest to group 1, which maximizes the pooled variance
rm <- rcpc(S2, n2, 1, majoraxis = TRUE)
stopifnot(rm$feasible, all(rm$margin >= 0))
a <- axis_angle(rm$u)
stopifnot(a > 64.9, a < 66)
for(j in 1:2)        # the common axis is now each group's major axis
    stopifnot(angdiff(major_angle(rm$U[, , j] %*% diag(rm$Lambda[, j]) %*% t(rm$U[, , j])), a) < 1e-6)

## three groups whose orientations span more than 90 degrees: no common major axis
S3 <- array(0, c(2, 2, 3))
for(j in 1:3)
    S3[, , j] <- rot(deg(60 * (j - 1))) %*% diag(c(1, 0.1)) %*% t(rot(deg(60 * (j - 1))))
r3 <- rcpc(S3, c(1, 1, 1), 1, majoraxis = TRUE)
stopifnot(!r3$feasible, min(r3$margin) < 0)

## majoraxis needs exactly one common axis
expect_error(rcpc(S, nj, 2, majoraxis = TRUE), "requires ncomp=1")

## ---- 3. restrcommonpc, majoraxis mode, p > 2 (heuristic search) ---------------------
set.seed(3)
S3d <- array(0, c(3, 3, 2))
R3 <- qr.Q(qr(matrix(rnorm(9), 3)))
S3d[, , 1] <- R3 %*% diag(c(4, 1, 0.5)) %*% t(R3)
S3d[, , 2] <- R3 %*% diag(c(2, 1.5, 0.2)) %*% t(R3)      # same axes, so feasible
set.seed(4); ra <- rcpc(S3d, c(100, 60), 1, majoraxis = TRUE)
set.seed(4); rb <- rcpc(S3d, c(100, 60), 1, majoraxis = TRUE)
stopifnot(identical(ra, rb))                               # reproducible with set.seed()
stopifnot(ra$feasible, all(ra$margin >= -1e-8))

## ---- 4. Argument checks in tclust() -------------------------------------------------
set.seed(5)
x2 <- rbind(MASS::mvrnorm(60, c(0, 0), diag(2)), MASS::mvrnorm(60, c(6, 6), diag(2)))
expect_error(tclust(x2, 2, cpc = 1, restr = "deter"), "restr=\"eigen\"")
expect_error(tclust(x2, 2, cpc = 1, restr = "GPCM", pars = "EEE"), "restr=\"eigen\"")
expect_error(tclust(x2, 2, cpc = 1, pars = "VVV"), "together with 'pars'")
expect_error(tclust(x2, 2, cpc = 2), "between 1 and p-1")
expect_error(tclust(x2[, 1, drop = FALSE], 2, cpc = 1), "between 1 and p-1")
expect_error(tclust(x2, 2, cpc = -1), "Parameter cpc")
expect_error(tclust(x2, 2, cpc = 0.5), "Parameter cpc")
expect_error(tclust(x2, 2, cpc = c(1, 1)), "Parameter cpc")
expect_error(tclust(x2, 2, cpc = NA), "Parameter cpc")
expect_error(tclust(x2, 2, cpcmajor = TRUE), "requires cpc=1")
expect_error(tclust(x2, 2, cpcmajor = NA), "Parameter cpcmajor")

## ---- 5. cpc = 0 is the default ------------------------------------------------------
for(opt in c("HARD", "MIXT")) {
    set.seed(6); a <- tclust(x2, 2, alpha = 0.05, nstart = 20, opt = opt)
    set.seed(6); b <- tclust(x2, 2, alpha = 0.05, nstart = 20, opt = opt, cpc = 0, cpcmajor = FALSE)
    stopifnot(identical(a, b))
}

## ---- 6. Example 1 of tclust_pcc.m: two groups with a common orientation ----------------
set.seed(2)
R2 <- rot(deg(49))
x <- rbind(MASS::mvrnorm(600, c(0, 0), matrix(c(1, 0.9, 0.9, 1), 2)),
           MASS::mvrnorm(100, c(5, 5), R2 %*% diag(c(0.285, 0.015)) %*% t(R2)),
           matrix(runif(20, -4, 6), ncol = 2),
           MASS::mvrnorm(15, c(9, -3), 0.3 * diag(2)))
set.seed(7)
c1 <- tclust(x, k = 2, alpha = 0.15, restr.fact = 1000, cpc = 1, nstart = 100)
stopifnot(c1$k == 2, c1$par$cpc == 1)
stopifnot(n_shared(c1$cov[, , 1], c1$cov[, , 2]) >= 1)
ang1 <- apply(c1$cov, 3, major_angle)
stopifnot(angdiff(ang1[1], ang1[2]) < 1e-6, angdiff(ang1[1], 45) < 10)

## the same with the mixture approach
set.seed(7)
c1m <- tclust(x, k = 2, alpha = 0.15, restr.fact = 1000, cpc = 1, nstart = 100, opt = "MIXT")
angm <- apply(c1m$cov, 3, major_angle)
stopifnot(angdiff(angm[1], angm[2]) < 1e-6)

## ---- 7. Example 2 of tclust_pcc.m: cpc versus cpc + cpcmajor -----------------------------
set.seed(2)
R2 <- rot(deg(110))
x <- rbind(MASS::mvrnorm(600, c(0, 0), matrix(c(1, 0.9, 0.9, 1), 2)),
           MASS::mvrnorm(100, c(4, -1), R2 %*% diag(c(0.2, 0.02)) %*% t(R2)),
           matrix(runif(20, -4, 7), ncol = 2),
           MASS::mvrnorm(15, c(9, -4), 0.3 * diag(2)))

## plain cpc = 1: the common axis is the minor axis of the smaller group
set.seed(8)
cp <- tclust(x, k = 2, alpha = 0.15, restr.fact = 1000, cpc = 1, nstart = 100)
stopifnot(n_shared(cp$cov[, , 1], cp$cov[, , 2]) >= 1)
angp <- apply(cp$cov, 3, major_angle)
stopifnot(angdiff(angp[1], angp[2]) > 80)

## cpcmajor = TRUE: the common axis is the major axis of both groups
set.seed(8)
cm <- tclust(x, k = 2, alpha = 0.15, restr.fact = 1000, cpc = 1, cpcmajor = TRUE, nstart = 100)
angc <- apply(cm$cov, 3, major_angle)
stopifnot(angdiff(angc[1], angc[2]) < 1e-6)
stopifnot(angc[1] > 50, angc[1] < 95)

## ---- 8. p > 2 ---------------------------------------------------------------------------
set.seed(9)
R4 <- qr.Q(qr(matrix(rnorm(16), 4)))
x4 <- rbind(MASS::mvrnorm(200, rep(0, 4), R4 %*% diag(c(6, 2, 1, 0.5)) %*% t(R4)),
            MASS::mvrnorm(150, c(8, 8, 0, 0), R4 %*% diag(c(4, 0.5, 2, 1)) %*% t(R4)),
            matrix(runif(40, -10, 15), ncol = 4))
set.seed(10)
c4 <- tclust(x4, k = 2, alpha = 0.1, restr.fact = 50, cpc = 2, nstart = 50)
stopifnot(n_shared(c4$cov[, , 1], c4$cov[, , 2]) >= 2)

set.seed(11)
c4m <- tclust(x4, k = 2, alpha = 0.1, restr.fact = 50, cpc = 1, cpcmajor = TRUE, nstart = 20)
e1 <- eigen(c4m$cov[, , 1], symmetric = TRUE)$vectors[, 1]
e2 <- eigen(c4m$cov[, , 2], symmetric = TRUE)$vectors[, 1]
stopifnot(abs(sum(e1 * e2)) > 1 - 1e-6)

cat("All cpc tests passed\n")
