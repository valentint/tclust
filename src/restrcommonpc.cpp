/**
 * Partial common principal components (PCPC) constraint for tclust.
 *
 * C++ port of restrcommonpc.m (FSDA toolbox). Given the k unconstrained
 * cluster scatter matrices of the current M-step, returns for every cluster
 * an orthogonal matrix of eigenvectors U(:,:,j) and its (not yet restricted)
 * eigenvalues Lambda(:,j), such that the first ncomp columns of U(:,:,j) are
 * identical for all clusters. The output replaces the per-cluster eig_sym()
 * decomposition in fRestr(); the eigenvalue restriction and the
 * reconstruction of the covariance matrices are unchanged.
 *
 *  - majoraxis = false: the common axes are the leading ncomp eigenvectors
 *      of the pooled matrix M = sum_j (n_j/n) Sigma_j.
 *  - majoraxis = true (ncomp = 1 only): the common axis must also be the major
 *      axis of every cluster. Exact grid scan for p = 2, heuristic search on
 *      the unit sphere for p > 2. If no such axis exists, the axis with the
 *      best worst-case margin is returned and feasible = false.
 *
 * Reference: Flury B.D. (1988), Common Principal Components and Related
 *      Multivariate Models, Wiley.
 */

#define ARMA_WARN_LEVEL 0

// [[Rcpp::depends(RcppArmadillo)]]
#include "tclust_types.h"
#include <Rcpp.h>

using namespace Rcpp;

// Largest eigenvalue of the symmetrised matrix A
static double max_eig_sym(const arma::mat& A)
{
    arma::mat As = 0.5 * (A + A.t());
    arma::vec ev = arma::eig_sym(As);
    return ev.max();
}

// Orthonormal basis (p x (p-1)) of the orthogonal complement of the vector u
static arma::mat complement_basis(const arma::vec& u)
{
    arma::mat ut = u.t();
    return arma::null(ut);
}

// Eigen-decomposition of a symmetric matrix with eigenvalues in decreasing
//  order (stable for ties, as sort(...,'descend') in MATLAB)
static void eig_sym_desc(const arma::mat& A, arma::vec& eigval, arma::mat& eigvec)
{
    arma::vec d;
    arma::mat V;
    arma::mat As = 0.5 * (A + A.t());
    arma::eig_sym(d, V, As);
    arma::uvec ord = arma::stable_sort_index(d, "descend");
    eigval = d.elem(ord);
    eigvec = V.cols(ord);
}

// Margin of cluster j along the unit vector u: variance along u minus the
//  largest variance among the directions orthogonal to u (columns of B)
static double margin_one(const arma::vec& u, const arma::mat& S, const arma::mat& B)
{
    double a = arma::as_scalar(u.t() * S * u);
    double b = max_eig_sym(B.t() * S * B);
    return a - b;
}

// Smallest margin over all clusters (minmargin() in restrcommonpc.m)
static double min_margin(arma::vec u, const arma::cube& Sigma)
{
    u = u / arma::norm(u);
    arma::mat B = complement_basis(u);
    double m = arma::datum::inf;
    for(arma::uword j = 0; j < Sigma.n_slices; j++)
        m = std::min(m, margin_one(u, Sigma.slice(j), B));
    return m;
}

// p = 2, majoraxis = true: exact scan of the angle of the common axis
//  over [0, pi) (majoraxis2D() in restrcommonpc.m)
static void majoraxis2D(const arma::cube& Sigma, const arma::vec& w, int ngrid,
                        arma::vec& u, arma::vec& margin, bool& feasible)
{
    int k = Sigma.n_slices;
    arma::mat marginmat(ngrid, k);
    arma::vec objvec(ngrid);

    for(int idx = 0; idx < ngrid; idx++) {
        double phi = M_PI * (double)idx / (double)ngrid;
        arma::vec uu = {std::cos(phi), std::sin(phi)};
        arma::vec ww = {-std::sin(phi), std::cos(phi)};
        double s = 0.0;
        for(int j = 0; j < k; j++) {
            const arma::mat& Sj = Sigma.slice(j);
            double a = arma::as_scalar(uu.t() * Sj * uu);
            double b = arma::as_scalar(ww.t() * Sj * ww);
            marginmat(idx, j) = a - b;
            s += w(j) * a;
        }
        objvec(idx) = s;
    }

    // First maximum, as max() in MATLAB
    int bestidx = -1;
    double best = -arma::datum::inf;
    for(int idx = 0; idx < ngrid; idx++) {
        if(marginmat.row(idx).min() >= 0 && objvec(idx) > best) {
            best = objvec(idx);
            bestidx = idx;
        }
    }
    feasible = bestidx >= 0;
    if(!feasible) {
        for(int idx = 0; idx < ngrid; idx++) {
            double worst = marginmat.row(idx).min();
            if(worst > best) {
                best = worst;
                bestidx = idx;
            }
        }
    }

    double phistar = M_PI * (double)bestidx / (double)ngrid;
    u = {std::cos(phistar), std::sin(phistar)};
    margin = marginmat.row(bestidx).t();
}

// p > 2, majoraxis = true: heuristic search on the unit sphere, seeded with
//  each cluster's leading eigenvector and the pooled direction
//  (majoraxisND() in restrcommonpc.m). Random directions are drawn with R's
//  RNG, so results are reproducible with set.seed().
static void majoraxisND(const arma::cube& Sigma, const arma::vec& w, int niter,
                        arma::vec& u, arma::vec& margin, bool& feasible)
{
    int v = Sigma.n_rows;
    int k = Sigma.n_slices;

    arma::mat cands(v, k + 1);
    arma::mat M(v, v, arma::fill::zeros);
    for(int j = 0; j < k; j++) {
        arma::vec dj;
        arma::mat Vj;
        eig_sym_desc(Sigma.slice(j), dj, Vj);
        cands.col(j) = Vj.col(0);
        M += w(j) * Sigma.slice(j);
    }
    M = 0.5 * (M + M.t());
    arma::vec dM;
    arma::mat VM;
    eig_sym_desc(M, dM, VM);
    cands.col(k) = VM.col(0);

    double bestval = -arma::datum::inf;
    arma::vec bestu = cands.col(0);
    for(int c = 0; c < k + 1; c++) {
        double val = min_margin(cands.col(c), Sigma);
        if(val > bestval) {
            bestval = val;
            bestu = cands.col(c);
        }
    }

    u = bestu / arma::norm(bestu);
    double step = 0.2;
    for(int it = 0; it < niter; it++) {
        bool improved = false;
        for(int trial = 0; trial < 2 * v; trial++) {
            arma::vec d(v);
            for(int i = 0; i < v; i++)
                d(i) = R::norm_rand();
            d = d - arma::as_scalar(d.t() * u) * u;
            double nd = arma::norm(d);
            if(nd < arma::datum::eps)
                continue;
            d = d / nd;
            arma::vec utry = u + step * d;
            utry = utry / arma::norm(utry);
            double val = min_margin(utry, Sigma);
            if(val > bestval + 1e-10) {
                bestval = val;
                u = utry;
                improved = true;
            }
        }
        if(!improved) {
            step = step / 2;
            if(step < 1e-6)
                break;
        }
    }

    arma::mat B = complement_basis(u);
    margin.set_size(k);
    for(int j = 0; j < k; j++)
        margin(j) = margin_one(u, Sigma.slice(j), B);
    feasible = margin.min() >= -1e-8;
}

/**
 * Common principal axes constraint (see the file header).
 *
 * @param Sigma: p x p x k cube of unconstrained scatter matrices.
 * @param niini: cluster sizes (sums of posteriors for MIXT), trimmed units excluded.
 * @param ncomp: number of common axes, 1 <= ncomp <= p-1.
 * @param majoraxis: require the (single) common axis to be every cluster's major axis.
 * @param U, Lambda: output eigenvectors (p x p x k) and eigenvalues (p x k).
 * @param feasible, margin, ucommon: diagnostics, as info in restrcommonpc.m.
 * @param ngrid: grid size for p = 2 and majoraxis = true.
 * @param niter: refinement rounds for p > 2 and majoraxis = true.
 */
void restrcommonpc(const arma::cube& Sigma, const arma::vec& niini, int ncomp, bool majoraxis,
                   arma::cube& U, arma::mat& Lambda,
                   bool& feasible, arma::vec& margin, arma::vec& ucommon,
                   int ngrid, int niter)
{
    int v = Sigma.n_rows;
    int k = Sigma.n_slices;

    if(ncomp < 1)
        ncomp = 1;
    if(ncomp > v - 1)
        ncomp = v - 1;
    if(majoraxis && ncomp != 1)
        Rcpp::stop("majoraxis=TRUE requires ncomp=1: the major axis only has meaning for a single shared direction.");

    double sumnini = arma::accu(niini);
    arma::vec w(k);
    if(sumnini > 0)
        w = niini / sumnini;
    else
        w.fill(1.0 / k);

    // Pooled, trimming-weighted scatter matrix; empty clusters do not contribute
    arma::mat M(v, v, arma::fill::zeros);
    for(int j = 0; j < k; j++) {
        if(niini(j) > 0)
            M += w(j) * Sigma.slice(j);
    }
    M = 0.5 * (M + M.t());

    arma::mat Ucommon, B;
    margin.reset();
    if(majoraxis) {
        arma::vec u;
        if(v == 2)
            majoraxis2D(Sigma, w, ngrid, u, margin, feasible);
        else
            majoraxisND(Sigma, w, niter, u, margin, feasible);
        Ucommon = u;
        B = complement_basis(u);
    } else {
        // Leading ncomp eigenvectors of the pooled matrix
        arma::vec dM;
        arma::mat Vall;
        eig_sym_desc(M, dM, Vall);
        Ucommon = Vall.cols(0, ncomp - 1);
        B = Vall.cols(ncomp, v - 1);
        feasible = true;
        if(ncomp == 1) {
            // Diagnostic only: is the common axis every cluster's own major axis?
            arma::vec uc = Ucommon.col(0);
            margin.set_size(k);
            for(int j = 0; j < k; j++) {
                arma::mat Sj = 0.5 * (Sigma.slice(j) + Sigma.slice(j).t());
                margin(j) = margin_one(uc, Sj, B);
            }
            feasible = margin.min() >= -1e-8;
        }
    }

    U.set_size(v, v, k);
    Lambda.set_size(v, k);
    for(int j = 0; j < k; j++) {
        arma::mat Sj = 0.5 * (Sigma.slice(j) + Sigma.slice(j).t());

        // Variance of cluster j along each common axis
        arma::vec lamShared = arma::diagvec(arma::mat(Ucommon.t() * Sj * Ucommon));

        // Free axes: eigenvectors of Sj restricted to the complement
        arma::vec dj;
        arma::mat Wj;
        eig_sym_desc(B.t() * Sj * B, dj, Wj);
        arma::mat Uresidual = B * Wj;

        U.slice(j) = arma::join_rows(Ucommon, Uresidual);
        Lambda.col(j) = arma::join_cols(lamShared, dj);
    }

    if(ncomp == 1)
        ucommon = Ucommon.col(0);
    else
        ucommon.reset();
}

// Internal function exposing the common principal axes constraint, used for testing.
// @name tclust_restrcommonpc
// @param Sigma array p x p x k of scatter matrices.
// @param niini vector of length k with the cluster sizes.
// @param ncomp number of common axes (1 <= ncomp <= p-1).
// @param majoraxis logical, require the common axis to be each cluster's major axis (ncomp=1 only).
// @param ngrid grid size used when p=2 and majoraxis=TRUE.
// @param niter number of refinement rounds used when p>2 and majoraxis=TRUE.
// @return a list with U (p x p x k), Lambda (p x k), feasible, margin and u.
// [[Rcpp::export]]
Rcpp::List tclust_restrcommonpc(arma::cube Sigma, arma::vec niini, int ncomp = 1,
                                bool majoraxis = false, int ngrid = 4000, int niter = 200)
{
    if(Sigma.n_slices != niini.n_elem)
        Rcpp::stop("The length of 'niini' must equal the number of matrices in 'Sigma'.");
    if(Sigma.n_rows < 2 || Sigma.n_rows != Sigma.n_cols)
        Rcpp::stop("'Sigma' must contain square matrices with at least 2 rows.");

    arma::cube U;
    arma::mat Lambda;
    bool feasible;
    arma::vec margin, u;
    restrcommonpc(Sigma, niini, ncomp, majoraxis, U, Lambda, feasible, margin, u, ngrid, niter);

    return Rcpp::List::create(
        _["U"] = U,
        _["Lambda"] = Lambda,
        _["feasible"] = feasible,
        _["margin"] = margin,
        _["u"] = u);
}
