// The loop in dual quaternions: the two cases that need less than the eight equations of a group of three joints.
// Included by ufca_ik.cpp inside its namespace, after the solver's own routines.
//
//   group_solve       a set whose three eliminated joints are a special group (their axes pass through one point or are all
//                     parallel: their poses fill a four-dimensional linear space).  The pose of the three kept joints must lie
//                     in that space: four equations of degree 1, a 4 x 4 problem in the half angle of the middle kept joint.
//   dixon_set_roots   a pair of neighbouring joints with skew axes is eliminated linearly: four equations of degree 1 in the
//                     four other joints.  One of these is hidden; the Dixon matrix of the three others is 6 x 6 of degree 4
//                     in the hidden unknown, and its roots other than the eight at x = +-i, which belong to no solution, are
//                     the eigenvalues of a 16 x 16 matrix.
//   dixon_read        at a root, the three other angles from the null vectors of the Dixon matrix (one solution, or two that
//                     share the root) and the eliminated pair
//                     from the coordinates of the left side in the span of the pair: linear, without iteration.
#include "dq_dixon_table.h"

// The axes of two neighbouring joints, the z axis before a link G and the z axis after it: 0 skew, 1 meeting, 2 parallel,
// 3 on one line.
inline int link_kind(const double* G) {
    const double cx = -G[6], cy = G[2], c2 = cx * cx + cy * cy;
    if (c2 < 1e-18) return G[3] * G[3] + G[7] * G[7] < 1e-18 ? 3 : 2;
    const double d = cx * G[3] + cy * G[7], len = std::sqrt(G[3] * G[3] + G[7] * G[7] + G[11] * G[11]);
    return std::fabs(d) < 1e-9 * std::max(1.0, len) ? 1 : 0;
}

// Orthonormal vectors of R^8 that span the n given ones (the largest remaining first, each orthogonalized twice).
// Returns their number, the rank within the relative tolerance tol.
inline int span8(const double (*v)[8], int n, double (*basis)[8], double tol = 1e-9) {
    double a[16][8], n2[16], top = 0; int r = 0;
    for (int i = 0; i < n; i++) { double s = 0; for (int c = 0; c < 8; c++) { a[i][c] = v[i][c]; s += a[i][c] * a[i][c]; } n2[i] = s; }
    while (r < 8) {
        int p = 0; for (int i = 1; i < n; i++) if (n2[i] > n2[p]) p = i;
        if (r == 0) top = n2[p];
        if (top == 0 || !(n2[p] > tol * tol * top)) break;
        double* b = basis[r];
        for (int c = 0; c < 8; c++) b[c] = a[p][c];
        for (int pass = 0; pass < 2; pass++) for (int j = 0; j < r; j++) {
            double d = 0; for (int c = 0; c < 8; c++) d += b[c] * basis[j][c];
            for (int c = 0; c < 8; c++) b[c] -= d * basis[j][c];
        }
        double s = 0; for (int c = 0; c < 8; c++) s += b[c] * b[c];
        n2[p] = 0;
        if (!(s > tol * tol * top)) continue;
        s = 1 / std::sqrt(s); for (int c = 0; c < 8; c++) b[c] *= s;
        r++;
        for (int i = 0; i < n; i++) if (n2[i] > 0) {
            double d = 0, w = 0; for (int c = 0; c < 8; c++) d += a[i][c] * b[c];
            for (int c = 0; c < 8; c++) { a[i][c] -= d * b[c]; w += a[i][c] * a[i][c]; }
            n2[i] = w;
        }
    }
    return r;
}

// 8 - r orthonormal vectors orthogonal to the r orthonormal vectors in basis.
inline int complement8(const double (*basis)[8], int r, double (*comp)[8]) {
    double e[8][8];
    for (int i = 0; i < 8; i++) {
        for (int c = 0; c < 8; c++) e[i][c] = i == c;
        for (int pass = 0; pass < 2; pass++) for (int j = 0; j < r; j++) {
            double d = 0; for (int c = 0; c < 8; c++) d += e[i][c] * basis[j][c];
            for (int c = 0; c < 8; c++) e[i][c] -= d * basis[j][c];
        }
    }
    return span8(e, 8, comp, 1e-6);
}

// The eight dual quaternions  e'_d g1* e'_e g6* e'_f  (index 4d + 2e + f, e' = 1 or -k): what the joints 2, 1, 6 of a loop can
// make, up to the fixed factors g2* on the left and g5* on the right.
inline void group_poses(const double* g1, const double* g6, double out[8][8]) {
    double c1[8], c6[8], q[2][8], r[8];
    dq_conj(g1, c1); dq_conj(g6, c6);
    std::memcpy(q[0], c6, sizeof q[0]); dq_kright(c6, -1, q[1]);
    for (int e = 0; e < 2; e++) for (int f = 0; f < 2; f++) {
        if (e) dq_kleft(q[f], -1, r); else std::memcpy(r, q[f], sizeof r);
        dqmul(c1, r, out[2 * e + f]); dq_kleft(out[2 * e + f], -1, out[4 + 2 * e + f]);
    }
}

// The mutual moment of the two axes that a link joins: (z x w) . t, the distance of the axes times the sine of their angle.
inline double link_moment(const double* G) { return std::fabs(-G[6] * G[3] + G[2] * G[7]); }

// How far three neighbouring joints are from a special group: the size of the fifth direction of their eight poses relative
// to the first (0 for a special group, whose poses span four dimensions).  g6: the link between the first two joints, g1:
// between the last two.
inline double group_measure(const double* g1, const double* g6) {
    double a[8][8], n2[8], top = 0; group_poses(g1, g6, a);
    for (int i = 0; i < 8; i++) { double s = 0; for (int c = 0; c < 8; c++) s += a[i][c] * a[i][c]; n2[i] = s; }
    for (int r = 0; r < 4; r++) {
        int p = 0; for (int i = 1; i < 8; i++) if (n2[i] > n2[p]) p = i;
        if (r == 0) top = n2[p];
        if (!(n2[p] > 0)) return 0;
        const double inv = 1 / std::sqrt(n2[p]); double b[8];
        for (int c = 0; c < 8; c++) b[c] = a[p][c] * inv;
        n2[p] = -1;
        for (int i = 0; i < 8; i++) if (n2[i] >= 0) {
            double d = 0, w = 0; for (int c = 0; c < 8; c++) d += a[i][c] * b[c];
            for (int c = 0; c < 8; c++) { a[i][c] -= d * b[c]; w += a[i][c] * a[i][c]; }
            n2[i] = w;
        }
    }
    double m = 0; for (int i = 0; i < 8; i++) m = std::max(m, n2[i]);
    return std::sqrt(m / top);
}

// Whether the three eliminated joints of a set are a special group: their eight poses span exactly four dimensions.
inline bool group_special(const double* g1, const double* g6) {
    double P[8][8], b[8][8]; group_poses(g1, g6, P); return span8(P, 8, b) == 4;
}

// The set in ch has a special group.  With N the complement of the span of the group and the kept joints 3, 4, 5,
//     N ( g2 z3 g3 z4 g4 z5 g5 ) = 0 :   four equations, linear in (cos, sin) of half of each kept angle.
// With the middle angle hidden,  K(q4) m = 0,  K = K0 cos(q4/2) + K1 sin(q4/2)  4 x 4,  m = (c3 c5, c3 s5, s3 c5, s3 s5).
// The roots are at most four; the outer angles come from the null vector, which is a product (two solutions that share the
// hidden angle are the two products in a null space of dimension two), and the eliminated joints from complete().
// Anything uncertain rejects the result: returns the number of solutions in Qout, -1 if the result is rejected, -2 if the
// group is not special.
int group_solve(const Robot& rb, const double* T, const Chain& ch, double* Qout, int* nroots, int* ncand, int* degree) {
    double P[8][8], basis[8][8], N[8][8];
    group_poses(ch.g[0], ch.g[5], P);
    if (span8(P, 8, basis) != 4 || complement8(basis, 4, N) != 4) return -2;
    double Aq[2][8], Bq[2][8], t8[8], Lp[8], K0[16], K1[16];
    dqmul(ch.g[1], ch.g[2], Aq[0]); dq_kright(ch.g[1], 1, t8); dqmul(t8, ch.g[2], Aq[1]);       // g2 e_a g3
    dqmul(ch.g[3], ch.g[4], Bq[0]); dq_kright(ch.g[3], 1, t8); dqmul(t8, ch.g[4], Bq[1]);       // g4 e_c g5
    for (int a = 0; a < 2; a++) for (int c = 0; c < 2; c++) for (int b = 0; b < 2; b++) {
        if (b) { dq_kright(Aq[a], 1, t8); dqmul(t8, Bq[c], Lp); } else dqmul(Aq[a], Bq[c], Lp);
        double* K = b ? K1 : K0;
        for (int j = 0; j < 4; j++) { double s = 0; for (int n = 0; n < 8; n++) s += N[j][n] * Lp[n]; K[4 * j + 2 * a + c] = s; }
    }
    // K(q* + 2 psi) = A cos(psi) + B sin(psi),  A = K(q*),  B = K(q* + pi):  tan(psi) = -eig(B^-1 A)
    double best = 1e300, bq = 0, bM[16];
    for (int t = 0; t < 4; t++) {
        const double c = std::cos(DELTAS[t] / 2), s = std::sin(DELTAS[t] / 2); double B[16], X[32];
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {
            B[4 * i + j] = -K0[4 * i + j] * s + K1[4 * i + j] * c; X[8 * i + j] = K0[4 * i + j] * c + K1[4 * i + j] * s; X[8 * i + 4 + j] = i == j;
        }
        const double cn = solve_cond(B, 4, X, 4);
        if (cn < best) { best = cn; bq = DELTAS[t]; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) bM[4 * i + j] = -X[8 * i + j]; }
        if (cn < 1e3) break;
    }
    if (!(best <= 1e7)) return -1;
    double wr[4], wi[4];
    balanc(bM, 4); elmhes(bM, 4);
    if (!hqr(bM, 4, wr, wi)) return -1;
    const double slack = 4 * best * std::sqrt(std::numeric_limits<double>::epsilon());
    double th[4]; int n4 = 0, at_i = 0;
    for (int i = 0; i < 4; i++) {
        const double im = 2 * std::fabs(wi[i]) / (1 + wr[i] * wr[i] + wi[i] * wi[i]);
        if (std::fabs(wr[i]) < 1e-6 && std::fabs(std::fabs(wi[i]) - 1) < 1e-6) at_i++;          // the half-angle tangent +-i: no solution
        if (im <= ROOT_TOL) th[n4++] = wrap(bq + 2 * std::atan(wr[i]));
        else if (im <= ROOT_TOL + slack) return -1;                                             // real or not: undecided
    }
    for (int i = 1; i < n4; i++) { const double v = th[i]; int j = i; while (j > 0 && th[j - 1] > v) { th[j] = th[j - 1]; j--; } th[j] = v; }   // ascending
    if (n4 > 1 && th[0] + 2 * PI - th[n4 - 1] <= 1e-9) {                                        // two roots across the cut at pi: made neighbours
        const double last = th[n4 - 1] - 2 * PI; for (int i = n4 - 1; i > 0; i--) th[i] = th[i - 1]; th[0] = last;
    }
    *nroots = n4; *degree = at_i >= 2 ? 2 : 4;
    double cand[64 * 6]; int nc = 0; bool cont = false;
    for (int r = 0; r < n4;) {
        // Roots closer than 1e-9 are one root.  Two solutions can share it: the matrix then has a null space of dimension two,
        // and the products in it are the two roots of a quadratic.  Three or more, or a null space of another dimension than
        // the number of roots, is rejected.
        int e = r + 1; while (e < n4 && th[e] - th[e - 1] <= 1e-9) e++;
        const int mult = e - r, rank = 4 - mult;
        if (mult > 2) return -1;
        const double tq = mult == 2 ? 0.5 * (th[r] + th[r + 1]) : th[r];
        const double c = std::cos(tq / 2), s = std::sin(tq / 2);
        double U[4][4], piv0 = 0; int cp[4] = {0, 1, 2, 3};
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) U[i][j] = K0[4 * i + j] * c + K1[4 * i + j] * s;
        for (int k = 0; k < rank; k++) {                                                        // complete pivoting
            int pi = k, pj = k; double big = 0;
            for (int i = k; i < 4; i++) for (int j = k; j < 4; j++) if (std::fabs(U[i][j]) > big) { big = std::fabs(U[i][j]); pi = i; pj = j; }
            if (k == 0) piv0 = big;
            if (!(big > 1e-7 * piv0) || piv0 == 0) return -1;                    // more solutions share this angle than it has roots
            if (pi != k) for (int j = 0; j < 4; j++) std::swap(U[k][j], U[pi][j]);
            if (pj != k) { for (int i = 0; i < 4; i++) std::swap(U[i][k], U[i][pj]); std::swap(cp[k], cp[pj]); }
            for (int i = k + 1; i < 4; i++) { const double f = U[i][k] / U[k][k]; for (int j = k; j < 4; j++) U[i][j] -= f * U[k][j]; }
        }
        double left = 0;                                                                        // what is left vanishes at an accurate root
        for (int i = rank; i < 4; i++) for (int j = rank; j < 4; j++) left = std::max(left, std::fabs(U[i][j]));
        if (!(left < 1e-6 * piv0)) return -1;
        double nv[2][4], ms[2][4]; int nm = 0;
        for (int v = 0; v < mult; v++) {                                                        // a basis of the null space
            double x[4];
            for (int k = rank; k < 4; k++) x[k] = k - rank == v;
            for (int k = rank - 1; k >= 0; k--) { double sum = 0; for (int j = k + 1; j < 4; j++) sum += U[k][j] * x[j]; x[k] = -sum / U[k][k]; }
            for (int k = 0; k < 4; k++) nv[v][cp[k]] = x[k];
        }
        const double* p = nv[0];
        const double pp = p[0] * p[0] + p[1] * p[1] + p[2] * p[2] + p[3] * p[3], dp = p[0] * p[3] - p[1] * p[2];
        if (mult == 1) {
            if (!(std::fabs(dp) < 1e-6 * pp)) return -1;                         // not a product
            std::memcpy(ms[0], p, sizeof ms[0]); nm = 1;
        } else {
            // alpha p + beta q is a product:  dp alpha^2 + b alpha beta + dq beta^2 = 0
            const double* q = nv[1];
            const double qq = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3], dq = q[0] * q[3] - q[1] * q[2];
            const double b = p[0] * q[3] + q[0] * p[3] - p[1] * q[2] - q[1] * p[2], disc = b * b - 4 * dp * dq;
            if (std::fabs(disc) <= 1e-10 * pp * qq) return -1;                   // the two products coincide or nearly
            if (disc > 0) {
                const double w = -0.5 * (b + (b >= 0 ? std::sqrt(disc) : -std::sqrt(disc)));
                for (int k = 0; k < 4; k++) { ms[0][k] = w * p[k] + dp * q[k]; ms[1][k] = dq * p[k] + w * q[k]; }
                nm = 2;
            }
        }
        for (int v = 0; v < nm; v++) {
            const double* m = ms[v];
            const double* u3 = m[0] * m[0] + m[2] * m[2] >= m[1] * m[1] + m[3] * m[3] ? m : m + 1;   // (c3, s3) times c5 or s5: entries 0, 2 or 1, 3
            const double t3 = 2 * std::atan2(u3[2], u3[0]);
            const bool row0 = m[0] * m[0] + m[1] * m[1] >= m[2] * m[2] + m[3] * m[3];                // (c5, s5) times c3 or s3
            const double t5 = 2 * std::atan2(row0 ? m[1] : m[3], row0 ? m[0] : m[2]);
            if (nc + 2 > 64) return -1;
            nc = complete(ch, ch.Gi[5], t3, wrap(tq), t5, cand, nc, &cont);
            if (cont) return -1;
        }
        r = e;
    }
    *ncand = nc;
    int ns = 0;
    for (int i = 0; i < nc; i++) {
        double q[6];
        for (int j = 0; j < 6; j++) q[(ch.k + j) % 6] = cand[i * 6 + j];
        bool singular = false;
        const double res = polish(rb, T, q, singular);
        if (!(res < rb.tol) || singular || near_singular(rb, q)) return -1;
        for (int j = 0; j < 6; j++) q[j] = wrap(q[j]);
        for (int s = 0; s < ns; s++) {
            double d2 = 0; for (int j = 0; j < 6; j++) { const double d = wrap(q[j] - Qout[s * 6 + j]); d2 += d * d; }
            if (d2 < 1e-10) return -1;
        }
        if (ns >= 32) return -1;
        std::memcpy(Qout + ns * 6, q, 6 * sizeof(double)); ns++;
    }
    return ns ? ns : -1;
}

// ------------------------------------------------------------------------------------------------ a skew pair: Dixon
// The loop in ch with its joints 5 and 6 eliminated linearly:  g6 z1 g1 z2 g2 z3 g3 z4 g4 = lambda z6^-1 g5^-1 z5^-1.
// The right side spans four dimensions; on their complement the left side gives four equations, multilinear in the half-angle
// (cos, sin) of the joints 1 .. 4: C[j][8a + 4b + 2c + d].  False if the span is not of dimension four.
//
// Bq, Rinv (may be null), for reading the eliminated pair back once the left side is known.  Bq[j][8a + 4b + 2c + d]: the
// coordinates of the left side in an orthonormal basis of the span.  Rinv: the inverse of the 4 x 4 matrix of the coordinates
// of the four generators e'_e g5^-1 e'_f of the span (index 2e + f, e' = 1 or -k).  At a solution, with u the products of the
// (cos, sin) of the four left joints,  Rinv Bq u = lambda (c6 c5, c6 s5, s6 c5, s6 s5).
bool pair_equations(const Chain& ch, double C[4][16], double (*Bq)[16] = nullptr, double* Rinv = nullptr) {
    double c5[8], Mv[4][8], basis[8][8], N[8][8];
    dq_conj(ch.g[4], c5);
    std::memcpy(Mv[0], c5, sizeof Mv[0]); dq_kright(c5, -1, Mv[1]); dq_kleft(c5, -1, Mv[2]); dq_kleft(Mv[1], -1, Mv[3]);
    if (span8(Mv, 4, basis) != 4 || complement8(basis, 4, N) != 4) return false;
    if (Bq) {
        double a[4][8];
        for (int j = 0; j < 4; j++) for (int i = 0; i < 4; i++) {
            double s = 0; for (int n = 0; n < 8; n++) s += basis[j][n] * Mv[i][n];
            a[j][i] = s; a[j][4 + i] = i == j;
        }
        for (int c = 0; c < 4; c++) {
            int p = c; for (int r = c + 1; r < 4; r++) if (std::fabs(a[r][c]) > std::fabs(a[p][c])) p = r;
            if (std::fabs(a[p][c]) < 1e-300) return false;
            if (p != c) for (int j = 0; j < 8; j++) std::swap(a[p][j], a[c][j]);
            const double inv = 1 / a[c][c];
            for (int j = 0; j < 8; j++) a[c][j] *= inv;
            for (int r = 0; r < 4; r++) if (r != c) { const double f = a[r][c]; if (f != 0) for (int j = 0; j < 8; j++) a[r][j] -= f * a[c][j]; }
        }
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) Rinv[4 * i + j] = a[i][4 + j];
    }
    double X[2][8], Y[2][8], Z[4][8], W[8][8], t[8], Lv[8];
    std::memcpy(X[0], ch.g[5], sizeof X[0]); dq_kright(ch.g[5], 1, X[1]);
    for (int a = 0; a < 2; a++) dqmul(X[a], ch.g[0], Y[a]);
    for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) {
        if (b) { dq_kright(Y[a], 1, t); dqmul(t, ch.g[1], Z[2 * a + b]); } else dqmul(Y[a], ch.g[1], Z[2 * a + b]);
    }
    for (int ab = 0; ab < 4; ab++) for (int c = 0; c < 2; c++) {
        if (c) { dq_kright(Z[ab], 1, t); dqmul(t, ch.g[2], W[2 * ab + c]); } else dqmul(Z[ab], ch.g[2], W[2 * ab + c]);
    }
    for (int abc = 0; abc < 8; abc++) for (int d = 0; d < 2; d++) {
        if (d) { dq_kright(W[abc], 1, t); dqmul(t, ch.g[3], Lv); } else dqmul(W[abc], ch.g[3], Lv);
        for (int j = 0; j < 4; j++) { double s = 0; for (int n = 0; n < 8; n++) s += N[j][n] * Lv[n]; C[j][2 * abc + d] = s; }
        if (Bq) for (int j = 0; j < 4; j++) { double s = 0; for (int n = 0; n < 8; n++) s += basis[j][n] * Lv[n]; Bq[j][2 * abc + d] = s; }
    }
    return true;
}

// What a loop keeps for reading the solutions at the roots of its hidden angle.  The index of C and Bq is 8a + 4b + 2c + d with
// d the hidden joint and a, b, c the three other joints of the left side in their order (alt = 0: the joints 1, 2, 3 of the
// loop and the hidden joint 4; alt = 1: the joints 2, 3, 4 and the hidden joint 1).
struct DixonLoop { int alt; double C[4][16], Bq[4][16], Rinv[16], D[5][36]; };

// The solutions at the root th of the hidden angle, read from the Dixon matrix there.  The matrix has the rows x2^i x3^j
// (index 3i + j) and the columns x1^i x2^j (index 2i + j), x = tan(q / 2) of the three other joints of the left side.  At a
// solution the row of these monomials is a left null vector and the column a right null vector.  At a simple root each is
// unique, and the two give the three angles.  At a root that two solutions share the matrix has rank 4: the null vectors of
// each side span two dimensions, and the two vectors of the form of the monomials in that span are the two solutions (a
// quadratic equation on each side); a right and a left one belong together if they give the same angle of the middle joint
// and solve the four equations.  The left side of the loop is then known, and its coordinates in the span of the right side
// are lambda (c6 c5, c6 s5, s6 c5, s6 s5): the two eliminated angles.  Nothing is iterated.
// Returns the number of solutions read into q (rows of the six angles in the order of the joints of the loop): 1 or 2, or 0
// if the matrix has neither rank at th or what is read does not solve the four equations to tol: the caller then reads this
// root from the eight equations of the set.
inline int dixon_read(const DixonLoop& dl, double th, double (*q)[6], double tol = 1e-6) {
    const double ch = std::cos(th / 2), sh = std::sin(th / 2);
    const double pw[5] = {ch * ch * ch * ch, ch * ch * ch * sh, ch * ch * sh * sh, ch * sh * sh * sh, sh * sh * sh * sh};
    double U[6][6]; int rp[6] = {0, 1, 2, 3, 4, 5}, cp[6] = {0, 1, 2, 3, 4, 5};
    for (int e = 0; e < 36; e++) U[e / 6][e % 6] = pw[0] * dl.D[0][e] + pw[1] * dl.D[1][e] + pw[2] * dl.D[2][e] + pw[3] * dl.D[3][e] + pw[4] * dl.D[4][e];
    double piv0 = 0, piv4 = 0;
    for (int k = 0; k < 5; k++) {                                              // elimination with complete pivoting, the factors kept
        int pi = k, pj = k; double big = 0;
        for (int i = k; i < 6; i++) for (int j = k; j < 6; j++) if (std::fabs(U[i][j]) > big) { big = std::fabs(U[i][j]); pi = i; pj = j; }
        if (k == 0) piv0 = big;
        if (k == 4) { piv4 = big; if (!(big > 1e-9 * piv0)) break; }           // rank 4 at most: the last step is left out
        if (!(big > 1e-9 * piv0) || piv0 == 0) return 0;
        if (pi != k) { for (int j = 0; j < 6; j++) std::swap(U[k][j], U[pi][j]); std::swap(rp[k], rp[pi]); }
        if (pj != k) { for (int i = 0; i < 6; i++) std::swap(U[i][k], U[i][pj]); std::swap(cp[k], cp[pj]); }
        for (int i = k + 1; i < 6; i++) { const double f = U[i][k] / U[k][k]; U[i][k] = f; for (int j = k + 1; j < 6; j++) U[i][j] -= f * U[k][j]; }
    }
    const bool simple = piv4 > 1e-9 * piv0 && std::fabs(U[5][5]) < 1e-4 * std::fabs(U[4][4]);
    if (!simple && !(piv4 < 1e-4 * std::fabs(U[3][3]))) return 0;            // neither rank 5 nor rank 4
    // (c^2, c s, s^2) up to a factor -> the angle
    auto ang3 = [](double a, double b, double c) { return 2 * (std::fabs(a) >= std::fabs(c) ? std::atan2(b, a) : std::atan2(c, b)); };
    // right vector: (1, x1, x1^2) x (1, x2), index 2i + j -> the angles of the first and of the middle joint
    auto right = [&](const double* v, double& qa, double& qb) {
        const int jc = v[1] * v[1] + v[3] * v[3] + v[5] * v[5] > v[0] * v[0] + v[2] * v[2] + v[4] * v[4];
        qa = ang3(v[jc], v[2 + jc], v[4 + jc]);
        int ir = 0; double best = -1;
        for (int i = 0; i < 3; i++) { const double n = v[2 * i] * v[2 * i] + v[2 * i + 1] * v[2 * i + 1]; if (n > best) { best = n; ir = i; } }
        qb = 2 * std::atan2(v[2 * ir + 1], v[2 * ir]);
    };
    // left vector: (1, x2) x (1, x3, x3^2), index 3i + j -> the angles of the middle and of the last joint
    auto left = [&](const double* w, double& qb, double& qc) {
        int jl = 0; double best = -1;
        for (int j = 0; j < 3; j++) { const double n = w[j] * w[j] + w[3 + j] * w[3 + j]; if (n > best) { best = n; jl = j; } }
        qb = 2 * std::atan2(w[3 + jl], w[jl]);
        const int il = w[3] * w[3] + w[4] * w[4] + w[5] * w[5] > w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
        qc = ang3(w[3 * il], w[3 * il + 1], w[3 * il + 2]);
    };
    // the three angles solve the four equations: the eliminated pair, and the six angles into o
    auto finish = [&](double qa, double qb, double qc, double* o) {
        const double ua[2] = {std::cos(qa / 2), std::sin(qa / 2)}, ub[2] = {std::cos(qb / 2), std::sin(qb / 2)}, uc[2] = {std::cos(qc / 2), std::sin(qc / 2)};
        double mon[16];
        for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) { const double ab = ua[a] * ub[b]; for (int c = 0; c < 2; c++) { const double abc = ab * uc[c]; mon[8 * a + 4 * b + 2 * c] = abc * ch; mon[8 * a + 4 * b + 2 * c + 1] = abc * sh; } }
        double res = 0, y[4], m[4];
        for (int j = 0; j < 4; j++) {
            double r = 0, s = 0; for (int n = 0; n < 16; n++) { r += dl.C[j][n] * mon[n]; s += dl.Bq[j][n] * mon[n]; }
            res = std::max(res, std::fabs(r)); y[j] = s;
        }
        if (!(res < tol)) return false;
        for (int i = 0; i < 4; i++) m[i] = dl.Rinv[4 * i] * y[0] + dl.Rinv[4 * i + 1] * y[1] + dl.Rinv[4 * i + 2] * y[2] + dl.Rinv[4 * i + 3] * y[3];
        const double mm = m[0] * m[0] + m[1] * m[1] + m[2] * m[2] + m[3] * m[3];
        if (!(std::fabs(m[0] * m[3] - m[1] * m[2]) < 1e-4 * mm)) return false;   // (c6, s6) x (c5, s5), index 2e + f
        const bool col0 = m[0] * m[0] + m[2] * m[2] >= m[1] * m[1] + m[3] * m[3], row0 = m[0] * m[0] + m[1] * m[1] >= m[2] * m[2] + m[3] * m[3];
        const double q6 = 2 * std::atan2(col0 ? m[2] : m[3], col0 ? m[0] : m[1]), q5 = 2 * std::atan2(row0 ? m[1] : m[3], row0 ? m[0] : m[2]);
        if (dl.alt) { o[0] = th; o[1] = qa; o[2] = qb; o[3] = qc; } else { o[0] = qa; o[1] = qb; o[2] = qc; o[3] = th; }
        o[4] = q5; o[5] = q6;
        return true;
    };
    if (simple) {
        double z[6], t[6], v[6], w[6];
        z[5] = 1; t[5] = 1;
        for (int k = 4; k >= 0; k--) {
            double s = 0, u = 0;
            for (int j = k + 1; j < 6; j++) { s += U[k][j] * z[j]; u += U[j][k] * t[j]; }
            z[k] = -s / U[k][k]; t[k] = -u;
        }
        for (int k = 0; k < 6; k++) { v[cp[k]] = z[k]; w[rp[k]] = t[k]; }
        double qa, qbr, qb, qc;
        right(v, qa, qbr); left(w, qb, qc);
        if (!(std::fabs(wrap(qb - qbr)) < 1e-3)) return 0;
        return finish(qa, qb, qc, q[0]) ? 1 : 0;
    }
    // Rank 4: two null vectors on each side, from the four steps of the elimination that were made.
    double V[2][6], W[2][6];
    for (int f = 0; f < 2; f++) {
        double z[6], t[6]; z[4] = t[4] = f == 0; z[5] = t[5] = f == 1;
        for (int k = 3; k >= 0; k--) {
            double s = 0, u = 0;
            for (int j = k + 1; j < 6; j++) { s += U[k][j] * z[j]; if (j < 4 || k < 4) u += U[j][k] * t[j]; }
            z[k] = -s / U[k][k]; t[k] = -u;
        }
        double nv = 0, nw = 0;
        for (int k = 0; k < 6; k++) { nv += z[k] * z[k]; nw += t[k] * t[k]; }
        nv = 1 / std::sqrt(nv); nw = 1 / std::sqrt(nw);
        for (int k = 0; k < 6; k++) { V[f][cp[k]] = z[k] * nv; W[f][rp[k]] = t[k] * nw; }
    }
    // The two vectors a p + b q that are products, in the span of the unit vectors p and q.  The entry (i, j) of the array of
    // a vector, i the index in the factor of length three and j in the factor of length two, is x[ls * i + ss * j].  For a
    // product the 2 x 2 minors of the array vanish, and so does  x1j^2 - x0j x2j  (the factor of length three is
    // (c^2, c s, s^2)): quadratics in (a, b) with the same two roots; the one with the largest coefficients is solved.
    auto split = [](const double* p, const double* r, int ls, int ss, double (*out)[6]) {
        auto e = [&](const double* x, int i, int j) { return x[ls * i + ss * j]; };
        static const int IK[3][2] = {{0, 1}, {0, 2}, {1, 2}};
        double A = 0, B = 0, C = 0, size = 0;
        for (int c = 0; c < 5; c++) {
            double a, b, d;
            if (c < 3) {
                const int i = IK[c][0], k = IK[c][1];
                a = e(p, i, 0) * e(p, k, 1) - e(p, i, 1) * e(p, k, 0); d = e(r, i, 0) * e(r, k, 1) - e(r, i, 1) * e(r, k, 0);
                b = e(p, i, 0) * e(r, k, 1) + e(r, i, 0) * e(p, k, 1) - e(p, i, 1) * e(r, k, 0) - e(r, i, 1) * e(p, k, 0);
            } else {
                const int j = c - 3;
                a = e(p, 1, j) * e(p, 1, j) - e(p, 0, j) * e(p, 2, j); d = e(r, 1, j) * e(r, 1, j) - e(r, 0, j) * e(r, 2, j);
                b = 2 * e(p, 1, j) * e(r, 1, j) - e(p, 0, j) * e(r, 2, j) - e(r, 0, j) * e(p, 2, j);
            }
            const double sz = std::max(std::fabs(a), std::max(std::fabs(b), std::fabs(d)));
            if (sz > size) { size = sz; A = a; B = b; C = d; }
        }
        const double disc = B * B - 4 * A * C;
        if (!(size > 1e-8) || !(disc > 1e-10 * size * size)) return false;      // no two separate products
        const double w = -0.5 * (B + (B >= 0 ? std::sqrt(disc) : -std::sqrt(disc)));
        for (int k = 0; k < 6; k++) { out[0][k] = w * p[k] + A * r[k]; out[1][k] = C * p[k] + w * r[k]; }
        for (int n = 0; n < 2; n++) {                                           // each is a product by every one of the conditions
            const double* x = out[n]; double xx = 0, worst = 0;
            for (int k = 0; k < 6; k++) xx += x[k] * x[k];
            for (int c = 0; c < 3; c++) worst = std::max(worst, std::fabs(e(x, IK[c][0], 0) * e(x, IK[c][1], 1) - e(x, IK[c][0], 1) * e(x, IK[c][1], 0)));
            for (int j = 0; j < 2; j++) worst = std::max(worst, std::fabs(e(x, 1, j) * e(x, 1, j) - e(x, 0, j) * e(x, 2, j)));
            if (!(worst < 1e-6 * xx)) return false;
        }
        return true;
    };
    double Vs[2][6], Ws[2][6];
    if (!split(V[0], V[1], 2, 1, Vs) || !split(W[0], W[1], 1, 3, Ws)) return 0;
    double qa[2], qbr[2], qb[2], qc[2];
    for (int n = 0; n < 2; n++) { right(Vs[n], qa[n], qbr[n]); left(Ws[n], qb[n], qc[n]); }
    int n = 0; double o[6];
    for (int r = 0; r < 2; r++) for (int l = 0; l < 2; l++) {
        if (!(std::fabs(wrap(qb[l] - qbr[r])) < 1e-3) || !finish(qa[r], qb[l], qc[l], o)) continue;
        if (n == 2) return 0;                                                   // more than two: the pairs are not told apart
        std::memcpy(q[n++], o, sizeof o);
    }
    return n == 2 ? 2 : 0;
}

// The Dixon matrix of four polynomials that are linear in each of three unknowns, with coefficients C[j][2 p + d] linear in
// the hidden unknown x (d = 0: constant part, 1: the part times x; p = 4a + 2b + c): D(x) = sum D[m] x^m, m = 0 .. 4, 6 x 6.
// Every entry is a sum of 4 x 4 minors of the 4 x 8 coefficient matrix; the minors come from the 2 x 2 minors of its rows
// (0, 1) and (2, 3).
void dixon_matrix(const double C[4][16], double D[5][36]) {
    double top[28][3], bot[28][3]; int id = 0;
    for (int p = 0; p < 8; p++) for (int q = p + 1; q < 8; q++, id++)
        for (int h = 0; h < 2; h++) {
            const double* r0 = C[2 * h]; const double* r1 = C[2 * h + 1]; double* o = h ? bot[id] : top[id];
            const double a0 = r0[2 * p], a1 = r0[2 * p + 1], b0 = r1[2 * q], b1 = r1[2 * q + 1];
            const double c0 = r0[2 * q], c1 = r0[2 * q + 1], d0 = r1[2 * p], d1 = r1[2 * p + 1];
            o[0] = a0 * b0 - c0 * d0; o[1] = a0 * b1 + a1 * b0 - c0 * d1 - c1 * d0; o[2] = a1 * b1 - c1 * d1;
        }
    static const double SGN[6] = {1, -1, 1, 1, -1, 1};
    double PL[NSUB][5];
    for (int s = 0; s < NSUB; s++) {
        if (!SUB_USED[s]) continue;
        double a0 = 0, a1 = 0, a2 = 0, a3 = 0, a4 = 0;
        for (int z = 0; z < 6; z++) {
            const double* t = top[SUB_TOP[s][z]]; const double* b = bot[SUB_BOT[s][z]]; const double sg = SGN[z];
            a0 += sg * (t[0] * b[0]); a1 += sg * (t[0] * b[1] + t[1] * b[0]); a2 += sg * (t[0] * b[2] + t[1] * b[1] + t[2] * b[0]);
            a3 += sg * (t[1] * b[2] + t[2] * b[1]); a4 += sg * (t[2] * b[2]);
        }
        PL[s][0] = a0; PL[s][1] = a1; PL[s][2] = a2; PL[s][3] = a3; PL[s][4] = a4;
    }
    std::memset(D, 0, 5 * 36 * sizeof(double));
    for (int z = 0; z < NNZ; z++) {
        const double v = NZ_V[z]; const double* p = PL[NZ_S[z]]; const int e = NZ_E[z];
        for (int m = 0; m < 5; m++) D[m][e] += v * p[m];
    }
}

inline bool inverse6(const double* A, double* Ai) {
    double a[6][12];
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) { a[i][j] = A[6 * i + j]; a[i][6 + j] = i == j; }
    for (int c = 0; c < 6; c++) {
        int p = c; for (int r = c + 1; r < 6; r++) if (std::fabs(a[r][c]) > std::fabs(a[p][c])) p = r;
        if (std::fabs(a[p][c]) < 1e-300) return false;
        if (p != c) for (int j = 0; j < 12; j++) std::swap(a[p][j], a[c][j]);
        const double inv = 1 / a[c][c];
        for (int j = 0; j < 12; j++) a[c][j] *= inv;
        for (int r = 0; r < 6; r++) if (r != c) { const double f = a[r][c]; if (f != 0) for (int j = 0; j < 12; j++) a[r][j] -= f * a[c][j]; }
    }
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) Ai[6 * i + j] = a[i][6 + j];
    return true;
}

// The real roots of the hidden angle from the Dixon matrix.  The hidden angle is turned by the one of four angles that gives
// the best conditioned leading matrix L; with X[m] = L^-1 D'[m] the roots are the eigenvalues of the companion matrix of
// x^4 + X3 x^3 + X2 x^2 + X1 x + X0.  Its eigenvalues +-i (four times each) belong to no solution; their invariant subspace is
// [y; -y], y in the null space of K = [[E, F], [F, -E]], E = I + X0 - X2, F = X1 - X3 (rank 4).  With an orthonormal basis Yp
// of the rows of K, the companion matrix restricted to the complement [[I, Yp'], [I, -Yp']] / sqrt(2) is 16 x 16.
// nreal: the number of eigenvalues that count as real, -1 if one is too close to tell (as in roots_q4_16).
// Returns the number of roots in th, or -1 if the matrix is not fit for this target (limit: the condition number of L).
int dixon_roots16(const double D[5][36], double* th, int* nreal, double limit) {
    static const double BIN[5][5] = {{1, 0, 0, 0, 0}, {1, 1, 0, 0, 0}, {1, 2, 1, 0, 0}, {1, 3, 3, 1, 0}, {1, 4, 6, 4, 1}};
    double best = 1e300, bt = 0, delta = 0, binv[36];
    for (int i = 0; i < 4; i++) {
        const double t = std::tan(DELTAS[i] / 2), mt = -t; double L[36], Li[36], nl = 0, ni = 0;
        for (int e = 0; e < 36; e++) L[e] = D[4][e] + mt * (D[3][e] + mt * (D[2][e] + mt * (D[1][e] + mt * D[0][e])));
        if (!inverse6(L, Li)) continue;
        for (int j = 0; j < 6; j++) { double s = 0, u = 0; for (int r = 0; r < 6; r++) { s += std::fabs(L[6 * r + j]); u += std::fabs(Li[6 * r + j]); } nl = std::max(nl, s); ni = std::max(ni, u); }
        const double cn = nl * ni;
        if (cn < best) { best = cn; bt = t; delta = DELTAS[i]; std::memcpy(binv, Li, sizeof binv); }
        if (cn < 1e3) break;
    }
    if (!(best <= limit)) return -1;
    const double pw[5] = {1, bt, bt * bt, bt * bt * bt, bt * bt * bt * bt};
    double X[4][36];
    for (int j = 0; j < 4; j++) {
        double rot[5], Dj[36];
        for (int m = 0; m < 5; m++) {
            double c = 0;
            for (int i = 0; i <= m && i <= j; i++) { const int l = j - i; if (l > 4 - m) continue; c += BIN[m][i] * pw[m - i] * BIN[4 - m][l] * ((l & 1) ? -pw[l] : pw[l]); }
            rot[m] = c;
        }
        for (int e = 0; e < 36; e++) Dj[e] = rot[0] * D[0][e] + rot[1] * D[1][e] + rot[2] * D[2][e] + rot[3] * D[3][e] + rot[4] * D[4][e];
        for (int r = 0; r < 6; r++) for (int c = 0; c < 6; c++) { double v = 0; for (int k = 0; k < 6; k++) v += binv[6 * r + k] * Dj[6 * k + c]; X[j][6 * r + c] = v; }
    }
    double E[36], F[36], K[12][12];
    for (int e = 0; e < 36; e++) { E[e] = X[0][e] - X[2][e]; F[e] = X[1][e] - X[3][e]; }
    for (int i = 0; i < 6; i++) E[7 * i] += 1;
    for (int r = 0; r < 6; r++) for (int c = 0; c < 6; c++) { K[r][c] = E[6 * r + c]; K[r][6 + c] = F[6 * r + c]; K[6 + r][c] = F[6 * r + c]; K[6 + r][6 + c] = -E[6 * r + c]; }
    double yp[4][12], n2[12], first = 0;
    for (int r = 0; r < 12; r++) { double v = 0; for (int c = 0; c < 12; c++) v += K[r][c] * K[r][c]; n2[r] = v; }
    for (int j = 0; j < 4; j++) {
        int p = 0; for (int r = 1; r < 12; r++) if (n2[r] > n2[p]) p = r;
        if (j == 0) first = n2[p];
        if (!(n2[p] > 1e-16 * first)) return -1;
        for (int pass = 0; pass < 2; pass++) for (int i = 0; i < j; i++) { double d = 0; for (int c = 0; c < 12; c++) d += K[p][c] * yp[i][c]; for (int c = 0; c < 12; c++) K[p][c] -= d * yp[i][c]; }
        double v = 0; for (int c = 0; c < 12; c++) v += K[p][c] * K[p][c];
        if (!(v > 1e-16 * first)) return -1;
        const double inv = 1 / std::sqrt(v);
        for (int c = 0; c < 12; c++) yp[j][c] = K[p][c] * inv;
        n2[p] = 0;
        for (int r = 0; r < 12; r++) if (n2[r] > 0) {
            double d = 0, w = 0; for (int c = 0; c < 12; c++) d += K[r][c] * yp[j][c];
            for (int c = 0; c < 12; c++) { K[r][c] -= d * yp[j][c]; w += K[r][c] * K[r][c]; }
            n2[r] = w;
        }
    }
    for (int r = 0; r < 12; r++) if (n2[r] > 1e-16 * first) return -1;   // more than four independent rows: other roots at +-i
    double A[256]; std::memset(A, 0, sizeof A);
    for (int i = 0; i < 6; i++) A[16 * i + 6 + i] = 1;
    for (int r = 0; r < 6; r++) for (int c = 0; c < 6; c++) {
        A[16 * (6 + r) + c] = 0.5 * ((r == c) - X[0][6 * r + c] - X[2][6 * r + c]);
        A[16 * (6 + r) + 6 + c] = -0.5 * (X[1][6 * r + c] + X[3][6 * r + c]);
    }
    for (int r = 0; r < 6; r++) for (int j = 0; j < 4; j++) {
        double v = 0; for (int c = 0; c < 6; c++) v += E[6 * r + c] * yp[j][c] + F[6 * r + c] * yp[j][6 + c];
        A[16 * (6 + r) + 12 + j] = -0.5 * v;
    }
    for (int j = 0; j < 4; j++) for (int c = 0; c < 6; c++) {
        double a = 0, b = 0;
        for (int r = 0; r < 6; r++) { a += yp[j][6 + r] * ((r == c) + X[0][6 * r + c] + X[2][6 * r + c]); b += yp[j][6 + r] * (X[1][6 * r + c] + X[3][6 * r + c]); }
        A[16 * (12 + j) + c] = 0.5 * a; A[16 * (12 + j) + 6 + c] = 0.5 * b;
    }
    double SY[12][4];
    for (int r = 0; r < 6; r++) for (int j = 0; j < 4; j++) {
        SY[r][j] = 2 * yp[j][6 + r];
        double v = 0; for (int c = 0; c < 6; c++) v += (-(r == c) + X[0][6 * r + c] - X[2][6 * r + c]) * yp[j][c] + F[6 * r + c] * yp[j][6 + c];
        SY[6 + r][j] = v;
    }
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) { double v = 0; for (int r = 0; r < 12; r++) v += yp[i][r] * SY[r][j]; A[16 * (12 + i) + 12 + j] = 0.5 * v; }
    double wr[16], wi[16];
    balanc(A, 16); elmhes(A, 16);
    if (!hqr(A, 16, wr, wi)) return -1;
    const double slack = 4 * best * std::sqrt(std::numeric_limits<double>::epsilon());
    int k = 0; bool doubt = false;
    for (int i = 0; i < 16; i++) {
        const double im = 2 * std::fabs(wi[i]) / (1 + wr[i] * wr[i] + wi[i] * wi[i]);
        if (im <= ROOT_TOL) th[k++] = wrap(delta + 2 * std::atan(wr[i]));
        else if (im <= ROOT_TOL + slack) doubt = true;
    }
    *nreal = doubt ? -1 : k;
    std::sort(th, th + k);
    int u = 0;
    for (int i = 0; i < k; i++) if (u == 0 || th[i] - th[u - 1] > 1e-9) th[u++] = th[i];
    return u;
}

// Whether the pair of joints p + 1, p + 2 can be eliminated by a Dixon loop: its axes are skew and far enough from coplanar.
// For the five pairs of the arm this is the mutual moment found when the links were set.  The pair p = 5, joints 6 and 1, is
// joined by the target: cls is the class of the target, 0 for skew axes, and 4 if they are skew but closer to coplanar than
// FIT_MIN.
inline bool pair_skew(const Robot& rb, int p, int cls) { return p == 5 ? cls == 0 : rb.pair_mu[p] >= FIT_MIN; }

// The hidden joint of set j is the fourth joint of the loop that starts as the set does (alt = 0) and the first joint of the
// loop that starts three joints later (alt = 1).  Each of the two loops eliminates its last two joints.
inline int dixon_pair(int j, int alt) { return ((alt ? j + 3 : j) + 4) % 6; }

// A Dixon matrix is singular for every angle if the eliminated pair is coplanar or the three unknown joints of the loop (the
// left joints other than the hidden one) are a special group, and it is badly conditioned near these cases.  The three unknown
// joints start at the joint g + 1; if the target does not enter this group (g <= 3), it must be far enough from special.
inline bool dixon_usable(const Robot& rb, int j, int alt, int cls) {
    const int g = alt ? (j + 4) % 6 : j;
    return pair_skew(rb, dixon_pair(j, alt), cls) && (g > 3 || rb.group_tau[g] >= FIT_MIN);
}
// Whether the hidden angle of set j can come from a Dixon matrix.
inline bool dixon_possible(const Robot& rb, int j, int cls) { return dixon_usable(rb, j, 0, cls) || dixon_usable(rb, j, 1, cls); }

// The roots of the hidden angle of set j (joint j + 4, counted from 1) by the Dixon matrix of one of its two loops, and in dl
// what the loop keeps for reading the solutions (see dixon_read).  cj: the chain of set j.  Returns -1 if no loop can be used
// or the matrix is not fit for this target; the caller then solves the 16 x 16 problem of the eight equations.
int dixon_set_roots(const Robot& rb, const double* T, int j, int cls, const Chain& cj, double* th, int* nreal, DixonLoop& dl) {
    for (int alt = 0; alt < 2; alt++) {
        if (!dixon_usable(rb, j, alt, cls)) continue;
        const int L = alt ? (j + 3) % 6 : j;
        Chain other; const Chain* c = &cj;
        if (L != cj.k) { make_chain(rb, L, T, other); c = &other; }
        double C[4][16], Bq[4][16];
        if (!pair_equations(*c, C, Bq, dl.Rinv)) continue;
        if (alt) {                                                             // the hidden joint first: index 8b + 4c + 2d + a
            for (int jj = 0; jj < 4; jj++) for (int m = 0; m < 16; m++) { const int to = ((m & 7) << 1) | (m >> 3); dl.C[jj][to] = C[jj][m]; dl.Bq[jj][to] = Bq[jj][m]; }
        } else { std::memcpy(dl.C, C, sizeof C); std::memcpy(dl.Bq, Bq, sizeof Bq); }
        dl.alt = alt;
        dixon_matrix(dl.C, dl.D);
        const int n = dixon_roots16(dl.D, th, nreal, DIXON_LIMIT);
        if (n >= 0) return n;
    }
    return -1;
}
