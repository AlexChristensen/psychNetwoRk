/*
 * sbm.c
 * -----
 * C backend for `estimate_sbm`: a two-part planted-partition block model
 * fitted by classification (hard-assignment) EM.
 *
 * Model (for nodes i < j, with s = "in" when z[i] == z[j] and "out" otherwise):
 *
 *   block labels     z[i] ~ Categorical(pi)
 *   edge existence   E[i, j] ~ Bernoulli(p_s)
 *   edge weight      W[i, j] given E[i, j] = 1 ~ Weibull(shape_s, scale_s)
 *
 * The objective is the complete-data log-likelihood, maximized over both the
 * labels and the parameters. Each sweep estimates the parameters from the
 * current labels (M-step) and then visits every node once, in random order,
 * moving it to its best block (classification step). Many random starts are
 * followed by a local search around the best solution.
 *
 * Matrices are flat vectors in column-major order (R's native layout):
 * element [i, j] (0-indexed) is flat[i + j * n]. Block labels are 0-indexed
 * here and returned to R as 1-indexed.
 *
 * The routine is single-threaded and does not call the BLAS.
 */

#include <math.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include "xoshiro.h"

/* A node moves (and a new solution replaces the best one) only when its
 * log-likelihood is higher by more than this margin, so that rounding error
 * cannot decide between tied solutions */
#define SBM_MARGIN 1e-10

/* Bounds of the Weibull shape parameter */
#define SBM_SHAPE_MINIMUM 0.05
#define SBM_SHAPE_MAXIMUM 20.0

/* Data, parameters, and workspace for one model */
typedef struct {

    /* Data */
    int n;                /* number of nodes */
    int K;                /* number of blocks */
    const double *weight; /* n x n edge weights (symmetric) */
    int *edge;            /* n x n edge indicators */

    /* Parameters (set by the M-step) */
    double p_in, p_out;           /* edge probabilities */
    double shape_in, scale_in;    /* within-block Weibull */
    double shape_out, scale_out;  /* between-block Weibull */
    double *pi;                   /* K block proportions */
    double *ll_in;                /* n x n dyad log-likelihoods if within */
    double *ll_out;               /* n x n dyad log-likelihoods if between */

    /* Workspace */
    int *counts;      /* K block sizes */
    int *order;       /* n node order */
    double *score;    /* K block scores */
    double *log_pi;   /* K log block proportions */
    double *x_in;     /* weights of within-block edges */
    double *x_out;    /* weights of between-block edges */
    double *log_x;    /* log weights (Weibull fit) */

} sbm_model;

/* Fisher-Yates shuffle */
static void sbm_shuffle(int *values, int n, xoshiro256_state *state){

    for(int i = n - 1; i > 0; i--){
        int j = (int) (next(state) % (uint64_t) (i + 1));
        int temporary = values[j];
        values[j] = values[i];
        values[i] = temporary;
    }

}

/* =========================================================================
 * sbm_weibull
 *
 * Maximum likelihood estimates of the Weibull parameters for `n` positive
 * values. With fewer than three values, or when all values are identical,
 * the estimate is unstable, so an exponential (shape = 1, scale = mean) is
 * used instead (scale = 0.1 when there are no values).
 *
 * Otherwise the shape k solves the profile likelihood score equation
 *
 *   sum(x^k * log(x)) / sum(x^k) - 1 / k - mean(log(x)) = 0
 *
 * whose left side increases with k. It is solved by Newton's method, with
 * bisection whenever a step leaves the interval known to hold the solution.
 * A solution outside of the bounds of the shape is set to the nearest bound.
 * The scale is mean(x^k)^(1 / k). Logarithms are taken relative to the
 * largest value so that x^k cannot overflow.
 * ========================================================================= */
static void sbm_weibull(
    const double *x, int n, double *log_x, double *shape, double *scale
){

    /* Check for values that differ */
    int varies = 0;
    for(int i = 1; i < n; i++){
        if(x[i] != x[0]){
            varies = 1;
            break;
        }
    }

    /* Exponential fallback */
    if(n < 3 || !varies){
        double total = 0.0;
        for(int i = 0; i < n; i++){
            total += x[i];
        }
        *shape = 1.0;
        *scale = n > 0 ? total / n : 0.1;
        return;
    }

    /* Log values, centered on the largest */
    double maximum = R_NegInf, mean_log = 0.0;
    for(int i = 0; i < n; i++){
        log_x[i] = log(x[i]);
        mean_log += log_x[i];
        if(log_x[i] > maximum){
            maximum = log_x[i];
        }
    }
    mean_log = mean_log / n - maximum;
    for(int i = 0; i < n; i++){
        log_x[i] -= maximum;
    }

    /* Solve the score equation */
    double lower = SBM_SHAPE_MINIMUM, upper = SBM_SHAPE_MAXIMUM, k = 1.0;
    for(int iteration = 0; iteration < 100; iteration++){

        /* Sums of x^k, x^k * log(x), and x^k * log(x)^2 */
        double s0 = 0.0, s1 = 0.0, s2 = 0.0;
        for(int i = 0; i < n; i++){
            double power = exp(k * log_x[i]);
            s0 += power;
            s1 += power * log_x[i];
            s2 += power * log_x[i] * log_x[i];
        }

        /* Score and its derivative */
        double ratio = s1 / s0;
        double g = ratio - 1.0 / k - mean_log;
        double derivative = s2 / s0 - ratio * ratio + 1.0 / (k * k);

        /* Narrow the interval that holds the solution */
        if(g > 0.0){
            upper = k;
        }else{
            lower = k;
        }

        /* Newton step, or bisection if it leaves the interval */
        double updated = k - g / derivative;
        if(!(updated > lower && updated < upper)){
            updated = 0.5 * (lower + upper);
        }

        /* Check for convergence */
        int converged = fabs(updated - k) <= 1e-13 * k;
        k = updated;
        if(converged){
            break;
        }

    }

    /* Scale at the estimated shape */
    double total = 0.0;
    for(int i = 0; i < n; i++){
        total += exp(k * log_x[i]);
    }
    *shape = k;
    *scale = exp(maximum + log(total / n) / k);

}

/* Keep probabilities away from 0 and 1 so their logarithms stay finite */
static double sbm_clamp(double p){

    if(p < 1e-06){
        return 1e-06;
    }
    if(p > 1.0 - 1e-06){
        return 1.0 - 1e-06;
    }
    return p;

}

/* =========================================================================
 * sbm_mstep
 *
 * Maximum likelihood parameters given the labels `z`, and the log-likelihood
 * of every dyad if it were within a block (`ll_in`) or between blocks
 * (`ll_out`) under those parameters. Diagonals are zero.
 * ========================================================================= */
static void sbm_mstep(sbm_model *model, const int *z){

    int n = model->n;

    /* Count dyads and collect edge weights by class */
    double dyads_in = 0.0, dyads_out = 0.0;
    int edges_in = 0, edges_out = 0;
    for(int j = 0; j < n; j++){
        for(int i = j + 1; i < n; i++){
            size_t index = i + (size_t) j * n;
            if(z[i] == z[j]){
                dyads_in++;
                if(model->edge[index]){
                    model->x_in[edges_in++] = model->weight[index];
                }
            }else{
                dyads_out++;
                if(model->edge[index]){
                    model->x_out[edges_out++] = model->weight[index];
                }
            }
        }
    }

    /* Edge probabilities (0.5 only when a class has no dyads) */
    model->p_in = dyads_in > 0 ? sbm_clamp(edges_in / dyads_in) : 0.5;
    model->p_out = dyads_out > 0 ? sbm_clamp(edges_out / dyads_out) : 0.5;

    /* Weibull parameters of existing edges */
    sbm_weibull(
        model->x_in, edges_in, model->log_x,
        &model->shape_in, &model->scale_in
    );
    sbm_weibull(
        model->x_out, edges_out, model->log_x,
        &model->shape_out, &model->scale_out
    );

    /* Dyad log-likelihoods */
    double log_in = log(model->p_in), log_out = log(model->p_out);
    double absent_in = log1p(-model->p_in), absent_out = log1p(-model->p_out);
    for(int j = 0; j < n; j++){

        /* A node is not a dyad with itself */
        model->ll_in[j + (size_t) j * n] = 0.0;
        model->ll_out[j + (size_t) j * n] = 0.0;

        for(int i = j + 1; i < n; i++){
            size_t index = i + (size_t) j * n;
            size_t mirror = j + (size_t) i * n;
            double inside = absent_in, outside = absent_out;
            if(model->edge[index]){
                inside = log_in + dweibull(
                    model->weight[index], model->shape_in, model->scale_in, 1
                );
                outside = log_out + dweibull(
                    model->weight[index], model->shape_out, model->scale_out, 1
                );
            }
            model->ll_in[index] = model->ll_in[mirror] = inside;
            model->ll_out[index] = model->ll_out[mirror] = outside;
        }

    }

    /* Block sizes and proportions */
    for(int r = 0; r < model->K; r++){
        model->counts[r] = 0;
    }
    for(int i = 0; i < n; i++){
        model->counts[z[i]]++;
    }
    for(int r = 0; r < model->K; r++){
        model->pi[r] = (double) model->counts[r] / n;
        /* Floored so that an empty block cannot give -Inf */
        model->log_pi[r] = log(fmax(model->pi[r], 1e-12));
    }

}

/* Complete-data log-likelihood of `z` (requires `sbm_mstep` for `z`) */
static double sbm_loglik(const sbm_model *model, const int *z){

    int n = model->n;
    double total = 0.0;

    /* Each dyad once */
    for(int j = 0; j < n; j++){
        for(int i = j + 1; i < n; i++){
            size_t index = i + (size_t) j * n;
            total += z[i] == z[j] ? model->ll_in[index] : model->ll_out[index];
        }
    }

    /* Block labels */
    for(int i = 0; i < n; i++){
        total += log(model->pi[z[i]]);
    }

    return total;

}

/* =========================================================================
 * sbm_sweep
 *
 * Visits the nodes in `order` and moves each to its best block with all other
 * labels (and the parameters) held fixed. The score of block r for node i is
 *
 *   sum over j with z[j] == r of (ll_in[i, j] - ll_out[i, j]) + log(pi[r])
 *
 * which differs from the log-likelihood of placing i in r by a constant. A
 * node never leaves a block that would become empty. Labels are updated
 * immediately. Returns 1 if any node moved.
 * ========================================================================= */
static int sbm_sweep(sbm_model *model, int *z, const int *order){

    int n = model->n, K = model->K, changed = 0;

    for(int t = 0; t < n; t++){

        int i = order[t];

        /* Score every block */
        for(int r = 0; r < K; r++){
            model->score[r] = 0.0;
        }
        for(int j = 0; j < n; j++){
            size_t index = j + (size_t) i * n;
            model->score[z[j]] += model->ll_in[index] - model->ll_out[index];
        }
        for(int r = 0; r < K; r++){
            model->score[r] += model->log_pi[r];
        }

        /* Best block: the first of the scores that are equal within the
         * margin, so that rounding error cannot decide between tied blocks */
        int best = 0;
        for(int r = 1; r < K; r++){
            if(model->score[r] > model->score[best] + SBM_MARGIN){
                best = r;
            }
        }

        /* Move if clearly better and the current block is not left empty */
        int current = z[i];
        if(
            model->score[best] > model->score[current] + SBM_MARGIN &&
            model->counts[current] > 1
        ){
            model->counts[current]--;
            model->counts[best]++;
            z[i] = best;
            changed = 1;
        }

    }

    return changed;

}

/* One classification EM run from the labels `z` (updated in place).
 * Returns the complete-data log-likelihood of the final labels */
static double sbm_cem(
    sbm_model *model, int *z, int max_sweeps, xoshiro256_state *state
){

    int changed = 1;

    for(int sweep = 0; sweep < max_sweeps && changed; sweep++){

        /* Parameters from the current labels (fixed during the sweep) */
        sbm_mstep(model, z);

        /* Random node order */
        for(int i = 0; i < model->n; i++){
            model->order[i] = i;
        }
        sbm_shuffle(model->order, model->n, state);

        /* Classification step */
        changed = sbm_sweep(model, z, model->order);

    }

    /* Without a move in the last sweep, the parameters already match `z` */
    if(changed){
        sbm_mstep(model, z);
    }

    return sbm_loglik(model, z);

}

/* =========================================================================
 * r_estimate_sbm
 *
 * Multi-start classification EM followed by a local search on the best
 * solution: `perturb_size` nodes are given random labels, the EM is run from
 * those labels, and the result is kept if the log-likelihood improves.
 *
 * `network_r` is a symmetric n x n double matrix of non-negative weights with
 * a zero diagonal. Inputs are checked in R.
 *
 * Returns a named list: membership, loglik, start_logliks, edge_probability
 * (within, between), and weibull (2 x 2: within/between by shape/scale).
 * ========================================================================= */
SEXP r_estimate_sbm(
    SEXP network_r, SEXP blocks_r, SEXP nstart_r, SEXP ils_iterations_r,
    SEXP perturb_size_r, SEXP tolerance_r, SEXP max_sweeps_r, SEXP seed_r
){

    /* Inputs */
    int n = nrows(network_r);
    int K = asInteger(blocks_r);
    int nstart = asInteger(nstart_r);
    int ils_iterations = asInteger(ils_iterations_r);
    int perturb_size = asInteger(perturb_size_r);
    int max_sweeps = asInteger(max_sweeps_r);
    double tolerance = asReal(tolerance_r);

    /* Seed the random number generator (0 = random seed) */
    xoshiro256_state state;
    seed_xoshiro256(&state, seed_from_r(seed_r));

    /* Set up the model (R frees `R_alloc` memory when the call ends) */
    size_t cells = (size_t) n * n;
    size_t dyads = (size_t) n * (n - 1) / 2;
    sbm_model model;
    model.n = n;
    model.K = K;
    model.weight = REAL(network_r);
    model.edge = (int *) R_alloc(cells, sizeof(int));
    model.pi = (double *) R_alloc(K, sizeof(double));
    model.ll_in = (double *) R_alloc(cells, sizeof(double));
    model.ll_out = (double *) R_alloc(cells, sizeof(double));
    model.counts = (int *) R_alloc(K, sizeof(int));
    model.order = (int *) R_alloc(n, sizeof(int));
    model.score = (double *) R_alloc(K, sizeof(double));
    model.log_pi = (double *) R_alloc(K, sizeof(double));
    model.x_in = (double *) R_alloc(dyads, sizeof(double));
    model.x_out = (double *) R_alloc(dyads, sizeof(double));
    model.log_x = (double *) R_alloc(dyads, sizeof(double));

    /* Edge existence */
    for(size_t index = 0; index < cells; index++){
        model.edge[index] = model.weight[index] > tolerance;
    }

    /* Current and best labels */
    int *z = (int *) R_alloc(n, sizeof(int));
    int *best_z = (int *) R_alloc(n, sizeof(int));

    /* Log-likelihood of each start */
    SEXP start_logliks_r = PROTECT(allocVector(REALSXP, nstart));
    double *start_logliks = REAL(start_logliks_r);

    /* Multi-start */
    double best_loglik = R_NegInf;
    for(int start = 0; start < nstart; start++){

        R_CheckUserInterrupt();

        /* Random balanced labels: every block gets about n / K nodes */
        for(int i = 0; i < n; i++){
            z[i] = i % K;
        }
        sbm_shuffle(z, n, &state);

        double loglik = sbm_cem(&model, z, max_sweeps, &state);
        start_logliks[start] = loglik;

        /* Keep the best solution */
        if(start == 0 || loglik > best_loglik + SBM_MARGIN){
            best_loglik = loglik;
            for(int i = 0; i < n; i++){
                best_z[i] = z[i];
            }
        }

    }

    /* Local search around the best solution */
    int size = perturb_size < n ? perturb_size : n;
    int *nodes = (int *) R_alloc(n, sizeof(int));
    for(int iteration = 0; iteration < ils_iterations; iteration++){

        R_CheckUserInterrupt();

        /* Give `size` randomly chosen nodes random labels */
        for(int i = 0; i < n; i++){
            z[i] = best_z[i];
            nodes[i] = i;
        }
        sbm_shuffle(nodes, n, &state);
        for(int s = 0; s < size; s++){
            z[nodes[s]] = (int) (next(&state) % (uint64_t) K);
        }

        /* Skip kicks that leave a block empty */
        for(int r = 0; r < K; r++){
            model.counts[r] = 0;
        }
        for(int i = 0; i < n; i++){
            model.counts[z[i]]++;
        }
        int empty = 0;
        for(int r = 0; r < K; r++){
            if(model.counts[r] == 0){
                empty = 1;
            }
        }
        if(empty){
            continue;
        }

        /* Accept only improvements */
        double loglik = sbm_cem(&model, z, max_sweeps, &state);
        if(loglik > best_loglik + SBM_MARGIN){
            best_loglik = loglik;
            for(int i = 0; i < n; i++){
                best_z[i] = z[i];
            }
        }

    }

    /* Parameter estimates at the best labels */
    sbm_mstep(&model, best_z);

    /* Membership (1-indexed) */
    SEXP membership_r = PROTECT(allocVector(INTSXP, n));
    for(int i = 0; i < n; i++){
        INTEGER(membership_r)[i] = best_z[i] + 1;
    }

    /* Edge probabilities */
    SEXP probability_r = PROTECT(allocVector(REALSXP, 2));
    REAL(probability_r)[0] = model.p_in;
    REAL(probability_r)[1] = model.p_out;

    /* Weibull parameters (column-major: shapes, then scales) */
    SEXP weibull_r = PROTECT(allocMatrix(REALSXP, 2, 2));
    REAL(weibull_r)[0] = model.shape_in;
    REAL(weibull_r)[1] = model.shape_out;
    REAL(weibull_r)[2] = model.scale_in;
    REAL(weibull_r)[3] = model.scale_out;

    SEXP loglik_r = PROTECT(ScalarReal(best_loglik));

    /* Named return list */
    const char *names[] = {
        "membership", "loglik", "start_logliks",
        "edge_probability", "weibull", ""
    };
    SEXP result = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(result, 0, membership_r);
    SET_VECTOR_ELT(result, 1, loglik_r);
    SET_VECTOR_ELT(result, 2, start_logliks_r);
    SET_VECTOR_ELT(result, 3, probability_r);
    SET_VECTOR_ELT(result, 4, weibull_r);

    /* start_logliks, membership, probability, weibull, loglik, result */
    UNPROTECT(6);

    return result;

}
