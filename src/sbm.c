/*
 * sbm.c
 * -----
 * C backend for `estimate_sbm`: a stochastic block model with one edge
 * probability for every block and pair of blocks, fitted by classification
 * (hard-assignment) EM.
 *
 * Model (for nodes i < j):
 *
 *   block labels     z[i] ~ Categorical(pi)
 *   edge existence   E[i, j] ~ Bernoulli(P[z[i], z[j]])
 *   edge weight      W[i, j] given E[i, j] = 1 ~ Weibull(shape_s, scale_s)
 *
 * where P is a symmetric K x K matrix and s = "in" when z[i] == z[j] and "out"
 * otherwise.
 *
 * The objective is the complete-data log-likelihood plus the log of a weak
 * prior (a penalized likelihood), maximized over both the labels and the
 * parameters. The prior gives each estimate the weight of `SBM_PRIOR`
 * observations: dyads with the overall edge probability to every cell of P, and
 * edge weights spread evenly over all edges to both Weibull fits. Estimates
 * therefore stay defined, and vary continuously, when a cell or class has
 * little or no data.
 *
 * An assortative fit further requires that every block is at least as dense as
 * its connections with any other block (P[r, r] >= P[r, s]), and that the mean
 * weight within blocks is at least the mean weight between blocks.
 *
 * Each sweep estimates the parameters from the current labels (M-step) and
 * then visits every node once, in random order, moving it to its best block
 * (classification step). Many random starts, with equal and unequal block
 * sizes, are followed by a local search around the best solution.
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
 * objective is higher by more than this margin, so that rounding error cannot
 * decide between tied solutions */
#define SBM_MARGIN 1e-10

/* Bounds of the Weibull shape parameter */
#define SBM_SHAPE_MINIMUM 0.05
#define SBM_SHAPE_MAXIMUM 20.0

/* Weight of the prior, in pseudo-observations */
#define SBM_PRIOR 1.0

/* Keeps the overall edge probability of empty and complete networks away from
 * 0 and 1 */
#define SBM_PROBABILITY_MINIMUM 1e-06

/* Tolerances of the maximum flow in the constrained edge probabilities: flow
 * that counts as none, and the gain required to split a set of cells */
#define SBM_FLOW_MINIMUM 1e-12
#define SBM_GAIN_MINIMUM 1e-10

/* Weighted sample of log edge weights for one Weibull fit: the edges of one
 * class (weight 1) followed by all edges (the prior's pseudo-observations).
 * Every class edge is one of all edges, so a sample only lists the class edges
 * by their position in `centered`, and each x^k is computed once per edge */
typedef struct {
    int n_own;              /* number of edges of the class */
    int *own;               /* their positions among all edges */
    int n_all;              /* number of edges */
    const double *centered; /* log weights of all edges minus the largest */
    double *power;          /* workspace: x^k of all edges */
    double prior_weight;    /* weight of each pseudo-observation */
    double maximum;         /* largest log weight */
    double total;           /* sum of the observation weights */
    double sum_log;         /* weighted sum of the centered log values */
    double power_sum;       /* weighted sum of x^k at the fitted shape */
} sbm_sample;

/* Data, parameters, and workspace for one model */
typedef struct {

    /* Data */
    int n;                /* number of nodes */
    int K;                /* number of blocks */
    int assortative;      /* constrain to assortative parameters */
    int *edge;            /* n x n edge indicators */
    int total_edges;      /* number of edges */
    int use_weights;      /* 0 without edges or when all weights are equal */
    double *pooled;       /* log weights of all edges */
    double *log_density[2]; /* log density of all edges within and between */
    double density;       /* overall edge probability (prior mean) */

    /* Parameters (set by the M-step) */
    double *probability;  /* K x K edge probabilities */
    double *log_absent;   /* K x K log(1 - probability) */
    double *logit;        /* K x K log odds of an edge */
    double shape[2];      /* Weibull shapes (within, between) */
    double scale[2];      /* Weibull scales (within, between) */
    double *pi;           /* K block proportions */
    double *log_pi;       /* K log block proportions */
    double *difference;   /* n x n within minus between weight log density */
    double loglik;        /* complete-data log-likelihood */
    double objective;     /* log-likelihood plus log prior */

    /* Workspace */
    int *counts;          /* K block sizes */
    int *order;           /* n node order */
    double *score;        /* K block scores */
    double *node_edges;   /* K edges from one node to each block */
    double *dyads;        /* K x K dyad counts (upper triangle) */
    double *edges;        /* K x K edge counts (upper triangle) */
    sbm_sample sample[2]; /* within and between Weibull samples */

    /* Workspace of the constrained edge probabilities */
    int *cell_list;       /* cells (r <= s) being pooled */
    int *cell_buffer;     /* reordered cells */
    int *member;          /* K x K cells in the current set */
    int *reached;         /* K x K off-diagonal cells reached by the flow */
    int *queue;           /* K x K off-diagonal cells to visit */
    int *cell_parent;     /* K x K diagonal that reached a cell (-1: source) */
    int *block_parent;    /* K cell that reached a diagonal (-1: not reached) */
    double *supply;       /* K x K remaining gain of off-diagonal cells */
    double *demand;       /* K remaining loss of diagonal cells */
    double *flow;         /* 2 x K x K flow from a cell to its two diagonals */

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

/* Sums the observation weights and the weighted centered log values */
static void sbm_prepare(sbm_sample *sample){

    double total = sample->n_own, sum_log = 0.0;
    for(int i = 0; i < sample->n_own; i++){
        sum_log += sample->centered[sample->own[i]];
    }
    for(int e = 0; e < sample->n_all; e++){
        total += sample->prior_weight;
        sum_log += sample->prior_weight * sample->centered[e];
    }

    sample->total = total;
    sample->sum_log = sum_log;

}

/* Weighted sums of x^k, x^k * log(x), and x^k * log(x)^2 (centered values):
 * the class edges, then the pseudo-observations */
static inline void sbm_power_sums(
    const sbm_sample *sample, double k, double *sum0, double *sum1, double *sum2
){

    const double *centered = sample->centered;
    double *power = sample->power;
    for(int e = 0; e < sample->n_all; e++){
        power[e] = exp(k * centered[e]);
    }

    double s0 = 0.0, s1 = 0.0, s2 = 0.0;
    for(int i = 0; i < sample->n_own; i++){
        int e = sample->own[i];
        double value = centered[e];
        double weighted = power[e];
        s0 += weighted;
        s1 += weighted * value;
        s2 += weighted * value * value;
    }
    for(int e = 0; e < sample->n_all; e++){
        double value = centered[e];
        double weighted = sample->prior_weight * power[e];
        s0 += weighted;
        s1 += weighted * value;
        s2 += weighted * value * value;
    }

    *sum0 = s0;
    *sum1 = s1;
    *sum2 = s2;

}

/* Weighted sum of x^k alone */
static inline double sbm_power_sum(const sbm_sample *sample, double k){

    const double *centered = sample->centered;
    double *power = sample->power;
    for(int e = 0; e < sample->n_all; e++){
        power[e] = exp(k * centered[e]);
    }

    double sum = 0.0;
    for(int i = 0; i < sample->n_own; i++){
        sum += power[sample->own[i]];
    }
    for(int e = 0; e < sample->n_all; e++){
        sum += sample->prior_weight * power[e];
    }

    return sum;

}

/* =========================================================================
 * sbm_weibull
 *
 * Maximum likelihood estimates of the Weibull parameters for a prepared,
 * weighted sample of values that are not all identical.
 *
 * The shape k solves the profile likelihood score equation
 *
 *   sum(w * x^k * log(x)) / sum(w * x^k) - 1 / k - mean(log(x)) = 0
 *
 * (with a weighted mean) whose left side increases with k. It is solved by
 * Newton's method, with bisection whenever a step leaves the interval known to
 * hold the solution. A solution outside of the bounds of the shape is set to
 * the nearest bound. The scale is (sum(w * x^k) / sum(w))^(1 / k). Logarithms
 * are taken relative to the largest value so that x^k cannot overflow.
 * ========================================================================= */
static void sbm_weibull(sbm_sample *sample, double *shape, double *scale){

    double mean_log = sample->sum_log / sample->total;

    /* Solve the score equation */
    double lower = SBM_SHAPE_MINIMUM, upper = SBM_SHAPE_MAXIMUM, k = 1.0;
    for(int iteration = 0; iteration < 100; iteration++){

        double s0, s1, s2;
        sbm_power_sums(sample, k, &s0, &s1, &s2);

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

        /* Newton step. A step within the tolerance has converged, even when
         * rounding places it on an end of the interval */
        double updated = k - g / derivative;
        int converged = fabs(updated - k) <= 1e-13 * k;

        /* Bisection if a larger step leaves the interval */
        if(!converged && !(updated > lower && updated < upper)){
            updated = 0.5 * (lower + upper);
            converged = fabs(updated - k) <= 1e-13 * k;
        }

        k = updated;
        if(converged){
            break;
        }

    }

    /* Scale at the estimated shape */
    double total = sbm_power_sum(sample, k);
    sample->power_sum = total;
    *shape = k;
    *scale = exp(sample->maximum + log(total / sample->total) / k);

}

/* Weibull log density of a value given by its logarithm */
static inline double sbm_log_density(
    double log_x, double shape, double log_shape, double log_scale
){
    double standardized = log_x - log_scale;
    return log_shape - log_scale + (shape - 1.0) * standardized -
           exp(shape * standardized);
}

/* =========================================================================
 * Mean-constrained Weibull fits
 *
 * When the unconstrained fits have a larger mean weight between than within
 * blocks, the constrained maximum has equal means, mean = scale *
 * gamma(1 + 1 / shape). The two fits share the mean and keep their own shapes.
 * With u = log(mean) and the notation of `sbm_sample`, the weighted
 * log-likelihood of one sample is
 *
 *   Q(k, u) = W * log(k) + (k - 1) * L + W * r - W * M - A(k) * exp(r)
 *
 * where r = k * (M - u + lgamma(1 + 1 / k)), A(k) = sum(w * exp(k * c)), c are
 * the centered log values, L = sum(w * c), W = sum(w), and M the largest log
 * value. It is maximized by alternating between u given the shapes and each
 * shape given u.
 * ========================================================================= */

/* Maximizes Q over the shape for a given log mean `u` by Newton's method on
 * the derivative, with bisection as a safeguard. Returns Q at the solution */
static double sbm_shape_given_mean(
    sbm_sample *sample, double u, double *shape
){

    double W = sample->total, L = sample->sum_log, M = sample->maximum;
    double lower = SBM_SHAPE_MINIMUM, upper = SBM_SHAPE_MAXIMUM, k = *shape;

    for(int iteration = 0; iteration < 100; iteration++){

        double A, A1, A2;
        sbm_power_sums(sample, k, &A, &A1, &A2);

        /* r and its derivatives (r is capped so that exp(r) stays finite) */
        double z = M - u + lgammafn(1.0 + 1.0 / k);
        double r1 = z - digamma(1.0 + 1.0 / k) / k;
        double r2 = trigamma(1.0 + 1.0 / k) / (k * k * k);
        double e = exp(fmin(k * z, 600.0));

        /* Derivatives of Q */
        double first = W / k + L + W * r1 - e * (A * r1 + A1);
        double second = -W / (k * k) + (W - e * A) * r2 -
                        e * (A * r1 * r1 + 2.0 * A1 * r1 + A2);

        if(first > 0.0){
            lower = k;
        }else{
            upper = k;
        }

        double updated = k - first / second;
        int converged = second < 0.0 && fabs(updated - k) <= 1e-12 * k;
        if(!converged && !(second < 0.0 && updated > lower && updated < upper)){
            updated = 0.5 * (lower + upper);
            converged = fabs(updated - k) <= 1e-12 * k;
        }

        k = updated;
        if(converged){
            break;
        }

    }

    double A = sbm_power_sum(sample, k);
    sample->power_sum = A;
    double r = k * (M - u + lgammafn(1.0 + 1.0 / k));
    *shape = k;
    return W * log(k) + (k - 1.0) * L + W * r - W * M - A * exp(fmin(r, 600.0));

}

/* Fits both samples with a common mean, starting from the shapes given (each
 * with its sum of x^k in `power_sum`) */
static void sbm_common_mean(
    sbm_sample *sample, double *shape, double *scale
){

    double u = 0.0, previous = R_NegInf;

    for(int iteration = 0; iteration < 200; iteration++){

        /* Log mean that each sample would have on its own at its shape */
        double own[2];
        for(int s = 0; s < 2; s++){
            double k = shape[s], A = sample[s].power_sum;
            own[s] = sample[s].maximum + lgammafn(1.0 + 1.0 / k) +
                     log(A / sample[s].total) / k;
        }

        /* Common log mean: the root of the decreasing, convex derivative
         * sum(k * W * expm1(k * (own - u))), which Newton's method approaches
         * from below without overshooting */
        u = fmin(own[0], own[1]);
        for(int step = 0; step < 500; step++){
            double value = 0.0, slope = 0.0;
            for(int s = 0; s < 2; s++){
                double k = shape[s];
                double term = k * sample[s].total *
                              exp(fmin(k * (own[s] - u), 600.0));
                value += term - k * sample[s].total;
                slope += k * term;
            }
            double change = value / slope;
            u += change;
            if(!(fabs(change) > 1e-15 * fmax(1.0, fabs(u)))){
                break;
            }
        }

        /* Shapes given the mean */
        double total = 0.0;
        for(int s = 0; s < 2; s++){
            total += sbm_shape_given_mean(&sample[s], u, &shape[s]);
        }
        if(total - previous <= 1e-12){
            break;
        }
        previous = total;

    }

    for(int s = 0; s < 2; s++){
        scale[s] = exp(u - lgammafn(1.0 + 1.0 / shape[s]));
    }

}

/* =========================================================================
 * Order-constrained edge probabilities
 *
 * The constrained maximum under P[r, r] >= P[r, s] is the weighted isotonic
 * regression of the unconstrained estimates for this partial order, with the
 * number of (pseudo-)dyads as weights. It is found exactly by recursive
 * partitioning: for a set of cells with weighted mean t, the cells whose
 * solution exceeds t form the upper set (a diagonal cell is included whenever
 * one of its off-diagonal cells is) with the largest sum of w * (p - t). That
 * set is the source side of a minimum cut, found by augmenting paths from
 * off-diagonal cells with positive gain to diagonal cells with negative gain.
 * Without such a set, every cell takes the value t.
 * ========================================================================= */

/* Moves the upper set of `cells` with the largest gain relative to `t` to the
 * front and returns its size (0 when no set has a positive gain) */
static int sbm_upper_set(sbm_model *model, int *cells, int count, double t){

    int K = model->K;

    for(int r = 0; r < K; r++){
        model->demand[r] = 0.0;
    }
    for(int c = 0; c < count; c++){
        int cell = cells[c], r = cell % K, other = cell / K;
        double gain = (model->dyads[cell] + SBM_PRIOR) *
                      (model->probability[cell] - t);
        model->member[cell] = 1;
        model->supply[cell] = 0.0;
        model->flow[2 * cell] = model->flow[2 * cell + 1] = 0.0;
        if(r != other){
            model->supply[cell] = fmax(gain, 0.0);
        }else{
            model->demand[r] = fmax(-gain, 0.0);
        }
    }

    /* Augment until no path remains; the last search marks the upper set */
    int found = 1;
    while(found){

        found = 0;
        int head = 0, tail = 0, end = -1;
        for(int r = 0; r < K; r++){
            model->block_parent[r] = -1;
        }
        for(int c = 0; c < count; c++){
            int cell = cells[c];
            model->reached[cell] = model->supply[cell] > SBM_FLOW_MINIMUM;
            if(model->reached[cell]){
                model->cell_parent[cell] = -1;
                model->queue[tail++] = cell;
            }
        }

        /* Breadth-first search */
        while(head < tail && !found){
            int cell = model->queue[head++];
            for(int side = 0; side < 2 && !found; side++){
                int r = side == 0 ? cell % K : cell / K;
                if(!model->member[r + r * K] || model->block_parent[r] >= 0){
                    continue;
                }
                model->block_parent[r] = cell;
                if(model->demand[r] > SBM_FLOW_MINIMUM){
                    found = 1;
                    end = r;
                    break;
                }
                /* Cells sending flow to this diagonal could send it elsewhere */
                for(int u = 0; u < K; u++){
                    int low = u < r ? u : r, high = u < r ? r : u;
                    int next_cell = low + high * K;
                    if(
                        u != r && model->member[next_cell] &&
                        !model->reached[next_cell] &&
                        model->flow[2 * next_cell + (r == high)] > SBM_FLOW_MINIMUM
                    ){
                        model->reached[next_cell] = 1;
                        model->cell_parent[next_cell] = r;
                        model->queue[tail++] = next_cell;
                    }
                }
            }
        }

        if(found){

            /* Largest amount that the path can carry */
            double amount = model->demand[end];
            for(int r = end; ; ){
                int cell = model->block_parent[r];
                int previous = model->cell_parent[cell];
                if(previous < 0){
                    amount = fmin(amount, model->supply[cell]);
                    break;
                }
                amount = fmin(
                    amount, model->flow[2 * cell + (previous == cell / K)]
                );
                r = previous;
            }

            /* Send it */
            model->demand[end] -= amount;
            for(int r = end; ; ){
                int cell = model->block_parent[r];
                int previous = model->cell_parent[cell];
                model->flow[2 * cell + (r == cell / K)] += amount;
                if(previous < 0){
                    model->supply[cell] -= amount;
                    break;
                }
                model->flow[2 * cell + (previous == cell / K)] -= amount;
                r = previous;
            }

        }

    }

    /* Upper set: reached cells and diagonals, and diagonals with a gain */
    double gain = 0.0;
    int upper = 0, lower = 0;
    for(int c = 0; c < count; c++){
        int cell = cells[c], r = cell % K, other = cell / K;
        double value = (model->dyads[cell] + SBM_PRIOR) *
                       (model->probability[cell] - t);
        int include = r != other ?
            model->reached[cell] : model->block_parent[r] >= 0 || value > 0.0;
        if(include){
            gain += value;
            model->cell_buffer[upper++] = cell;
        }else{
            model->cell_buffer[count - 1 - lower++] = cell;
        }
    }
    for(int c = 0; c < count; c++){
        model->member[cells[c]] = 0;
    }
    for(int c = 0; c < count; c++){
        cells[c] = model->cell_buffer[c];
    }

    return gain > SBM_GAIN_MINIMUM && upper < count ? upper : 0;

}

/* Isotonic regression of the edge probabilities of `cells` */
static void sbm_pool(sbm_model *model, int *cells, int count){

    double total = 0.0, weighted = 0.0;
    for(int c = 0; c < count; c++){
        double weight = model->dyads[cells[c]] + SBM_PRIOR;
        total += weight;
        weighted += weight * model->probability[cells[c]];
    }
    double mean = weighted / total;

    int upper = count > 1 ? sbm_upper_set(model, cells, count, mean) : 0;
    if(upper == 0){
        for(int c = 0; c < count; c++){
            model->probability[cells[c]] = mean;
        }
        return;
    }

    sbm_pool(model, cells, upper);
    sbm_pool(model, cells + upper, count - upper);

}

/* Constrains the edge probabilities (upper triangle) to P[r, r] >= P[r, s] */
static void sbm_order_probabilities(sbm_model *model){

    int K = model->K, violated = 0, count = 0;

    for(int s = 0; s < K; s++){
        for(int r = 0; r <= s; r++){
            int cell = r + s * K;
            model->cell_list[count++] = cell;
            if(
                r < s && (
                    model->probability[cell] > model->probability[r + r * K] ||
                    model->probability[cell] > model->probability[s + s * K]
                )
            ){
                violated = 1;
            }
        }
    }

    if(violated){
        sbm_pool(model, model->cell_list, count);
    }

}

/* =========================================================================
 * sbm_mstep
 *
 * Penalized maximum likelihood parameters (constrained to be assortative if
 * requested) given the labels `z`, the within
 * minus between weight log density of every edge (`difference`), and the
 * log-likelihood (`loglik`) and penalized log-likelihood (`objective`) of `z`
 * under those parameters.
 * ========================================================================= */
static void sbm_mstep(sbm_model *model, const int *z){

    int n = model->n, K = model->K;

    /* Count dyads and edges of every pair of blocks, and collect the log
     * edge weights within and between blocks */
    for(int cell = 0; cell < K * K; cell++){
        model->dyads[cell] = 0.0;
        model->edges[cell] = 0.0;
    }
    model->sample[0].n_own = model->sample[1].n_own = 0;
    int position = 0;
    for(int j = 0; j < n; j++){
        for(int i = j + 1; i < n; i++){
            size_t index = i + (size_t) j * n;
            int low = z[i] < z[j] ? z[i] : z[j];
            int high = z[i] < z[j] ? z[j] : z[i];
            model->dyads[low + high * K]++;
            if(model->edge[index]){
                model->edges[low + high * K]++;
                int s = low != high;
                model->sample[s].own[model->sample[s].n_own++] = position++;
            }
        }
    }

    /* Edge probabilities */
    double prior_edges = SBM_PRIOR * model->density;
    for(int s = 0; s < K; s++){
        for(int r = 0; r <= s; r++){
            int cell = r + s * K;
            model->probability[cell] = (model->edges[cell] + prior_edges) /
                                       (model->dyads[cell] + SBM_PRIOR);
        }
    }
    if(model->assortative){
        sbm_order_probabilities(model);
    }

    /* Their part of the objective */
    double loglik = 0.0, penalty = 0.0;
    double prior_absent = SBM_PRIOR * (1.0 - model->density);
    for(int s = 0; s < K; s++){
        for(int r = 0; r <= s; r++){
            int cell = r + s * K, mirror = s + r * K;
            double present = model->edges[cell];
            double absent = model->dyads[cell] - present;
            double p = model->probability[cell];
            double log_p = log(p), log_q = log1p(-p);
            loglik += present * log_p + absent * log_q;
            penalty += prior_edges * log_p + prior_absent * log_q;
            model->probability[cell] = model->probability[mirror] = p;
            model->log_absent[cell] = model->log_absent[mirror] = log_q;
            model->logit[cell] = model->logit[mirror] = log_p - log_q;
        }
    }

    /* Weibull parameters of the edge weights */
    double log_shape[2], log_scale[2];
    if(model->use_weights){

        for(int s = 0; s < 2; s++){
            sbm_prepare(&model->sample[s]);
            sbm_weibull(&model->sample[s], &model->shape[s], &model->scale[s]);
        }

        /* A larger mean weight between blocks is not assortative */
        if(
            model->assortative &&
            log(model->scale[0]) + lgammafn(1.0 + 1.0 / model->shape[0]) <
            log(model->scale[1]) + lgammafn(1.0 + 1.0 / model->shape[1])
        ){
            sbm_common_mean(model->sample, model->shape, model->scale);
        }

        for(int s = 0; s < 2; s++){
            log_shape[s] = log(model->shape[s]);
            log_scale[s] = log(model->scale[s]);
        }

        /* Log density of every edge within and between blocks */
        for(int s = 0; s < 2; s++){
            for(int e = 0; e < model->total_edges; e++){
                model->log_density[s][e] = sbm_log_density(
                    model->pooled[e], model->shape[s], log_shape[s], log_scale[s]
                );
            }
        }

        /* Their part of the objective */
        for(int s = 0; s < 2; s++){
            const sbm_sample *sample = &model->sample[s];
            for(int i = 0; i < sample->n_own; i++){
                loglik += model->log_density[s][sample->own[i]];
            }
            for(int e = 0; e < model->total_edges; e++){
                penalty += sample->prior_weight * model->log_density[s][e];
            }
        }

    }else{

        /* Equal weights hold no information about the blocks */
        for(int s = 0; s < 2; s++){
            model->shape[s] = NA_REAL;
            model->scale[s] = NA_REAL;
        }

    }

    /* Within minus between weight log density of every edge */
    position = 0;
    for(int j = 0; j < n; j++){

        /* A node is not a dyad with itself */
        model->difference[j + (size_t) j * n] = 0.0;

        for(int i = j + 1; i < n; i++){
            size_t index = i + (size_t) j * n;
            size_t mirror = j + (size_t) i * n;
            double difference = 0.0;
            if(model->edge[index]){
                if(model->use_weights){
                    difference = model->log_density[0][position] -
                                 model->log_density[1][position];
                }
                position++;
            }
            model->difference[index] = model->difference[mirror] = difference;
        }

    }

    /* Block sizes and proportions (no block is ever empty) */
    for(int r = 0; r < K; r++){
        model->counts[r] = 0;
    }
    for(int i = 0; i < n; i++){
        model->counts[z[i]]++;
    }
    for(int r = 0; r < K; r++){
        model->pi[r] = (double) model->counts[r] / n;
        model->log_pi[r] = log(model->pi[r]);
        loglik += model->counts[r] * model->log_pi[r];
    }

    model->loglik = loglik;
    model->objective = loglik + penalty;

}

/* =========================================================================
 * sbm_sweep
 *
 * Visits the nodes in `order` and moves each to its best block with all other
 * labels (and the parameters) held fixed. With n[s] the number of other nodes
 * in block s and e[s] the number of edges from node i to them, the score of
 * block r for node i is
 *
 *   log(pi[r]) + sum over s of (n[s] * log(1 - P[r, s]) + e[s] * logit(P[r, s]))
 *     + sum over j with z[j] == r of difference[i, j]
 *
 * which differs from the log-likelihood of placing i in r by a constant. A
 * node never leaves a block that would become empty. Labels are updated
 * immediately. Returns 1 if any node moved.
 * ========================================================================= */
static int sbm_sweep(sbm_model *model, int *z, const int *order){

    int n = model->n, K = model->K, changed = 0;

    for(int t = 0; t < n; t++){

        int i = order[t];
        int current = z[i];

        /* Edges and weight differences of node i with each block */
        for(int r = 0; r < K; r++){
            model->score[r] = model->log_pi[r];
            model->node_edges[r] = 0.0;
        }
        for(int j = 0; j < n; j++){
            size_t index = j + (size_t) i * n;
            model->node_edges[z[j]] += model->edge[index];
            model->score[z[j]] += model->difference[index];
        }

        /* Score every block */
        for(int s = 0; s < K; s++){
            double others = model->counts[s] - (s == current);
            double present = model->node_edges[s];
            for(int r = 0; r < K; r++){
                int cell = r + s * K;
                model->score[r] += others * model->log_absent[cell] +
                                   present * model->logit[cell];
            }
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
 * Returns the objective of the final labels */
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

    return model->objective;

}

/* Random integer from 0 to `n` - 1 */
static int sbm_random(int n, xoshiro256_state *state){
    return (int) (next(state) % (uint64_t) n);
}

/* Number of nodes in each block */
static void sbm_count(const int *z, int n, int K, int *counts){

    for(int r = 0; r < K; r++){
        counts[r] = 0;
    }
    for(int i = 0; i < n; i++){
        counts[z[i]]++;
    }

}

/* =========================================================================
 * Starting labels and kicks
 *
 * Every function leaves each block with at least one node.
 * ========================================================================= */

/* Random labels with nearly equal block sizes */
static void sbm_balanced_start(int *z, int n, int K, xoshiro256_state *state){

    for(int i = 0; i < n; i++){
        z[i] = i % K;
    }
    sbm_shuffle(z, n, state);

}

/* Random labels with random block sizes, every composition of n into K sizes
 * being equally likely: K - 1 distinct cut points split the n positions.
 * `cuts` is workspace of length n */
static void sbm_unequal_start(
    int *z, int n, int K, int *cuts, xoshiro256_state *state
){

    /* Choose the positions (1 to n - 1) after which a new block begins */
    for(int i = 0; i < n - 1; i++){
        cuts[i] = i < K - 1;
    }
    sbm_shuffle(cuts, n - 1, state);

    int block = 0;
    for(int i = 0; i < n; i++){
        z[i] = block;
        if(i < n - 1){
            block += cuts[i];
        }
    }
    sbm_shuffle(z, n, state);

}

/* Moves `size` random nodes to a different random block, then refills any
 * emptied block with a random node of a block that has more than one.
 * `nodes` is workspace of length n; requires 1 < K < n */
static void sbm_relabel_kick(
    int *z, int n, int K, int size, int *counts, int *nodes,
    xoshiro256_state *state
){

    for(int i = 0; i < n; i++){
        nodes[i] = i;
    }
    sbm_shuffle(nodes, n, state);
    for(int s = 0; s < size; s++){
        int i = nodes[s];
        z[i] = (z[i] + 1 + sbm_random(K - 1, state)) % K;
    }

    sbm_count(z, n, K, counts);
    for(int r = 0; r < K; r++){
        while(counts[r] == 0){
            int i = sbm_random(n, state);
            if(counts[z[i]] > 1){
                counts[z[i]]--;
                counts[r]++;
                z[i] = r;
            }
        }
    }

}

/* Merges one block into another and splits a third in two: a random node of
 * the split block takes its neighbors there into the freed block (or a random
 * part of the block goes when that would move none or all of it). `nodes` is
 * workspace of length n; requires 2 < K < n */
static void sbm_merge_split_kick(
    const int *edge, int *z, int n, int K, int *counts, int *nodes,
    xoshiro256_state *state
){

    sbm_count(z, n, K, counts);

    /* Block to split: any with at least two nodes */
    int split;
    do{
        split = sbm_random(K, state);
    }while(counts[split] < 2);

    /* Blocks to merge: two other blocks */
    int kept = (split + 1 + sbm_random(K - 1, state)) % K;
    int freed;
    do{
        freed = sbm_random(K, state);
    }while(freed == split || freed == kept);

    for(int i = 0; i < n; i++){
        if(z[i] == freed){
            z[i] = kept;
        }
    }

    /* Members of the block to split, in random order */
    int members = 0;
    for(int i = 0; i < n; i++){
        if(z[i] == split){
            nodes[members++] = i;
        }
    }
    sbm_shuffle(nodes, members, state);

    /* The first member and its neighbors */
    int first = nodes[0], moving = 1;
    for(int m = 1; m < members; m++){
        moving += edge[first + (size_t) nodes[m] * n];
    }

    if(moving > 1 && moving < members){
        for(int m = 0; m < members; m++){
            if(m == 0 || edge[first + (size_t) nodes[m] * n]){
                z[nodes[m]] = freed;
            }
        }
        return;
    }

    /* A random part */
    int part = 1 + sbm_random(members - 1, state);
    for(int m = 0; m < part; m++){
        z[nodes[m]] = freed;
    }

}

/* =========================================================================
 * r_estimate_sbm
 *
 * Multi-start classification EM followed by a local search on the best
 * solution. Starts alternate between equal and unequal block sizes. Each local
 * search iteration changes the best labels (a "kick"), runs the EM from them,
 * and keeps the result if the objective improves. Kicks alternate between
 * moving `perturb_size` nodes and, with at least three blocks, merging two
 * blocks while splitting a third. There is no local search when the labels
 * cannot differ (one block, or one block per node).
 *
 * `network_r` is a symmetric n x n double matrix of non-negative weights with
 * a zero diagonal. Inputs are checked in R.
 *
 * Returns a named list: membership, loglik, objective, start_objectives,
 * edge_probability (K x K), and weibull (2 x 2: within/between by
 * shape/scale; NA when the weights are not used).
 * ========================================================================= */
SEXP r_estimate_sbm(
    SEXP network_r, SEXP blocks_r, SEXP nstart_r, SEXP ils_iterations_r,
    SEXP perturb_size_r, SEXP tolerance_r, SEXP max_sweeps_r, SEXP assortative_r,
    SEXP seed_r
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
    size_t pairs = (size_t) K * K;
    const double *weight = REAL(network_r);
    sbm_model model;
    model.n = n;
    model.K = K;
    model.assortative = asLogical(assortative_r);
    model.edge = (int *) R_alloc(cells, sizeof(int));
    model.pooled = (double *) R_alloc(dyads, sizeof(double));
    model.probability = (double *) R_alloc(pairs, sizeof(double));
    model.log_absent = (double *) R_alloc(pairs, sizeof(double));
    model.logit = (double *) R_alloc(pairs, sizeof(double));
    model.pi = (double *) R_alloc(K, sizeof(double));
    model.log_pi = (double *) R_alloc(K, sizeof(double));
    model.difference = (double *) R_alloc(cells, sizeof(double));
    model.counts = (int *) R_alloc(K, sizeof(int));
    model.order = (int *) R_alloc(n, sizeof(int));
    model.score = (double *) R_alloc(K, sizeof(double));
    model.node_edges = (double *) R_alloc(K, sizeof(double));
    model.dyads = (double *) R_alloc(pairs, sizeof(double));
    model.edges = (double *) R_alloc(pairs, sizeof(double));
    model.cell_list = (int *) R_alloc(pairs, sizeof(int));
    model.cell_buffer = (int *) R_alloc(pairs, sizeof(int));
    model.member = (int *) R_alloc(pairs, sizeof(int));
    model.reached = (int *) R_alloc(pairs, sizeof(int));
    model.queue = (int *) R_alloc(pairs, sizeof(int));
    model.cell_parent = (int *) R_alloc(pairs, sizeof(int));
    model.block_parent = (int *) R_alloc(K, sizeof(int));
    model.supply = (double *) R_alloc(pairs, sizeof(double));
    model.demand = (double *) R_alloc(K, sizeof(double));
    model.flow = (double *) R_alloc(2 * pairs, sizeof(double));
    for(size_t cell = 0; cell < pairs; cell++){
        model.member[cell] = 0;
    }

    /* Edge existence */
    for(size_t index = 0; index < cells; index++){
        model.edge[index] = weight[index] > tolerance;
    }

    /* Log weights of all edges, and whether they differ */
    model.total_edges = 0;
    model.use_weights = 0;
    for(int j = 0; j < n; j++){
        for(int i = j + 1; i < n; i++){
            size_t index = i + (size_t) j * n;
            if(model.edge[index]){
                double value = log(weight[index]);
                if(model.total_edges > 0 && value != model.pooled[0]){
                    model.use_weights = 1;
                }
                model.pooled[model.total_edges++] = value;
            }
        }
    }

    /* Overall edge probability */
    double density = (double) model.total_edges / dyads;
    model.density = fmin(
        fmax(density, SBM_PROBABILITY_MINIMUM), 1.0 - SBM_PROBABILITY_MINIMUM
    );

    /* Weibull samples: log weights relative to the largest, shared by both */
    double maximum = R_NegInf;
    for(int e = 0; e < model.total_edges; e++){
        if(model.pooled[e] > maximum){
            maximum = model.pooled[e];
        }
    }
    double *centered = (double *) R_alloc(model.total_edges, sizeof(double));
    double *power = (double *) R_alloc(model.total_edges, sizeof(double));
    for(int e = 0; e < model.total_edges; e++){
        centered[e] = model.pooled[e] - maximum;
    }
    for(int s = 0; s < 2; s++){
        model.log_density[s] = (double *) R_alloc(model.total_edges, sizeof(double));
        model.sample[s].own = (int *) R_alloc(model.total_edges, sizeof(int));
        model.sample[s].n_all = model.total_edges;
        model.sample[s].centered = centered;
        model.sample[s].power = power;
        model.sample[s].maximum = maximum;
        model.sample[s].prior_weight =
            model.total_edges > 0 ? SBM_PRIOR / model.total_edges : 0.0;
    }

    /* Current and best labels */
    int *z = (int *) R_alloc(n, sizeof(int));
    int *best_z = (int *) R_alloc(n, sizeof(int));

    /* Objective of each start */
    SEXP start_objectives_r = PROTECT(allocVector(REALSXP, nstart));
    double *start_objectives = REAL(start_objectives_r);

    /* Workspace of the starts and kicks */
    int *nodes = (int *) R_alloc(n, sizeof(int));

    /* Multi-start */
    double best_objective = R_NegInf;
    for(int start = 0; start < nstart; start++){

        R_CheckUserInterrupt();

        /* Random labels, alternating between equal and unequal block sizes */
        if(start % 2 == 0){
            sbm_balanced_start(z, n, K, &state);
        }else{
            sbm_unequal_start(z, n, K, nodes, &state);
        }

        double objective = sbm_cem(&model, z, max_sweeps, &state);
        start_objectives[start] = objective;

        /* Keep the best solution */
        if(start == 0 || objective > best_objective + SBM_MARGIN){
            best_objective = objective;
            for(int i = 0; i < n; i++){
                best_z[i] = z[i];
            }
        }

    }

    /* Local search around the best solution */
    int size = perturb_size < n ? perturb_size : n;
    int iterations = K > 1 && K < n ? ils_iterations : 0;
    for(int iteration = 0; iteration < iterations; iteration++){

        R_CheckUserInterrupt();

        for(int i = 0; i < n; i++){
            z[i] = best_z[i];
        }
        if(K > 2 && iteration % 2 == 1){
            sbm_merge_split_kick(
                model.edge, z, n, K, model.counts, nodes, &state
            );
        }else{
            sbm_relabel_kick(z, n, K, size, model.counts, nodes, &state);
        }

        /* Accept only improvements */
        double objective = sbm_cem(&model, z, max_sweeps, &state);
        if(objective > best_objective + SBM_MARGIN){
            best_objective = objective;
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
    SEXP probability_r = PROTECT(allocMatrix(REALSXP, K, K));
    for(size_t cell = 0; cell < pairs; cell++){
        REAL(probability_r)[cell] = model.probability[cell];
    }

    /* Weibull parameters (column-major: shapes, then scales) */
    SEXP weibull_r = PROTECT(allocMatrix(REALSXP, 2, 2));
    REAL(weibull_r)[0] = model.shape[0];
    REAL(weibull_r)[1] = model.shape[1];
    REAL(weibull_r)[2] = model.scale[0];
    REAL(weibull_r)[3] = model.scale[1];

    SEXP loglik_r = PROTECT(ScalarReal(model.loglik));
    SEXP objective_r = PROTECT(ScalarReal(model.objective));

    /* Named return list */
    const char *names[] = {
        "membership", "loglik", "objective", "start_objectives",
        "edge_probability", "weibull", ""
    };
    SEXP result = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(result, 0, membership_r);
    SET_VECTOR_ELT(result, 1, loglik_r);
    SET_VECTOR_ELT(result, 2, objective_r);
    SET_VECTOR_ELT(result, 3, start_objectives_r);
    SET_VECTOR_ELT(result, 4, probability_r);
    SET_VECTOR_ELT(result, 5, weibull_r);

    /* start_objectives, membership, probability, weibull, loglik, objective,
     * result */
    UNPROTECT(7);

    return result;

}
