/*
 * sbm.c
 * -----
 * C backend for `estimate_sbm`: a stochastic block model with one edge
 * probability for every block and pair of blocks, fitted by classification
 * (hard-assignment) EM.
 *
 * Model (for nodes i < j):
 *
 *   block labels     z[i] ~ Categorical(1 / K, ..., 1 / K)
 *   edge existence   E[i, j] ~ Bernoulli(P[z[i], z[j]])
 *   edge weight      |W[i, j]| given E[i, j] = 1 ~ Normal(mean_s, variance_s)
 *   edge sign        W[i, j] < 0 given E[i, j] = 1 ~ Bernoulli(Q_s)
 *
 * where P is a symmetric K x K matrix and s = "in" when z[i] == z[j] and "out"
 * otherwise. Every block has at least `min_size` nodes. This mirrors
 * `simulate_sbm`, where blocks have at least three nodes, the edges follow a
 * density matrix, the strongest weights lie within blocks, and only edges
 * between blocks are negative. The signs are used only when some, but not
 * all, edges are negative.
 *
 * The objective is the complete-data log-likelihood plus the log of a weak
 * prior (a penalized likelihood), maximized over both the labels and the
 * parameters. The prior gives each estimate the weight of `SBM_PRIOR`
 * observations: dyads with the overall edge probability to every cell of P,
 * edge weights spread evenly over all edges to both normal fits, and edges with
 * the overall proportion of negative edges to both sign probabilities. Estimates
 * therefore stay defined, and vary continuously, when a cell or class has
 * little or no data. A normal prior with precision `tau` further pulls every
 * cell of P toward the density of its class (cells within blocks, or cells
 * between blocks), which stabilizes the small cells of small blocks.
 *
 * An assortative fit further requires that every block is at least as dense as
 * its connections with any other block (P[r, r] >= P[r, s]), that the mean
 * weight within blocks is at least the mean weight between blocks, and that
 * negative edges are not more likely within blocks than between them.
 *
 * The weights are standardized once (divided by the largest, then centered and
 * scaled to unit variance over all edges), so that a normal fit only needs the
 * count, sum and sum of squares of the edges of each class.
 *
 * Absent edges add nothing to the weight terms, so the M-step and the sweeps
 * loop over the edges (an edge list and the adjacency lists of the nodes) and
 * not over all pairs of nodes.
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
#include <Rmath.h>   /* M_PI */
#include "xoshiro.h"

/* A node moves (and a new solution replaces the best one) only when its
 * objective is higher by more than this margin, so that rounding error cannot
 * decide between tied solutions */
#define SBM_MARGIN 1e-10

/* Smallest variance of the standardized weights (their overall variance is 1) */
#define SBM_VARIANCE_MINIMUM 1e-14

/* Weight of the prior, in pseudo-observations */
#define SBM_PRIOR 1.0

/* Keeps the overall edge probability of empty and complete networks away from
 * 0 and 1 */
#define SBM_PROBABILITY_MINIMUM 1e-06

/* Tolerances of the maximum flow in the constrained edge probabilities: flow
 * that counts as none, and the gain required to split a set of cells */
#define SBM_FLOW_MINIMUM 1e-12
#define SBM_GAIN_MINIMUM 1e-10

/* Data, parameters, and workspace for one model */
typedef struct {

    /* Data */
    int n;                /* number of nodes */
    int K;                /* number of blocks */
    int assortative;      /* constrain to assortative parameters */
    int min_size;         /* smallest number of nodes in a block */
    int *edge;            /* n x n edge indicators */
    int total_edges;      /* number of edges */
    int use_weights;      /* 0 without edges or when all weights are equal */
    double density;       /* overall edge probability (prior mean) */
    double tau;           /* precision of the normal prior on the edge probabilities (0: none) */
    int use_signs;        /* 0 unless some, but not all, edges are negative */
    double negative_density; /* overall proportion of negative edges (prior mean) */

    /* Edges, in column-major order of their node pairs (i > j) */
    int *edge_i;          /* larger node of each edge */
    int *edge_j;          /* smaller node of each edge */

    /* Adjacency lists: the neighbors of node i, in increasing order, are
     * adjacent_node[adjacent_start[i]] to adjacent_node[adjacent_start[i + 1] - 1],
     * and adjacent_edge gives the index of the edge to each of them */
    int *adjacent_start;  /* n + 1 */
    int *adjacent_node;   /* 2 x edges */
    int *adjacent_edge;   /* 2 x edges */

    /* Signs */
    int *negative;        /* whether each edge is negative */

    /* Weights */
    double *standardized; /* standardized weights of all edges */
    double sum_standardized; /* their sum (0 up to rounding) */
    double sum_square;    /* sum of their squares */
    double prior_weight;  /* weight of each pseudo-observation of the weights */
    double top, offset, spread; /* weight = top * (offset + spread * standardized) */
    double log_shift;     /* log density of a weight minus that of its standardized value */

    /* Parameters (set by the M-step) */
    double *probability;  /* K x K edge probabilities */
    double *log_absent;   /* K x K log(1 - probability) */
    double *logit;        /* K x K log odds of an edge */
    double mean[2];       /* mean of the standardized weights (within, between) */
    double variance[2];   /* variance of the standardized weights (within, between) */
    double negative_probability[2]; /* probability that an edge is negative (within, between) */
    double *difference;   /* within minus between weight log density of each edge */
    double loglik;        /* complete-data log-likelihood */
    double objective;     /* log-likelihood plus log prior */
    int converged;        /* whether the last EM run ended without moves */

    /* Workspace */
    int *counts;          /* K block sizes */
    int *order;           /* n node order */
    double *score;        /* K block scores, then K workspace of the swaps */
    double *node_edges;   /* K edges from one node to each block */
    double *dyads;        /* K x K dyad counts (upper triangle) */
    double *edges;        /* K x K edge counts (upper triangle) */
    int class_n[2];       /* edges within and between blocks */
    double class_sum[2];  /* sum of their standardized weights */
    double class_square[2]; /* sum of their squares */
    int class_negative[2];  /* their negative edges */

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

/* =========================================================================
 * sbm_normal
 *
 * Maximum likelihood normal parameters of the standardized weights within and
 * between blocks, from the count, sum and sum of squares of the weights of each
 * class plus the pseudo-observations (every edge, in total weight
 * `SBM_PRIOR`). Each class has its own mean and variance. If the mean weight
 * between blocks is larger and the fit must be assortative, the constrained
 * maximum has a common mean (and separate variances); it is found by
 * alternating between the common mean given the variances (their precision
 * weighted mean) and the variances given the mean, each exact, so that the
 * likelihood never decreases.
 * ========================================================================= */
static void sbm_normal(sbm_model *model){

    double total[2], sum[2], square[2];
    for(int s = 0; s < 2; s++){
        total[s] = model->class_n[s] + SBM_PRIOR;
        sum[s] = model->class_sum[s] + model->prior_weight * model->sum_standardized;
        square[s] = model->class_square[s] + model->prior_weight * model->sum_square;
        model->mean[s] = sum[s] / total[s];
        model->variance[s] = fmax(
            square[s] / total[s] - model->mean[s] * model->mean[s], SBM_VARIANCE_MINIMUM
        );
    }

    if(model->assortative && model->mean[0] < model->mean[1]){

        double mean = (sum[0] + sum[1]) / (total[0] + total[1]);
        for(int iteration = 0; iteration < 1000; iteration++){
            double precision[2];
            for(int s = 0; s < 2; s++){
                precision[s] = 1.0 / fmax(
                    square[s] / total[s] - 2.0 * mean * sum[s] / total[s] + mean * mean,
                    SBM_VARIANCE_MINIMUM
                );
            }
            double next = (sum[0] * precision[0] + sum[1] * precision[1]) /
                          (total[0] * precision[0] + total[1] * precision[1]);
            int done = fabs(next - mean) <= 1e-15 * (1.0 + fabs(mean));
            mean = next;
            if(done){
                break;
            }
        }

        for(int s = 0; s < 2; s++){
            model->mean[s] = mean;
            model->variance[s] = fmax(
                square[s] / total[s] - 2.0 * mean * sum[s] / total[s] + mean * mean,
                SBM_VARIANCE_MINIMUM
            );
        }

    }

}

/* =========================================================================
 * sbm_signs
 *
 * Probability that an edge is negative within and between blocks, from the
 * negative edges and edges of each class plus one pseudo-edge that is negative
 * with the overall proportion of negative edges. If negative edges are more
 * common within blocks and the fit must be assortative, the constrained maximum
 * is the pooled proportion (the prior terms are binomial as well).
 * ========================================================================= */
static void sbm_signs(sbm_model *model){

    double prior_negative = SBM_PRIOR * model->negative_density;
    for(int s = 0; s < 2; s++){
        model->negative_probability[s] = (model->class_negative[s] + prior_negative) /
                                         (model->class_n[s] + SBM_PRIOR);
    }

    if(
        model->assortative &&
        model->negative_probability[0] > model->negative_probability[1]
    ){
        double pooled = (
            model->class_negative[0] + model->class_negative[1] + 2.0 * prior_negative
        ) / (model->class_n[0] + model->class_n[1] + 2.0 * SBM_PRIOR);
        model->negative_probability[0] = model->negative_probability[1] = pooled;
    }

}

/* Edge probability under the normal prior: the maximizer of
 *
 *   e log(P) + (n - e) log(1 - P) - tau (P - c)^2 / 2
 *
 * where e and n are the (pseudo-)edges and (pseudo-)dyads of a cell and c is the
 * center of the prior. The score is strictly decreasing on (0, 1), so its root
 * is unique; it is found by Newton's method, safeguarded by bisection */
static double sbm_prior_probability(double e, double n, double c, double tau){

    double lower = 1e-15, upper = 1.0 - 1e-15;
    double p = fmin(fmax(e / n, lower), upper);

    for(int it = 0; it < 60; it++){
        double score = e / p - (n - e) / (1.0 - p) - tau * (p - c);
        if(score > 0.0){
            lower = p;
        }else{
            upper = p;
        }
        double slope = -e / (p * p) - (n - e) / ((1.0 - p) * (1.0 - p)) - tau;
        double next = p - score / slope;
        if(!(next > lower && next < upper)){
            next = 0.5 * (lower + upper);
        }
        int done = fabs(next - p) < 1e-15;
        p = next;
        if(done){
            break;
        }
    }

    return p;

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
 * Estimates the parameters from the labels `z`:
 *
 *   - the edge probability of every pair of blocks, from its edges and dyads,
 *     the prior of one pseudo-dyad at the overall density, and the normal prior
 *     toward the density of its class (`tau`), projected onto the assortative
 *     constraint if requested;
 *   - the normal mean and variance of the weights within and between blocks
 *     (`sbm_normal`);
 *   - the probability that an edge is negative within and between blocks
 *     (`sbm_signs`).
 *
 * It sets the log-likelihood of `z` (`loglik`, without the prior), the
 * penalized log-likelihood (`objective`, the value that is maximized), the
 * block sizes, and the within minus between log density of the weight and
 * sign of every edge (`difference`, used by the sweeps).
 * ========================================================================= */
static void sbm_mstep(sbm_model *model, const int *z){

    int n = model->n, K = model->K;

    /* Block sizes (no block is ever empty) */
    for(int r = 0; r < K; r++){
        model->counts[r] = 0;
    }
    for(int i = 0; i < n; i++){
        model->counts[z[i]]++;
    }

    /* Dyads of every pair of blocks (upper triangle) */
    for(int cell = 0; cell < K * K; cell++){
        model->dyads[cell] = 0.0;
        model->edges[cell] = 0.0;
    }
    for(int s = 0; s < K; s++){
        for(int r = 0; r < s; r++){
            model->dyads[r + s * K] = (double) model->counts[r] * model->counts[s];
        }
        model->dyads[s + s * K] = (double) model->counts[s] * (model->counts[s] - 1) / 2.0;
    }

    /* Edges of every pair of blocks, and the standardized edge weights within
     * and between blocks */
    for(int s = 0; s < 2; s++){
        model->class_n[s] = 0;
        model->class_sum[s] = 0.0;
        model->class_square[s] = 0.0;
        model->class_negative[s] = 0;
    }
    for(int e = 0; e < model->total_edges; e++){
        int a = z[model->edge_i[e]], b = z[model->edge_j[e]];
        int low = a < b ? a : b;
        int high = a < b ? b : a;
        model->edges[low + high * K]++;
        int s = low != high;
        double value = model->standardized[e];
        model->class_n[s]++;
        model->class_sum[s] += value;
        model->class_square[s] += value * value;
        model->class_negative[s] += model->negative[e];
    }

    /* Edge probabilities */
    double prior_edges = SBM_PRIOR * model->density;

    /* Centers of the normal prior: the density of the cells within blocks and
     * of the cells between blocks (with the pseudo-observations) */
    double center[2] = {model->density, model->density};
    if(model->tau > 0.0){
        double edges_in = prior_edges, dyads_in = SBM_PRIOR;
        double edges_out = prior_edges, dyads_out = SBM_PRIOR;
        for(int s = 0; s < K; s++){
            for(int r = 0; r <= s; r++){
                int cell = r + s * K;
                if(r == s){
                    edges_in += model->edges[cell];
                    dyads_in += model->dyads[cell];
                }else{
                    edges_out += model->edges[cell];
                    dyads_out += model->dyads[cell];
                }
            }
        }
        center[0] = edges_in / dyads_in;
        center[1] = edges_out / dyads_out;
    }

    for(int s = 0; s < K; s++){
        for(int r = 0; r <= s; r++){
            int cell = r + s * K;
            if(model->tau > 0.0){
                model->probability[cell] = sbm_prior_probability(
                    model->edges[cell] + prior_edges, model->dyads[cell] + SBM_PRIOR,
                    center[r != s], model->tau
                );
            }else{
                model->probability[cell] = (model->edges[cell] + prior_edges) /
                                           (model->dyads[cell] + SBM_PRIOR);
            }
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
            if(model->tau > 0.0){
                double distance = p - center[r != s];
                penalty -= 0.5 * model->tau * distance * distance;
            }
            model->probability[cell] = model->probability[mirror] = p;
            model->log_absent[cell] = model->log_absent[mirror] = log_q;
            model->logit[cell] = model->logit[mirror] = log_p - log_q;
        }
    }

    /* Normal parameters of the edge weights */
    if(model->use_weights){

        sbm_normal(model);

        /* Their part of the objective: the own edges, and every edge weighted
         * by the prior. The log density of a weight is that of its
         * standardized value minus `log_shift` */
        for(int s = 0; s < 2; s++){
            double mean = model->mean[s], variance = model->variance[s];
            double constant = -0.5 * log(2.0 * M_PI * variance) - model->log_shift;
            double own = model->class_n[s] * constant - (
                model->class_square[s] - 2.0 * mean * model->class_sum[s] +
                model->class_n[s] * mean * mean
            ) / (2.0 * variance);
            double all = model->total_edges * constant - (
                model->sum_square - 2.0 * mean * model->sum_standardized +
                model->total_edges * mean * mean
            ) / (2.0 * variance);
            loglik += own;
            penalty += model->prior_weight * all;
        }

    }else{

        /* Equal weights hold no information about the blocks */
        for(int s = 0; s < 2; s++){
            model->mean[s] = NA_REAL;
            model->variance[s] = NA_REAL;
        }

    }

    /* Probabilities of negative edges */
    double sign_negative = 0.0, sign_positive = 0.0;
    if(model->use_signs){

        sbm_signs(model);

        /* Their part of the objective: the own edges, and one pseudo-edge per
         * class that is negative with the overall proportion */
        for(int s = 0; s < 2; s++){
            double log_q = log(model->negative_probability[s]);
            double log_r = log1p(-model->negative_probability[s]);
            loglik += model->class_negative[s] * log_q +
                      (model->class_n[s] - model->class_negative[s]) * log_r;
            penalty += SBM_PRIOR * (
                model->negative_density * log_q +
                (1.0 - model->negative_density) * log_r
            );
        }

        /* Within minus between log probability of a negative and of a
         * positive edge */
        sign_negative = log(model->negative_probability[0]) -
                        log(model->negative_probability[1]);
        sign_positive = log1p(-model->negative_probability[0]) -
                        log1p(-model->negative_probability[1]);

    }else{

        for(int s = 0; s < 2; s++){
            model->negative_probability[s] = NA_REAL;
        }

    }

    /* Within minus between log density of the weight and sign of every edge
     * (stays 0 when neither the weights nor the signs are used) */
    if(model->use_weights || model->use_signs){
        double half_log = 0.0, within_scale = 1.0, between_scale = 1.0;
        if(model->use_weights){
            half_log = 0.5 * log(model->variance[1] / model->variance[0]);
            within_scale = 2.0 * model->variance[0];
            between_scale = 2.0 * model->variance[1];
        }
        for(int e = 0; e < model->total_edges; e++){
            double value = 0.0;
            if(model->use_weights){
                double within = model->standardized[e] - model->mean[0];
                double between = model->standardized[e] - model->mean[1];
                value = half_log - within * within / within_scale +
                        between * between / between_scale;
            }
            if(model->use_signs){
                value += model->negative[e] ? sign_negative : sign_positive;
            }
            model->difference[e] = value;
        }
    }

    /* Every block is equally likely a priori, so the labels add the same amount
     * to every partition and favor neither equal nor unequal block sizes */
    loglik -= n * log((double) K);

    model->loglik = loglik;
    model->objective = loglik + penalty;

}

/* Score of block `to` minus that of block `from` for node j (as in
 * `sbm_sweep`, with all other labels held fixed). Uses `node_edges` and
 * `block_difference` (length K) as workspace */
static double sbm_move_gain(
    sbm_model *model, const int *z, int j, int from, int to,
    double *block_difference
){

    int K = model->K, current = z[j];

    for(int r = 0; r < K; r++){
        model->node_edges[r] = 0.0;
        block_difference[r] = 0.0;
    }
    for(int k = model->adjacent_start[j]; k < model->adjacent_start[j + 1]; k++){
        int block = z[model->adjacent_node[k]];
        model->node_edges[block] += 1.0;
        block_difference[block] += model->difference[model->adjacent_edge[k]];
    }

    double gain = block_difference[to] - block_difference[from];
    for(int s = 0; s < K; s++){
        double others = model->counts[s] - (s == current);
        double present = model->node_edges[s];
        gain += others * (model->log_absent[to + s * K] - model->log_absent[from + s * K]) +
                present * (model->logit[to + s * K] - model->logit[from + s * K]);
    }

    return gain;

}

/* Log-likelihood of the dyad of nodes i and j (up to a constant) when they are
 * in blocks r and s */
static double sbm_dyad_term(sbm_model *model, int i, int j, int r, int s){

    int K = model->K, cell = r + s * K;

    if(!model->edge[i + (size_t) j * model->n]){
        return model->log_absent[cell];
    }

    double term = model->log_absent[cell] + model->logit[cell];
    if(r == s){
        for(int k = model->adjacent_start[i]; k < model->adjacent_start[i + 1]; k++){
            if(model->adjacent_node[k] == j){
                term += model->difference[model->adjacent_edge[k]];
                break;
            }
        }
    }

    return term;

}

/* =========================================================================
 * sbm_sweep
 *
 * Visits the nodes in `order` and moves each to its best block with all other
 * labels (and the parameters) held fixed. With n[s] the number of other nodes
 * in block s and e[s] the number of edges from node i to them, the score of
 * block r for node i is
 *
 *   sum over s of (n[s] * log(1 - P[r, s]) + e[s] * logit(P[r, s]))
 *     + sum over the neighbors j of i with z[j] == r of difference[edge (i, j)]
 *
 * which differs from the log-likelihood of placing i in r by a constant. A
 * node never leaves a block that would fall below `min_size` nodes. With
 * `min_size` > 1, a node held back only by that minimum instead swaps with the
 * node of its best block that gives the largest increase of the
 * log-likelihood, if any (otherwise, when every block has the minimum size, no
 * node could ever move). Labels are updated immediately. Returns 1 if any node
 * moved.
 * ========================================================================= */
static int sbm_sweep(sbm_model *model, int *z, const int *order){

    int n = model->n, K = model->K, changed = 0;
    double *block_difference = model->score + K;

    for(int t = 0; t < n; t++){

        int i = order[t];
        int current = z[i];

        /* Edges and weight differences of node i with each block */
        for(int r = 0; r < K; r++){
            model->score[r] = 0.0;
            model->node_edges[r] = 0.0;
        }
        for(int k = model->adjacent_start[i]; k < model->adjacent_start[i + 1]; k++){
            int block = z[model->adjacent_node[k]];
            model->node_edges[block] += 1.0;
            model->score[block] += model->difference[model->adjacent_edge[k]];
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

        /* Best block: the highest score, the first among scores that are equal
         * within the margin */
        int best = 0;
        for(int r = 1; r < K; r++){
            if(model->score[r] > model->score[best] + SBM_MARGIN){
                best = r;
            }
        }

        /* Move if clearly better and the current block keeps its minimum size */
        if(
            model->score[best] > model->score[current] + SBM_MARGIN &&
            model->counts[current] > model->min_size
        ){
            model->counts[current]--;
            model->counts[best]++;
            z[i] = best;
            changed = 1;
        }else if(
            model->min_size > 1 &&
            model->score[best] > model->score[current] + SBM_MARGIN
        ){

            /* Swap with a node of the best block: the gain of each move, minus
             * their dyad counted at the labels before the swap, plus their
             * dyad after it (between blocks, as before) */
            double gain_i = model->score[best] - model->score[current];
            int partner = -1;
            double partner_gain = SBM_MARGIN;
            for(int j = 0; j < n; j++){
                if(z[j] != best){
                    continue;
                }
                double gain = gain_i + sbm_move_gain(
                    model, z, j, best, current, block_difference
                ) - sbm_dyad_term(model, i, j, best, best) -
                    sbm_dyad_term(model, i, j, current, current) +
                    2.0 * sbm_dyad_term(model, i, j, current, best);
                if(gain > partner_gain){
                    partner_gain = gain;
                    partner = j;
                }
            }

            if(partner >= 0){
                z[i] = best;
                z[partner] = current;
                changed = 1;
            }

        }

    }

    return changed;

}

/* One classification EM run from the labels `z` (updated in place).
 * Returns the objective of the final labels, and sets `model->converged` when
 * the run ended without moves.
 *
 * A local search run that returns to the `incumbent` labels (the converged
 * best solution) cannot end anywhere else: the parameters are those of the
 * incumbent, which no node leaves. The run then stops, returns
 * `incumbent_objective` (no improvement), and draws the random node order of
 * the sweep it skips so that the random number stream is unchanged. Starts
 * pass a NULL `incumbent` */
static double sbm_cem(
    sbm_model *model, int *z, int max_sweeps, xoshiro256_state *state,
    const int *incumbent, double incumbent_objective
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

        /* Back at the incumbent: nothing more can change */
        if(incumbent != NULL && changed && sweep + 1 < max_sweeps){
            int same = 1;
            for(int i = 0; same && i < model->n; i++){
                same = z[i] == incumbent[i];
            }
            if(same){
                for(int i = 0; i < model->n; i++){
                    model->order[i] = i;
                }
                sbm_shuffle(model->order, model->n, state);
                model->converged = 1;
                return incumbent_objective;
            }
        }

    }

    /* Without a move in the last sweep, the parameters already match `z` */
    model->converged = !changed;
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
 * Every function leaves each block with at least `min_size` nodes (callers
 * ensure that K * min_size <= n). With `min_size` = 1, the labels and the
 * random numbers drawn are those of the functions without a minimum.
 * ========================================================================= */

/* Random labels with nearly equal block sizes */
static void sbm_balanced_start(int *z, int n, int K, xoshiro256_state *state){

    for(int i = 0; i < n; i++){
        z[i] = i % K;
    }
    sbm_shuffle(z, n, state);

}

/* Random labels with random block sizes, every composition of n into K sizes
 * of at least `min_size` being equally likely: K - 1 distinct cut points split
 * m = n - K * (min_size - 1) positions into K positive parts, and every part
 * gains min_size - 1 nodes. `cuts` is workspace of length n */
static void sbm_unequal_start(
    int *z, int n, int K, int min_size, int *cuts, xoshiro256_state *state
){

    /* Choose the positions (1 to m - 1) after which a new block begins */
    int m = n - K * (min_size - 1);
    for(int i = 0; i < m - 1; i++){
        cuts[i] = i < K - 1;
    }
    sbm_shuffle(cuts, m - 1, state);

    /* Each block takes its part plus min_size - 1 nodes */
    int block = 0, size = min_size - 1;
    for(int i = 0; i < n; i++){
        z[i] = block;
        if(size > 0){
            size--;
        }else if(i < n - 1){
            /* Position among the m positions: the nodes so far without the
             * min_size - 1 added to each block up to this one */
            int position = i - (block + 1) * (min_size - 1);
            if(position < m - 1 && cuts[position]){
                block++;
                size = min_size - 1;
            }
        }
    }
    sbm_shuffle(z, n, state);

}

/* Moves `size` random nodes to a different random block, then refills any
 * block below `min_size` with random nodes of blocks above it. `nodes` is
 * workspace of length n; requires 1 < K < n */
static void sbm_relabel_kick(
    int *z, int n, int K, int size, int min_size, int *counts, int *nodes,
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
        while(counts[r] < min_size){
            int i = sbm_random(n, state);
            if(counts[z[i]] > min_size){
                counts[z[i]]--;
                counts[r]++;
                z[i] = r;
            }
        }
    }

}

/* Whether some block has at least 2 * `min_size` nodes, so that it can be
 * split by `sbm_merge_split_kick` */
static int sbm_can_split(const int *z, int n, int K, int min_size, int *counts){

    sbm_count(z, n, K, counts);
    for(int r = 0; r < K; r++){
        if(counts[r] >= 2 * min_size){
            return 1;
        }
    }
    return 0;

}

/* Merges one block into another and splits a third in two: a random node of
 * the split block takes its neighbors there into the freed block (or a random
 * part of the block goes when that would move none of its neighbors, or leave
 * either part with fewer than `min_size` nodes). `nodes` is workspace of
 * length n; requires 2 < K < n and a block that `sbm_can_split` */
static void sbm_merge_split_kick(
    const int *edge, int *z, int n, int K, int min_size, int *counts, int *nodes,
    xoshiro256_state *state
){

    sbm_count(z, n, K, counts);

    /* Block to split: any with at least two nodes per part */
    int split;
    do{
        split = sbm_random(K, state);
    }while(counts[split] < 2 * min_size);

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

    if(moving > 1 && moving >= min_size && moving <= members - min_size){
        for(int m = 0; m < members; m++){
            if(m == 0 || edge[first + (size_t) nodes[m] * n]){
                z[nodes[m]] = freed;
            }
        }
        return;
    }

    /* A random part */
    int part = min_size + sbm_random(members - 2 * min_size + 1, state);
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
 * blocks while splitting a third (when a block can be split into two parts of
 * at least `min_size_r` nodes). There is no local search when the labels
 * cannot differ (one block, or one block per node).
 *
 * `network_r` is a symmetric n x n double matrix with a zero diagonal; weights
 * with an absolute value above `tolerance_r` are edges, and the sign of an
 * edge is its sign in `network_r`. `tau_r` is the precision of the normal
 * prior on the edge probabilities (0: none). Every block keeps at least
 * `min_size_r` nodes. Inputs are checked in R (K * min_size_r <= n).
 *
 * Returns a named list: membership, loglik, objective, start_objectives,
 * edge_probability (K x K), weights (2 x 2: within/between by mean/standard
 * deviation; NA when the weights are not used), negative (within, between;
 * NA when the signs are not used).
 * ========================================================================= */
SEXP r_estimate_sbm(
    SEXP network_r, SEXP blocks_r, SEXP nstart_r, SEXP ils_iterations_r,
    SEXP perturb_size_r, SEXP tolerance_r, SEXP max_sweeps_r, SEXP assortative_r,
    SEXP seed_r, SEXP tau_r, SEXP min_size_r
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
    model.min_size = asInteger(min_size_r);
    model.tau = asReal(tau_r);
    model.edge = (int *) R_alloc(cells, sizeof(int));
    model.edge_i = (int *) R_alloc(dyads, sizeof(int));
    model.edge_j = (int *) R_alloc(dyads, sizeof(int));
    model.standardized = (double *) R_alloc(dyads, sizeof(double));
    model.negative = (int *) R_alloc(dyads + 1, sizeof(int));
    model.probability = (double *) R_alloc(pairs, sizeof(double));
    model.log_absent = (double *) R_alloc(pairs, sizeof(double));
    model.logit = (double *) R_alloc(pairs, sizeof(double));
    model.counts = (int *) R_alloc(K, sizeof(int));
    model.order = (int *) R_alloc(n, sizeof(int));
    model.score = (double *) R_alloc(2 * (size_t) K, sizeof(double));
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
        model.edge[index] = fabs(weight[index]) > tolerance;
    }

    /* Edges, their absolute weights and signs, and whether the weights
     * differ */
    model.total_edges = 0;
    model.use_weights = 0;
    int negatives = 0;
    for(int j = 0; j < n; j++){
        for(int i = j + 1; i < n; i++){
            size_t index = i + (size_t) j * n;
            if(model.edge[index]){
                double value = fabs(weight[index]);
                model.negative[model.total_edges] = weight[index] < 0.0;
                negatives += weight[index] < 0.0;
                if(model.total_edges > 0 && value != model.standardized[0]){
                    model.use_weights = 1;
                }
                model.edge_i[model.total_edges] = i;
                model.edge_j[model.total_edges] = j;
                model.standardized[model.total_edges++] = value;
            }
        }
    }

    /* Adjacency lists. Edges are in column-major order, so the neighbors of a
     * node are added in increasing order */
    size_t slots = 2 * (size_t) model.total_edges + 1;
    model.adjacent_start = (int *) R_alloc((size_t) n + 1, sizeof(int));
    model.adjacent_node = (int *) R_alloc(slots, sizeof(int));
    model.adjacent_edge = (int *) R_alloc(slots, sizeof(int));
    model.difference = (double *) R_alloc((size_t) model.total_edges + 1, sizeof(double));
    int *cursor = (int *) R_alloc(n, sizeof(int));
    for(int i = 0; i <= n; i++){
        model.adjacent_start[i] = 0;
    }
    for(int e = 0; e < model.total_edges; e++){
        model.adjacent_start[model.edge_i[e] + 1]++;
        model.adjacent_start[model.edge_j[e] + 1]++;
    }
    for(int i = 0; i < n; i++){
        model.adjacent_start[i + 1] += model.adjacent_start[i];
        cursor[i] = model.adjacent_start[i];
    }
    for(int e = 0; e < model.total_edges; e++){
        int a = model.edge_i[e], b = model.edge_j[e];
        model.adjacent_node[cursor[a]] = b;
        model.adjacent_edge[cursor[a]++] = e;
        model.adjacent_node[cursor[b]] = a;
        model.adjacent_edge[cursor[b]++] = e;
    }
    for(int e = 0; e < model.total_edges; e++){
        model.difference[e] = 0.0;
    }

    /* Overall edge probability */
    double density = (double) model.total_edges / dyads;
    model.density = fmin(
        fmax(density, SBM_PROBABILITY_MINIMUM), 1.0 - SBM_PROBABILITY_MINIMUM
    );

    /* Signs hold information about the blocks only when some, but not all,
     * edges are negative */
    model.use_signs = negatives > 0 && negatives < model.total_edges;
    model.negative_density = model.total_edges > 0 ? fmin(
        fmax((double) negatives / model.total_edges, SBM_PROBABILITY_MINIMUM),
        1.0 - SBM_PROBABILITY_MINIMUM
    ) : SBM_PROBABILITY_MINIMUM;

    /* Standardized weights: divided by the largest, then centered and scaled to
     * unit variance (so that nothing overflows or loses precision) */
    model.prior_weight =
        model.total_edges > 0 ? SBM_PRIOR / model.total_edges : 0.0;
    model.top = 1.0;
    model.offset = 0.0;
    model.spread = 1.0;
    model.log_shift = 0.0;
    model.sum_standardized = 0.0;
    model.sum_square = 0.0;
    if(model.use_weights){
        double maximum = 0.0, mean = 0.0, square = 0.0;
        for(int e = 0; e < model.total_edges; e++){
            if(model.standardized[e] > maximum){
                maximum = model.standardized[e];
            }
        }
        for(int e = 0; e < model.total_edges; e++){
            model.standardized[e] /= maximum;
            mean += model.standardized[e];
        }
        mean /= model.total_edges;
        for(int e = 0; e < model.total_edges; e++){
            double centered = model.standardized[e] - mean;
            square += centered * centered;
        }
        double spread = sqrt(square / model.total_edges);
        if(spread > 0.0){
            for(int e = 0; e < model.total_edges; e++){
                model.standardized[e] = (model.standardized[e] - mean) / spread;
                model.sum_standardized += model.standardized[e];
                model.sum_square += model.standardized[e] * model.standardized[e];
            }
            model.top = maximum;
            model.offset = mean;
            model.spread = spread;
            model.log_shift = log(maximum) + log(spread);
        }else{
            model.use_weights = 0;
        }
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
    int best_converged = 0;
    for(int start = 0; start < nstart; start++){

        R_CheckUserInterrupt();

        /* Random labels, alternating between equal and unequal block sizes */
        if(start % 2 == 0){
            sbm_balanced_start(z, n, K, &state);
        }else{
            sbm_unequal_start(z, n, K, model.min_size, nodes, &state);
        }

        double objective = sbm_cem(&model, z, max_sweeps, &state, NULL, 0.0);
        start_objectives[start] = objective;

        /* Keep the best solution */
        if(start == 0 || objective > best_objective + SBM_MARGIN){
            best_objective = objective;
            best_converged = model.converged;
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
        if(
            K > 2 && iteration % 2 == 1 &&
            sbm_can_split(z, n, K, model.min_size, model.counts)
        ){
            sbm_merge_split_kick(
                model.edge, z, n, K, model.min_size, model.counts, nodes, &state
            );
        }else{
            sbm_relabel_kick(
                z, n, K, size, model.min_size, model.counts, nodes, &state
            );
        }

        /* Accept only improvements */
        double objective = sbm_cem(
            &model, z, max_sweeps, &state,
            best_converged ? best_z : NULL, best_objective
        );
        if(objective > best_objective + SBM_MARGIN){
            best_objective = objective;
            best_converged = model.converged;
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

    /* Mean and standard deviation of the weights (column-major: means, then
     * standard deviations) */
    SEXP weights_r = PROTECT(allocMatrix(REALSXP, 2, 2));
    for(int s = 0; s < 2; s++){
        REAL(weights_r)[s] = model.use_weights ?
            model.top * (model.offset + model.spread * model.mean[s]) : NA_REAL;
        REAL(weights_r)[s + 2] = model.use_weights ?
            model.top * model.spread * sqrt(model.variance[s]) : NA_REAL;
    }

    /* Probability that an edge is negative (within, between) */
    SEXP negative_r = PROTECT(allocVector(REALSXP, 2));
    for(int s = 0; s < 2; s++){
        REAL(negative_r)[s] = model.use_signs ?
            model.negative_probability[s] : NA_REAL;
    }

    SEXP loglik_r = PROTECT(ScalarReal(model.loglik));
    SEXP objective_r = PROTECT(ScalarReal(model.objective));

    /* Named return list */
    const char *names[] = {
        "membership", "loglik", "objective", "start_objectives",
        "edge_probability", "weights", "negative", ""
    };
    SEXP result = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(result, 0, membership_r);
    SET_VECTOR_ELT(result, 1, loglik_r);
    SET_VECTOR_ELT(result, 2, objective_r);
    SET_VECTOR_ELT(result, 3, start_objectives_r);
    SET_VECTOR_ELT(result, 4, probability_r);
    SET_VECTOR_ELT(result, 5, weights_r);
    SET_VECTOR_ELT(result, 6, negative_r);

    /* start_objectives, membership, probability, weights, negative, loglik,
     * objective, result */
    UNPROTECT(8);

    return result;

}
