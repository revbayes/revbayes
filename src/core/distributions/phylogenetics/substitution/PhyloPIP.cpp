#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <vector>

#include "DistributionPoisson.h"
#include "PhyloPIP.h"
#include "RandomNumberFactory.h"
#include "RandomNumberGenerator.h"
#include "RbConstants.h"
#include "RbException.h"
#include "TKF91StochasticMapper.h"

using namespace RevBayesCore;


/**
 * Constructor. The arguments are those of AbstractPhyloIndelProcess.
 */
PhyloPIP::PhyloPIP(const TypedDagNode<Tree>* t, const TypedDagNode<RateGenerator>* q, const TypedDagNode<double>* l, const TypedDagNode<double>* m, AbstractHomologousDiscreteCharacterData* v, AbstractDiscreteTaxonData* r) :
    AbstractPhyloIndelProcess( t, q, l, m, v, r ),
    nu( 0.0 ),
    empty_column( 0.0 )
{

    redrawValue();
}


PhyloPIP::~PhyloPIP(void)
{

}


/**
 * Create an independent clone of the distribution.
 */
PhyloPIP* PhyloPIP::clone(void) const
{

    return new PhyloPIP( *this );
}


/**
 * Draw a history of the alignment from its distribution given the alignment,
 * the tree and the parameters.
 *
 * The history is drawn on the tree of the alignment, which is rooted at a tip,
 * and then turned into a history on the RevBayes tree (see historyToRows; the
 * process is the same in both directions of time, so the result is a history
 * of the process that starts at the root of the RevBayes tree).
 *
 * Given the alignment the characters are independent.
 *
 * A column: the rate category and the node above which the character was
 * inserted (or the root) are drawn in proportion to the terms of the
 * probability of the column (see upwardPass), and the state at that node in
 * proportion to pi_a L(a). The time of the insertion before the node has a
 * density proportional to exp(-mu w), and the substitutions between the
 * insertion and the node are drawn back from the node. Below a node, on a
 * branch that has a residue of the column below it, the character is not
 * deleted; its state at the lower end is drawn in proportion to P(a, g) L(g),
 * and the substitutions given the two states. On a branch with no residue
 * below it the character reaches the lower end with probability
 * exp(-mu b) none / (1 - exp(-mu b) + exp(-mu b) none), with none the
 * probability that a character at the lower end leaves no residue at a tip;
 * otherwise it is deleted at a time with density proportional to exp(-mu d).
 *
 * The characters that are at no tip, on the branch above each node: those
 * that are deleted on the branch on which they are inserted are Poisson with
 * mean lambda b (1 - beta); the time d between insertion and deletion has a
 * density proportional to (b - d) exp(-mu d), and the insertion is uniform
 * on what is left. Those that reach the node and leave no residue below it
 * are Poisson with mean lambda b beta none; they are drawn as a column
 * without residues.
 *
 * The characters of a sequence have no order under this model.
 */
void PhyloPIP::drawStochasticMap(std::vector<MappedEvent>& rows)
{

    rows.clear();

    // bring the model to the current state, as computeLnProbability does
    const bool had_stored_matrices = has_stored_matrices;
    double ln_probability = 0.0;
    if ( prepareTree(ln_probability) == false )
    {
        return;                                 // no taxon has a sequence
    }
    TreePaths paths;
    buildTree(&paths);
    prepareModel();
    if ( had_stored_matrices == false )
    {
        // this is not a step of the analysis: keep nothing for a restore
        stored_matrices.clear();
        has_stored_matrices = false;
    }

    std::vector<double> rates;
    readSubstitutionModel(rates);
    setBranchFactors();

    RandomNumberGenerator& rng = *GLOBAL_RNG;
    TKF91StochasticMapper mapper;               // for the substitutions
    mapper.setRateMatrix(matrix_store->getNumberOfStates(), matrix_store->getRates(), matrix_store->getFrequencies(), rates);

    const TKF91Tree& t = word_tree;
    const size_t num_nodes  = t.size();
    const size_t root       = num_nodes - 1;
    const size_t n          = matrix_store->getNumberOfStates();
    const size_t num_cats   = num_fetched_categories;
    const std::vector<double>& frequencies = matrix_store->getFrequencies();
    const double mu = read_deletion_rate;

    TKF91History history;
    history.parent        = t.parent;
    history.branch_length = t.branch_length;
    history.events.assign(num_nodes, std::vector<TKF91History::Event>());
    history.sequences.assign(num_nodes, std::vector<TKF91History::Residue>());

    // a character at a node leaves no residue at a tip
    std::vector<double> none(num_nodes, 0.0);
    for (size_t i=0; i<num_nodes; i++)
    {
        if ( t.sequence_row[i] < 0 )
        {
            none[i] = no_residue_below[ (size_t)t.left[i] ] * no_residue_below[ (size_t)t.right[i] ];
        }
    }

    // a time before the lower end of the branch above a node, with density proportional to exp(-mu w)
    auto time_on_branch = [&](size_t node) -> double
    {
        const double b    = t.branch_length[node];
        const double dead = 1.0 - survival[node];
        if ( dead <= 0.0 )
        {
            return rng.uniform01() * b;         // a branch too short for a deletion to be told from none
        }
        const double w = -std::log1p(-rng.uniform01() * dead) / mu;
        return ( w < b ) ? w : b;
    };

    auto state_from = [&](const double* weights, const double* factors) -> int
    {
        double total = 0.0;
        for (size_t a=0; a<n; a++)
        {
            total += weights[a] * ( factors != NULL ? factors[a] : 1.0 );
        }
        double u = rng.uniform01() * total;
        size_t last = 0;
        for (size_t a=0; a<n; a++)
        {
            const double w = weights[a] * ( factors != NULL ? factors[a] : 1.0 );
            if ( w <= 0.0 )
            {
                continue;
            }
            last = a;
            if ( u < w )
            {
                return (int)a;
            }
            u -= w;
        }
        return (int)last;
    };

    auto at_node = [&](size_t node, int link, int state)
    {
        TKF91History::Residue r;
        r.link  = link;
        r.state = state;
        history.sequences[node].push_back(r);
    };

    auto add_event = [&](size_t node, TKF91History::EventKind kind, double time, int link, int from, int to)
    {
        TKF91History::Event e;
        e.kind = kind;
        e.time = time;
        e.link = link;
        e.from = from;
        e.to   = to;
        e.left = -1;
        history.events[node].push_back(e);
    };

    // The character is at node top with a state: draw what happens to it
    // below. in_alignment: it is the character of the column that readColumn
    // and upwardPass (for category k) have read.
    std::function<void(size_t, int, int, size_t, bool)> below = [&](size_t top, int state, int link, size_t k, bool in_alignment)
    {
        for (int pass=0; pass<2; pass++)
        {
            const int ci = ( pass == 0 ) ? t.left[top] : t.right[top];
            if ( ci < 0 )
            {
                continue;
            }
            const size_t c = (size_t)ci;
            const double b = t.branch_length[c];
            if ( in_alignment == true && residues_below[c] > 0 )
            {
                const double* const row = held_matrices[c * num_cats + k]->probabilities.data() + (size_t)state * n;
                const int g = state_from(row, &partials[c * n]);
                if ( mapper.drawPath(rng, rates[k], b, state, g, row[g], link, 0.0, history.events[c]) == false )
                {
                    throw RbException("PIP: failed to draw the substitutions of a character between its two states.");
                }
                at_node(c, link, g);
                below(c, g, link, k, true);
                continue;
            }

            const double reaches = ( no_residue_below[c] > 0.0 ) ? survival[c] * none[c] / no_residue_below[c] : 0.0;
            if ( rng.uniform01() < reaches )
            {
                const int g = mapper.drawPathForward(rng, rates[k], b, state, link, 0.0, history.events[c]);
                at_node(c, link, g);
                below(c, g, link, k, false);
            }
            else
            {
                // deleted on the branch: the time from the upper end has the same density as the time before the lower end
                const double d = time_on_branch(c);
                const int g = mapper.drawPathForward(rng, rates[k], d, state, link, 0.0, history.events[c]);
                add_event(c, TKF91History::DELETION, d, link, g, -1);
            }
        }
    };

    // The character is at node v with a state, and was not at the node above: its insertion on the branch above v.
    auto inserted_above = [&](size_t v, int state, int link, size_t k)
    {
        const double b = t.branch_length[v];
        const double w = time_on_branch(v);
        std::vector<TKF91History::Event> path;
        const int first = mapper.drawPathBackward(rng, rates[k], w, state, link, b - w, path);
        add_event(v, TKF91History::INSERTION, b - w, link, -1, first);
        history.events[v].insert(history.events[v].end(), path.begin(), path.end());
    };

    auto category = [&](void) -> size_t
    {
        return ( num_cats > 1 ) ? std::min( (size_t)(rng.uniform01() * (double)num_cats), num_cats - 1 ) : 0;
    };

    // the columns of the alignment
    for (size_t col=0; col<num_columns; col++)
    {
        double ln_scale = 0.0;
        if ( !( columnProbability(col, ln_scale) > 0.0 ) )
        {
            throw RbException("PIP: a history cannot be drawn for an alignment with probability zero.");
        }
        double top = term_ln_scale[0];
        for (size_t j=1; j<term_ln_scale.size(); j++)
        {
            top = std::max(top, term_ln_scale[j]);
        }
        std::vector<double> weights(term_value.size());
        double total = 0.0;
        for (size_t j=0; j<term_value.size(); j++)
        {
            weights[j] = term_value[j] * std::exp(term_ln_scale[j] - top);
            total += weights[j];
        }
        double u = rng.uniform01() * total;
        size_t chosen = 0;
        for (size_t j=0; j<weights.size(); j++)
        {
            if ( weights[j] <= 0.0 )
            {
                continue;
            }
            chosen = j;
            if ( u < weights[j] )
            {
                break;
            }
            u -= weights[j];
        }
        const size_t v = (size_t)term_node[chosen];
        const size_t k = (size_t)term_category[chosen];

        // the partials of the column for the chosen category
        const int num_residues = readColumn(col);
        term_value.clear();
        term_ln_scale.clear();
        term_node.clear();
        term_category.clear();
        upwardPass(k, num_residues);

        const int link  = (int)history.column.size();
        history.column.push_back((int)col);
        const int state = state_from(frequencies.data(), &partials[v * n]);
        if ( v != root )
        {
            inserted_above(v, state, link, k);
        }
        at_node(v, link, state);
        below(v, state, link, k, true);
    }

    // the characters that are at no tip
    for (size_t v=0; v<root; v++)
    {
        const double b       = t.branch_length[v];
        const double reached = nu * iota_beta[v];                   // lambda b beta: the mean number that reaches v
        const double mean_hidden = read_insertion_rate * b - reached;
        const double mean_silent = reached * none[v];

        const int num_silent = ( mean_silent > 0.0 ) ? RbStatistics::Poisson::rv(mean_silent, rng) : 0;
        for (int i=0; i<num_silent; i++)
        {
            const size_t k  = category();
            const int link  = (int)history.column.size();
            history.column.push_back(-1);
            const int state = state_from(frequencies.data(), NULL);
            inserted_above(v, state, link, k);
            at_node(v, link, state);
            below(v, state, link, k, false);
        }

        const int num_hidden = ( mean_hidden > 0.0 ) ? RbStatistics::Poisson::rv(mean_hidden, rng) : 0;
        for (int i=0; i<num_hidden; i++)
        {
            // the time between insertion and deletion: density proportional to (b - d) exp(-mu d)
            double d = time_on_branch(v);
            for (int attempt=0; attempt<1000 && rng.uniform01() * b >= b - d; attempt++)
            {
                d = time_on_branch(v);
            }
            const double birth = rng.uniform01() * (b - d);
            const size_t k  = category();
            const int link  = (int)history.column.size();
            history.column.push_back(-1);
            const int state = state_from(frequencies.data(), NULL);
            add_event(v, TKF91History::INSERTION, birth, link, -1, state);
            const int g = mapper.drawPathForward(rng, rates[k], d, state, link, birth, history.events[v]);
            add_event(v, TKF91History::DELETION, birth + d, link, g, -1);
        }
    }

    for (size_t v=0; v<num_nodes; v++)
    {
        std::stable_sort(history.events[v].begin(), history.events[v].end(), [](const TKF91History::Event& x, const TKF91History::Event& y) { return x.time < y.time; });
    }

    historyToRows(history, paths, false, rows);
}


/**
 * p(c) for one column: the average over the rate categories of the sum over
 * the nodes above which the residue can have been inserted.
 *
 * @param column    The column.
 * @param ln_scale  On return, the log of a factor that is left out of the value (zero except on large trees).
 */
double PhyloPIP::columnProbability(size_t column, double& ln_scale)
{

    const int num_residues = readColumn(column);

    term_value.clear();
    term_ln_scale.clear();
    term_node.clear();
    term_category.clear();
    for (size_t k=0; k<num_fetched_categories; k++)
    {
        upwardPass(k, num_residues);
    }

    ln_scale = 0.0;
    if ( term_value.empty() )
    {
        return 0.0;
    }

    // the terms have their own scales
    double top = term_ln_scale[0];
    for (size_t j=1; j<term_ln_scale.size(); j++)
    {
        if ( term_ln_scale[j] > top )
        {
            top = term_ln_scale[j];
        }
    }
    double total = 0.0;
    for (size_t j=0; j<term_value.size(); j++)
    {
        total += term_value[j] * std::exp(term_ln_scale[j] - top);
    }
    ln_scale = top;

    return total / (double)num_fetched_categories;
}


/**
 * The log probability of the alignment, from what prepareTree and
 * fetchMatrices have read: the tree of the alignment, the two rates, the
 * states and the transition probability matrices. A job of the thread pool
 * can call this function: it reads no DAG node, it does not call the store,
 * and it changes only memory of this distribution.
 */
double PhyloPIP::computeLoaded(void)
{

    setBranchFactors();

    // the number of columns: Poisson with mean nu (1 - p0)
    double ln_probability = -nu * (1.0 - empty_column) + (double)num_columns * std::log(nu) - std::lgamma((double)num_columns + 1.0);

    // The probability of a column depends on the column and on the tree, the
    // matrices, the factors of the branches and the frequencies. The columns
    // computed for one state of the latter are kept, so that after a move on
    // the alignment only the columns that are new are computed. Two states are
    // kept: a move on the tree or on a parameter computes every column for the
    // proposed state, and if it is rejected the state before it is the state
    // again. (The matrices are held by the cache, so a matrix at the same
    // place in memory is the same matrix.)
    const std::vector<double>& frequencies = matrix_store->getFrequencies();
    size_t which = 2;
    for (size_t j=0; j<2; j++)
    {
        const ColumnCache& cc = column_cache[j];
        if ( cc.is_set == true && cc.matrices == held_matrices && cc.survival == survival && cc.iota_beta == iota_beta &&
             cc.no_residue_below == no_residue_below && cc.frequencies == frequencies && cc.left == word_tree.left &&
             cc.right == word_tree.right && cc.sequence_row == word_tree.sequence_row && cc.taxon_names == taxon_names )
        {
            which = j;
            break;
        }
    }
    if ( which == 2 )
    {
        which = 1 - cache_in_use;
        ColumnCache& cc = column_cache[which];
        cc.is_set           = true;
        cc.left             = word_tree.left;
        cc.right            = word_tree.right;
        cc.sequence_row     = word_tree.sequence_row;
        cc.taxon_names      = taxon_names;
        cc.matrices         = held_matrices;
        cc.survival         = survival;
        cc.iota_beta        = iota_beta;
        cc.no_residue_below = no_residue_below;
        cc.frequencies      = frequencies;
        cc.ln_probability.clear();
    }
    cache_in_use = which;
    std::map< std::vector<int>, double >& known = column_cache[which].ln_probability;
    if ( known.size() > most_cached_columns )
    {
        known.clear();
    }

    const size_t num_rows   = taxon_names.size();
    const int    num_states = (int)matrix_store->getNumberOfStates();
    std::vector<int> key(num_rows);
    for (size_t column=0; column<num_columns; column++)
    {
        // (a set of states is numbered anew each time the alignment is read, so a column with one is not kept)
        bool can_keep = true;
        for (size_t r=0; r<num_rows; r++)
        {
            key[r] = states[r * num_columns + column];
            if ( key[r] >= num_states )
            {
                can_keep = false;
            }
        }
        if ( can_keep == true )
        {
            std::map< std::vector<int>, double >::const_iterator it = known.find(key);
            if ( it != known.end() )
            {
                ln_probability += it->second;
                continue;
            }
        }

        double ln_scale = 0.0;
        const double p = columnProbability(column, ln_scale);
        if ( !(p > 0.0) || std::isfinite(p) == false )
        {
            return RbConstants::Double::neginf;
        }
        const double ln_p = std::log(p) + ln_scale;
        ln_probability += ln_p;
        if ( can_keep == true )
        {
            known.insert( std::make_pair(key, ln_p) );
        }
    }

    return ln_probability;
}


/**
 * Draw the states of an alignment from the model, for the tree of the
 * alignment that buildTree has made and the current values of the parameters
 * (see redrawValue).
 *
 * Each column is the history of one inserted character. The characters that
 * are present at the root are Poisson with mean lambda / mu, and those that
 * are inserted on the branch above a node are Poisson with mean lambda times
 * the length b of the branch. A character inserted on a branch is still there
 * at the lower end with probability (1 - exp(-mu b)) / (mu b), the average
 * over the time of its insertion, so the number that reaches the lower end is
 * Poisson with mean lambda (1 - exp(-mu b)) / mu; the others leave no
 * residue and are not drawn. The state of a character at the node it reaches
 * first is drawn from the stationary frequencies (the substitution process
 * is at stationarity from the insertion on). Below that node, on each
 * branch, the character is deleted with probability 1 - exp(-mu b) and
 * otherwise changes state by the transition probabilities of the branch for
 * the rate category of the column. A character that reaches no tip makes no
 * column.
 *
 * The model gives the columns no order. They are put in a random order, each
 * order with the same probability, which is the distribution that
 * computeLoaded gives to a column-ordered alignment.
 *
 * @param new_states        On return, by row (in the order of taxon_names): a state, or -1 for a gap.
 * @param new_num_columns   On return, the number of columns.
 */
void PhyloPIP::drawStates(std::vector<int>& new_states, size_t& new_num_columns)
{

    new_states.clear();
    new_num_columns = 0;

    RandomNumberGenerator& rng = *GLOBAL_RNG;

    fetchMatrices();

    const size_t num_nodes  = word_tree.size();
    const size_t num_rows   = taxon_names.size();
    const size_t num_states = matrix_store->getNumberOfStates();
    const std::vector<double>& frequencies = matrix_store->getFrequencies();
    const double lambda = insertion_rate->getValue();
    const double mu     = deletion_rate->getValue();
    const size_t root   = num_nodes - 1;

    std::vector< std::vector<int> > columns;            // each with a state or -1 for every row
    std::vector<int> column(num_rows, -1);
    std::vector<int> state_at(num_nodes, -1);

    for (size_t v=0; v<num_nodes; v++)
    {
        // the characters that are at node v and were not at the node above it
        double mean = lambda / mu;
        if ( v != root )
        {
            const double b = word_tree.branch_length[v];
            mean = lambda * ( 1.0 - std::exp(-mu * b) ) / mu;
        }
        const int num_characters = ( mean > 0.0 ) ? RbStatistics::Poisson::rv(mean, rng) : 0;

        for (int n=0; n<num_characters; n++)
        {
            const size_t k = ( num_fetched_categories > 1 ) ? std::min( (size_t)(rng.uniform01() * (double)num_fetched_categories), num_fetched_categories - 1 ) : 0;

            // the state at node v
            double u = rng.uniform01();
            size_t a = 0;
            while ( a + 1 < num_states && u >= frequencies[a] )
            {
                u -= frequencies[a];
                a++;
            }

            // down the tree: the nodes below v come before it, so go from v towards 0
            std::fill(column.begin(), column.end(), -1);
            std::fill(state_at.begin(), state_at.end(), -1);
            state_at[v] = (int)a;
            bool has_residue = false;
            for (size_t i=v+1; i-- > 0; )
            {
                if ( i != v )
                {
                    const int above = state_at[ word_tree.parent[i] ];
                    if ( above < 0 || rng.uniform01() >= std::exp(-mu * word_tree.branch_length[i]) )
                    {
                        continue;               // not there, or deleted on this branch
                    }
                    const double* row = held_matrices[i * num_fetched_categories + k]->probabilities.data() + (size_t)above * num_states;
                    double w = rng.uniform01();
                    size_t g = 0;
                    while ( g + 1 < num_states && w >= row[g] )
                    {
                        w -= row[g];
                        g++;
                    }
                    state_at[i] = (int)g;
                }
                if ( word_tree.sequence_row[i] >= 0 )
                {
                    column[ word_tree.sequence_row[i] ] = state_at[i];
                    has_residue = true;
                }
            }
            if ( has_residue == true )
            {
                columns.push_back(column);
            }
        }
    }

    // a random order of the columns
    for (size_t c=columns.size(); c > 1; c--)
    {
        const size_t other = std::min( (size_t)(rng.uniform01() * (double)c), c - 1 );
        columns[c - 1].swap( columns[other] );
    }

    new_num_columns = columns.size();
    new_states.assign(num_rows * new_num_columns, -1);
    for (size_t c=0; c<new_num_columns; c++)
    {
        for (size_t r=0; r<num_rows; r++)
        {
            new_states[r * new_num_columns + c] = columns[c][r];
        }
    }
}


/**
 * computeLoaded works from the members that prepareTree and fetchMatrices
 * fill, so there is nothing to load.
 */
void PhyloPIP::loadModel(void)
{

}


/**
 * The model has a distribution of alignments whenever both rates are greater
 * than zero: the length of a sequence is Poisson with mean lambda / mu.
 */
bool PhyloPIP::ratesAreAllowed(double lambda, double mu) const
{

    return lambda > 0.0 && mu > 0.0 && std::isfinite(lambda) == true && std::isfinite(mu) == true;
}


/**
 * Find the residues of a column at and below every node, and the states at
 * the tips.
 *
 * @return The number of residues of the column.
 */
int PhyloPIP::readColumn(size_t column)
{

    const TKF91Tree& t = word_tree;
    const size_t num_nodes = t.size();

    int num_residues = 0;
    for (size_t i=0; i<num_nodes; i++)
    {
        int count = 0;
        tip_state[i] = -1;
        if ( t.sequence_row[i] >= 0 )
        {
            tip_state[i] = states[ (size_t)t.sequence_row[i] * num_columns + column ];
            if ( tip_state[i] >= 0 )
            {
                count = 1;
                num_residues++;
            }
        }
        if ( t.left[i] >= 0 )
        {
            count += residues_below[ (size_t)t.left[i] ];
        }
        if ( t.right[i] >= 0 )
        {
            count += residues_below[ (size_t)t.right[i] ];
        }
        residues_below[i] = count;
    }

    return num_residues;
}


/**
 * Compute what depends on the tree and the two rates and not on the column:
 * for every branch the probability of survival and of insertion, and the
 * probability p0 of a column without a residue.
 */
void PhyloPIP::setBranchFactors(void)
{

    const TKF91Tree& t = word_tree;
    const size_t num_nodes  = t.size();
    const size_t num_states = matrix_store->getNumberOfStates();
    const double lambda = read_insertion_rate;
    const double mu     = read_deletion_rate;

    survival.resize(num_nodes);
    iota_beta.resize(num_nodes);
    no_residue_below.resize(num_nodes);
    residues_below.resize(num_nodes);
    tip_state.resize(num_nodes);
    partials.resize(num_nodes * num_states);
    ln_scales.resize(num_nodes);

    double tree_length = 0.0;
    for (size_t i=0; i<num_nodes; i++)
    {
        if ( t.parent[i] >= 0 )
        {
            tree_length += t.branch_length[i];
        }
    }
    const double weight = tree_length + 1.0 / mu;
    nu = lambda * weight;

    // the nodes are in post-order: the descendants of a node come before it, and the root is last
    empty_column = 0.0;
    for (size_t i=0; i<num_nodes; i++)
    {
        // a residue at this node leaves no residue below it: never at a tip
        double none = 0.0;
        if ( t.sequence_row[i] < 0 )
        {
            none = no_residue_below[ (size_t)t.left[i] ] * no_residue_below[ (size_t)t.right[i] ];
        }

        if ( t.parent[i] < 0 )
        {
            survival[i]         = 1.0;
            iota_beta[i]        = (1.0 / mu) / weight;
            no_residue_below[i] = none;
            empty_column       += iota_beta[i] * none;
            continue;
        }

        const double b    = t.branch_length[i];
        const double x    = mu * b;
        const double dead = -std::expm1(-x);                // 1 - exp(-mu b)
        survival[i] = 1.0 - dead;
        // beta = (1 - exp(-mu b)) / (mu b), which is 1 - x/2 + ... on a very short branch
        const double beta = ( x > 1.0E-8 ) ? dead / x : 1.0 - 0.5 * x;
        const double iota = b / weight;
        iota_beta[i]        = iota * beta;
        no_residue_below[i] = dead + survival[i] * none;
        // inserted on this branch: deleted before the node, or there and without a residue below
        empty_column += iota * (1.0 - beta) + iota_beta[i] * none;
    }
}


/**
 * One pass up the tree for the rate category k: the partials of every node
 * with a residue at or below it, and a term of p(c) for every node above
 * which the residue of the column can have been inserted.
 *
 * @param k             The rate category.
 * @param num_residues  The number of residues of the column (see readColumn).
 */
void PhyloPIP::upwardPass(size_t k, int num_residues)
{

    const TKF91Tree& t = word_tree;
    const size_t num_nodes  = t.size();
    const size_t n          = matrix_store->getNumberOfStates();
    const size_t num_cats   = num_fetched_categories;
    const std::vector<double>& frequencies = matrix_store->getFrequencies();

    for (size_t i=0; i<num_nodes; i++)
    {
        if ( residues_below[i] == 0 )
        {
            continue;                           // its branch counts as no_residue_below
        }
        ln_scales[i] = 0.0;
        double* const li = &partials[i * n];

        // the descendants; a tip other than the root has none, and the root, a tip, has at most one
        for (size_t a=0; a<n; a++)
        {
            li[a] = 1.0;
        }
        for (int pass=0; pass<2; pass++)
        {
            const int c = ( pass == 0 ) ? t.left[i] : t.right[i];
            if ( c < 0 )
            {
                continue;
            }
            if ( residues_below[c] == 0 )
            {
                const double q = no_residue_below[c];
                for (size_t a=0; a<n; a++)
                {
                    li[a] *= q;
                }
                continue;
            }
            // the residue is still there at the descendant (a residue below it needs that)
            // (the matrices are held by node and category; the root is the last node and has none)
            const double* const tp = held_matrices[ (size_t)c * num_cats + k ]->probabilities.data();
            const double* const lc = &partials[ (size_t)c * n ];
            const double sc = survival[c];
            if ( t.left[c] < 0 && t.right[c] < 0 && tip_state[c] >= 0 && (size_t)tip_state[c] < n )
            {
                // The descendant is a tip with one state: its partials are 1 for that state and 0
                // for the others, so the sum over its states is one transition probability.
                // (The value is that of the sum below; most branches of a small tree end so.)
                const size_t seen = (size_t)tip_state[c];
                for (size_t a=0; a<n; a++)
                {
                    li[a] *= sc * ( 0.0 + tp[a * n + seen] * lc[seen] );
                }
                ln_scales[i] += ln_scales[c];
                continue;
            }
            for (size_t a=0; a<n; a++)
            {
                const double* const row = tp + a * n;       // from state a
                double dot = 0.0;
                for (size_t g=0; g<n; g++)
                {
                    dot += row[g] * lc[g];
                }
                li[a] *= sc * dot;
            }
            ln_scales[i] += ln_scales[c];
        }

        // a tip: the residue has the state that is seen, or one of a set of states
        if ( t.sequence_row[i] >= 0 )
        {
            const int seen = tip_state[i];
            if ( seen < 0 )
            {
                // the root has no residue in the column, so the residue of the column was not at the root
                for (size_t a=0; a<n; a++)
                {
                    li[a] = 0.0;
                }
            }
            else if ( (size_t)seen < n )
            {
                for (size_t a=0; a<n; a++)
                {
                    if ( a != (size_t)seen )
                    {
                        li[a] = 0.0;
                    }
                }
            }
            else
            {
                const std::vector<size_t>& set = state_sets[ (size_t)seen - n ];
                size_t at = 0;
                for (size_t a=0; a<n; a++)
                {
                    while ( at < set.size() && set[at] < a )
                    {
                        at++;
                    }
                    if ( at == set.size() || set[at] != a )
                    {
                        li[a] = 0.0;
                    }
                }
            }
        }

        // keep the partials away from zero on large trees
        double biggest = 0.0;
        for (size_t a=0; a<n; a++)
        {
            if ( li[a] > biggest )
            {
                biggest = li[a];
            }
        }
        if ( biggest > 0.0 && biggest < small_partial )
        {
            const double inv = 1.0 / biggest;
            for (size_t a=0; a<n; a++)
            {
                li[a] *= inv;
            }
            ln_scales[i] += std::log(biggest);
        }

        // a node with every residue of the column at or below it is a place above which the residue can have been inserted
        if ( residues_below[i] == num_residues )
        {
            double sum = 0.0;
            for (size_t a=0; a<n; a++)
            {
                sum += frequencies[a] * li[a];
            }
            if ( sum > 0.0 )
            {
                term_value.push_back( iota_beta[i] * sum );
                term_ln_scale.push_back( ln_scales[i] );
                term_node.push_back( (int)i );
                term_category.push_back( (int)k );
            }
        }
    }
}
