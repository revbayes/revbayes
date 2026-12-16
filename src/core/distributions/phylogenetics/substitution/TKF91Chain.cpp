#include "TKF91Chain.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <numeric>
#include <string>

#include "RandomNumberGenerator.h"
#include "RbConstants.h"
#include "RbException.h"
#include "TKF91BranchFactors.h"

using namespace RevBayesCore;


TKF91Chain::TKF91Chain(void) :
    num_nodes( 0 ),
    immortal_probability( 1.0 ),
    num_states( 0 ),
    num_categories( 1 ),
    num_rows( 0 ),
    num_columns( 0 )
{

}


/**
 * Move the probability of every state along every event that can happen in it.
 * An event can happen in a state only if a link may still be born at its birth
 * node; that node is the only one that has to be tested. After the event, no
 * link may be born in the subtree of the birth node or at the nodes that come
 * before it and are not in line with it, except at the nodes where the new link
 * is present.
 */
void TKF91Chain::applyEvents(const std::vector<Event>& events, const StateMap& in, StateMap& out) const
{

    out.clear();

    for (StateMap::const_iterator it = in.begin(); it != in.end(); ++it)
    {
        const std::uint64_t state = it->first;
        const double a = it->second;

        for (size_t i=0; i<events.size(); i++)
        {
            const Event& e = events[i];
            if ( ((state >> e.birth_node) & 1) == 0 )
            {
                continue;
            }
            out[(state & ~e.clear_mask) | e.alive_mask] += a * e.weight;
        }
    }
}


/**
 * Turn the alignment into one bitmask per column: the tips (the root included)
 * that have a residue in the column, by their post-order positions.
 */
void TKF91Chain::buildColumns(void)
{

    column_emit.assign(num_columns, 0);

    for (size_t column=0; column<num_columns; column++)
    {
        std::uint64_t emit = 0;
        for (size_t i=0; i<num_nodes; i++)
        {
            const int row = tree.sequence_row[i];
            if ( row < 0 )
            {
                continue;
            }
            const int s = states[(size_t)row * num_columns + column];
            if ( s < 0 )
            {
                continue;                       // a gap
            }
            if ( (size_t)s >= num_states + state_sets.size() )
            {
                throw RbException() << "TKF91: state " << s << " in row " << row << ", column " << column
                                    << " of the alignment, but the substitution model has " << num_states << " states.";
            }
            emit |= ((std::uint64_t)1 << i);
        }

        if ( emit == 0 )
        {
            throw RbException() << "TKF91: column " << column << " of the alignment has no residue.";
        }

        column_emit[column] = emit;
    }
}


/**
 * The events that emit a column (the tips of emit_mask have a residue in it)
 * or, for emit_mask 0, the silent events.
 *
 * With many tips, or with states that are very improbable, the weight of an
 * event can be smaller than the smallest number of the machine. The vectors
 * of peel are therefore rescaled, and the weights of the events of a column
 * are given without a common factor.
 *
 * @return  The log of that factor (0 unless a vector was rescaled; always 0
 *          for the silent events).
 */
double TKF91Chain::buildEventTable(std::uint64_t emit_mask, size_t column, std::vector<Event>& out)
{

    out.clear();
    scale_work.clear();

    // the vectors in the work space are those of one column
    partial_work.clear();
    partial_ln_scale.clear();
    partial_index.resize(num_nodes);
    for (size_t i=0; i<num_nodes; i++)
    {
        partial_index[i].clear();
    }

    for (size_t r=0; r<num_nodes; r++)
    {
        if ( (emit_mask & ~subtree[r]) != 0 )
        {
            continue;                           // some tip with a residue lies outside the subtree of r
        }

        enumerateAlivePatterns((int)r, emit_mask, pattern_work);

        for (size_t i=0; i<pattern_work.size(); i++)
        {
            const std::uint64_t alive = pattern_work[i];
            double ln_scale = 0.0;
            const double w = patternWeight((int)r, alive, column, ln_scale);
            if ( w == 0.0 )
            {
                continue;
            }
            scale_work.push_back(ln_scale);
            Event e;
            e.birth_node = (int)r;
            e.alive_mask = alive;
            e.clear_mask = subtree[r] | disjoint_lower[r];
            e.weight     = w;
            e.column     = (column == silent_column) ? -1 : (int)column;
            out.push_back(e);
        }
    }

    // put the weights on one scale: that of the event with the largest factor
    bool rescaled = false;
    double top = 0.0;
    for (size_t i=0; i<scale_work.size(); i++)
    {
        if ( scale_work[i] != 0.0 )
        {
            rescaled = true;
        }
        if ( i == 0 || scale_work[i] > top )
        {
            top = scale_work[i];
        }
    }
    if ( rescaled == false )
    {
        return 0.0;
    }

    // A silent event is used any number of times between two columns, so its
    // weight has to be the weight itself. (It has no tips below it, and its
    // weight is a product of probabilities of extinction: no factor is
    // expected here.)
    if ( column == silent_column )
    {
        top = 0.0;
    }

    size_t kept = 0;
    for (size_t i=0; i<out.size(); i++)
    {
        if ( scale_work[i] != top )
        {
            out[i].weight *= std::exp(scale_work[i] - top);
        }
        if ( out[i].weight != 0.0 )
        {
            out[kept++] = out[i];
        }
    }
    out.resize(kept);

    return top;
}


/**
 * The log probability of the alignment: the sum over the paths of the chain
 * that emit the columns in their order, with any number of silent events
 * before, between and after them.
 */
double TKF91Chain::computeLnProbability(void)
{

    if ( num_nodes == 0 )
    {
        return 0.0;
    }
    if ( num_nodes > max_nodes )
    {
        throw RbException() << "TKF91: the tree of an alignment has " << num_nodes << " nodes, and at most " << (size_t)max_nodes
                            << " nodes (" << (max_nodes / 2 + 1) << " taxa with sequences) can be handled.";
    }

    checkTransitionProbabilities();
    buildColumns();

    // silent events do not depend on the column, so their table is built once
    buildEventTable(0, silent_column, silent_events);

    // The chain starts with a link able to be born at every node, and carries
    // the factor of the immortal link, the product of 1 - B over the nodes.
    alpha_current.clear();
    alpha_current[ (num_nodes == 64) ? ~(std::uint64_t)0 : (((std::uint64_t)1 << num_nodes) - 1) ] = 1.0;

    double ln_scale = std::log(immortal_probability);

    silentClosure(alpha_current);

    for (size_t column=0; column<num_columns; column++)
    {
        ln_scale += buildEventTable(column_emit[column], column, column_events);

        applyEvents(column_events, alpha_current, alpha_next);
        if ( alpha_next.empty() )
        {
            return RbConstants::Double::neginf;
        }

        alpha_current.swap(alpha_next);
        silentClosure(alpha_current);

        // rescale, so that a long alignment does not underflow
        double biggest = 0.0;
        for (StateMap::const_iterator it = alpha_current.begin(); it != alpha_current.end(); ++it)
        {
            const double m = std::fabs(it->second);
            if ( m > biggest )
            {
                biggest = m;
            }
        }
        if ( !(biggest > 0.0) || std::isfinite(biggest) == false )
        {
            return RbConstants::Double::neginf;
        }

        const double inv = 1.0 / biggest;
        for (StateMap::iterator it = alpha_current.begin(); it != alpha_current.end(); ++it)
        {
            it->second *= inv;
        }
        ln_scale += std::log(biggest);
    }

    // every state is joined to the end state by an edge of probability one
    double total = 0.0;
    for (StateMap::const_iterator it = alpha_current.begin(); it != alpha_current.end(); ++it)
    {
        total += it->second;
    }

    if ( !(total > 0.0) || std::isfinite(total) == false )
    {
        return RbConstants::Double::neginf;
    }

    return ln_scale + std::log(total);
}


/**
 * Draw an alignment from the chain: one path from its start to its end. The
 * tree, the insertion and deletion rates and the substitution model (with its
 * transition probabilities) must have been set. No alignment is needed, and
 * the alignment that was set is not changed.
 *
 * The path is drawn link by link. The immortal link is present at every node.
 * A link that is present at a node is followed there by new links, as long as
 * one more is born (see drawBirths). The alignment has one column for each
 * link that is present at one tip or more, in the order in which the links
 * are born.
 *
 * @param rng   The random number generator.
 * @param s     On return, the states by row (row * nc + column): -1 for a gap.
 * @param nc    On return, the number of columns.
 */
void TKF91Chain::drawAlignment(RandomNumberGenerator& rng, std::vector<int>& s, size_t& nc) const
{

    s.clear();
    nc = 0;

    size_t nr = 0;
    for (size_t i=0; i<num_nodes; i++)
    {
        if ( tree.sequence_row[i] >= (int)nr )
        {
            nr = (size_t)tree.sequence_row[i] + 1;
        }
    }
    if ( nr == 0 )
    {
        return;
    }
    checkTransitionProbabilities();

    // the columns, one after the other
    std::vector<int> columns;
    for (size_t i=0; i<num_nodes; i++)
    {
        drawBirths(i, nr, rng, columns);
    }

    nc = columns.size() / nr;
    s.assign(nr * nc, -1);
    for (size_t column=0; column<nc; column++)
    {
        for (size_t row=0; row<nr; row++)
        {
            s[row * nc + column] = columns[column * nr + row];
        }
    }
}


/**
 * Draw the links that are born at node u after a link that is present there,
 * and the links that follow each of them.
 *
 * One more link is born with probability B of the node. A new link takes its
 * state from the stationary frequencies, and one of the rate categories. It is
 * then passed down the tree. On the branch to a descendant it is absent from
 * the descendant, and from everything below, with probability E. Otherwise it
 * is present at the descendant: with the state that the substitution process
 * gives it, or with a state from the stationary frequencies, in the
 * proportions H to N. (E + (H + N) / (1 - B) = 1; the factor 1 - B is the
 * probability that no further link is born at the descendant.)
 *
 * The order is that of the chain. After a new link come the links born at the
 * nodes below u at which it is present, from the first node in post-order to
 * the last, and only then the next link born at u.
 *
 * @param u         The node.
 * @param nr        The number of rows of the alignment.
 * @param rng       The random number generator.
 * @param columns   The columns drawn so far, one after the other; new columns are added at the end.
 */
void TKF91Chain::drawBirths(size_t u, size_t nr, RandomNumberGenerator& rng, std::vector<int>& columns) const
{

    const size_t n  = num_states;
    const size_t lo = u + 1 - subtree_size[u];

    // the state of the new link at the nodes lo, ..., u; -1 where it is absent
    std::vector<int> link(subtree_size[u]);

    while ( rng.uniform01() < birth_probability[u] )
    {
        std::fill(link.begin(), link.end(), -1);

        size_t category = 0;
        if ( num_categories > 1 )
        {
            category = (size_t)(rng.uniform01() * (double)num_categories);
            if ( category >= num_categories )
            {
                category = num_categories - 1;
            }
        }

        link[u - lo] = drawState(frequencies.data(), rng);

        // a node comes after its descendants, so go from u down
        for (size_t i=u+1; i-- > lo; )
        {
            if ( link[i - lo] < 0 )
            {
                continue;
            }

            for (int pass=0; pass<2; pass++)
            {
                const int c = (pass == 0) ? tree.left[i] : tree.right[i];
                if ( c < 0 )
                {
                    continue;
                }
                if ( rng.uniform01() < extinction_probability[c] )
                {
                    continue;
                }

                const double h  = homologous_probability[c];
                const double nh = non_homologous_probability[c];
                if ( rng.uniform01() * (h + nh) < h )
                {
                    const double* const tp = transition_probabilities[(size_t)c * num_categories + category];
                    link[(size_t)c - lo] = drawState(tp + (size_t)link[i - lo] * n, rng);
                }
                else
                {
                    link[(size_t)c - lo] = drawState(frequencies.data(), rng);
                }
            }
        }

        // the column of the link, if it is present at a tip
        const size_t at = columns.size();
        for (size_t i=lo; i<=u; i++)
        {
            if ( link[i - lo] < 0 || tree.sequence_row[i] < 0 )
            {
                continue;
            }
            if ( columns.size() == at )
            {
                columns.resize(at + nr, -1);
            }
            columns[at + (size_t)tree.sequence_row[i]] = link[i - lo];
        }

        for (size_t i=lo; i<u; i++)
        {
            if ( link[i - lo] >= 0 )
            {
                drawBirths(i, nr, rng, columns);
            }
        }
    }
}


/**
 * Draw the events of the alignment: the births of the links, silent events
 * included, in the order of the chain. A sequence of events is drawn with
 * probability proportional to the product of the weights of its events, so
 * the sum over the sequences is the probability of the alignment.
 *
 * The sum is made as in computeLnProbability, and the probabilities of the
 * states before and after the silent events that follow each column are
 * kept. The events are then drawn from the last one to the first.
 *
 * @param rng       The random number generator.
 * @param drawn     On return, the events in the order of the chain.
 */
void TKF91Chain::drawEvents(RandomNumberGenerator& rng, std::vector<Event>& drawn)
{

    drawn.clear();

    if ( num_nodes == 0 )
    {
        return;
    }
    if ( num_nodes > max_nodes )
    {
        throw RbException() << "TKF91: the tree of an alignment has " << num_nodes << " nodes, and at most " << (size_t)max_nodes
                            << " nodes (" << (max_nodes / 2 + 1) << " taxa with sequences) can be handled.";
    }

    checkTransitionProbabilities();
    buildColumns();
    buildEventTable(0, silent_column, silent_events);

    // level 0 is the start; level c is after column c - 1
    std::vector< std::vector<Event> > tables(num_columns);
    std::vector<StateMap> before(num_columns + 1);
    std::vector<StateMap> after(num_columns + 1);

    before[0][ (num_nodes == 64) ? ~(std::uint64_t)0 : (((std::uint64_t)1 << num_nodes) - 1) ] = 1.0;
    after[0] = before[0];
    silentClosure(after[0]);

    for (size_t column=0; column<num_columns; column++)
    {
        // (the factor that was taken out of the weights of a column is the same for
        // all its events, and the draws need the weights in proportion only)
        buildEventTable(column_emit[column], column, tables[column]);
        applyEvents(tables[column], after[column], before[column + 1]);

        after[column + 1] = before[column + 1];
        silentClosure(after[column + 1]);

        // rescale as in computeLnProbability; the two maps of a level keep their proportion
        double biggest = 0.0;
        for (StateMap::const_iterator it = after[column + 1].begin(); it != after[column + 1].end(); ++it)
        {
            biggest = std::max(biggest, std::fabs(it->second));
        }
        if ( !(biggest > 0.0) || std::isfinite(biggest) == false )
        {
            throw RbException("TKF91: no history can be drawn for an alignment of probability 0.");
        }
        const double inv = 1.0 / biggest;
        for (StateMap::iterator it = after[column + 1].begin(); it != after[column + 1].end(); ++it)
        {
            it->second *= inv;
        }
        for (StateMap::iterator it = before[column + 1].begin(); it != before[column + 1].end(); ++it)
        {
            it->second *= inv;
        }
    }

    // The last state. The states are put in order first, so that the draw does
    // not depend on the order in which the map holds them.
    std::vector<Step> steps;
    for (StateMap::const_iterator it = after[num_columns].begin(); it != after[num_columns].end(); ++it)
    {
        Step s;
        s.state  = it->first;
        s.event  = 0;
        s.weight = it->second;
        steps.push_back(s);
    }
    std::sort(steps.begin(), steps.end(), [](const Step& a, const Step& b) { return a.state < b.state; });

    double total = 0.0;
    for (size_t i=0; i<steps.size(); i++)
    {
        total += steps[i].weight;
    }
    double u = rng.uniform01() * total;
    std::uint64_t state = steps.back().state;
    for (size_t i=0; i<steps.size(); i++)
    {
        u -= steps[i].weight;
        if ( u < 0.0 )
        {
            state = steps[i].state;
            break;
        }
    }

    for (size_t level = num_columns + 1; level-- > 0; )
    {
        // the silent events between the column and this point, the last one first
        while ( true )
        {
            const double silent_total = findPrecedingEvents(silent_events, after[level], state, steps);
            StateMap::const_iterator it = before[level].find(state);
            const double direct = ( it == before[level].end() ) ? 0.0 : it->second;

            u = rng.uniform01() * (direct + silent_total);
            if ( u < direct || steps.empty() )
            {
                break;
            }
            u -= direct;

            size_t chosen = steps.size() - 1;
            for (size_t i=0; i<steps.size(); i++)
            {
                u -= steps[i].weight;
                if ( u < 0.0 )
                {
                    chosen = i;
                    break;
                }
            }
            drawn.push_back( silent_events[ steps[chosen].event ] );
            state = steps[chosen].state;
        }

        if ( level == 0 )
        {
            break;
        }

        // the event that emitted the column
        const double column_total = findPrecedingEvents(tables[level - 1], after[level - 1], state, steps);
        if ( steps.empty() )
        {
            throw RbException("TKF91: failed to draw the events of an alignment.");
        }
        u = rng.uniform01() * column_total;
        size_t chosen = steps.size() - 1;
        for (size_t i=0; i<steps.size(); i++)
        {
            u -= steps[i].weight;
            if ( u < 0.0 )
            {
                chosen = i;
                break;
            }
        }
        drawn.push_back( tables[level - 1][ steps[chosen].event ] );
        state = steps[chosen].state;
    }

    std::reverse(drawn.begin(), drawn.end());
}


/**
 * Draw the rate category of an event that drawEvents has drawn, and the state
 * of its link at each node at which the link is present.
 *
 * The weight of an event is the average of its weights under the rate
 * categories, so the category is drawn in proportion to those weights. The
 * states are then drawn from the node at which the link is born down the
 * tree, each given the state above it: the state at the birth node in
 * proportion to pi(a) f(a), and the state g at a descendant in proportion to
 * ( H p(a->g) + N pi(g) ) f(g), where f is the vector made by peel.
 *
 * @param e             The event.
 * @param rng           The random number generator.
 * @param category      On return, the rate category.
 * @param node_states   On return, the state at each node, -1 where the link is absent.
 */
void TKF91Chain::drawLinkStates(const Event& e, RandomNumberGenerator& rng, size_t& category, std::vector<int>& node_states)
{

    const size_t n = num_states;
    const size_t r = (size_t)e.birth_node;
    const size_t column = ( e.column >= 0 ) ? (size_t)e.column : silent_column;

    node_states.assign(num_nodes, -1);

    // the vectors in the work space are those of this event
    partial_work.clear();
    partial_ln_scale.clear();
    partial_index.resize(num_nodes);
    for (size_t i=0; i<num_nodes; i++)
    {
        partial_index[i].clear();
    }

    std::vector<double> weights(n);

    category = 0;
    if ( num_categories > 1 )
    {
        std::vector<double> category_weights(num_categories, 0.0);
        std::vector<double> category_scales(num_categories, 0.0);
        for (size_t k=0; k<num_categories; k++)
        {
            // peel can move the work space, so the vector is looked up after the call
            const size_t position = peel((int)r, e.alive_mask, column, k);
            const double* const fr = partial_work.data() + position;
            for (size_t a=0; a<n; a++)
            {
                category_weights[k] += frequencies[a] * fr[a];
            }
            category_scales[k] = partial_ln_scale[position / n];
        }
        const double top = *std::max_element(category_scales.begin(), category_scales.end());
        for (size_t k=0; k<num_categories; k++)
        {
            if ( category_scales[k] != top )
            {
                category_weights[k] *= std::exp(category_scales[k] - top);
            }
        }
        double u = rng.uniform01() * std::accumulate(category_weights.begin(), category_weights.end(), 0.0);
        category = num_categories - 1;
        for (size_t k=0; k<num_categories; k++)
        {
            u -= category_weights[k];
            if ( u < 0.0 )
            {
                category = k;
                break;
            }
        }
    }

    // the state at the node at which the link is born
    {
        const size_t position = peel((int)r, e.alive_mask, column, category);
        const double* const fr = partial_work.data() + position;
        double total = 0.0;
        for (size_t a=0; a<n; a++)
        {
            weights[a] = frequencies[a] * fr[a];
            total += weights[a];
        }
        for (size_t a=0; a<n; a++)
        {
            weights[a] /= total;
        }
        node_states[r] = drawState(weights.data(), rng);
    }

    // a node comes after its descendants, so go from r down
    const size_t lo = r + 1 - subtree_size[r];
    for (size_t i=r; i-- > lo; )
    {
        if ( ((e.alive_mask >> i) & 1) == 0 )
        {
            continue;
        }
        const int a = node_states[ (size_t)tree.parent[i] ];

        const double* const tp = transition_probabilities[i * num_categories + category];
        const double h  = homologous_probability[i];
        const double nh = non_homologous_probability[i];

        // f of the node: 1 for the state of a tip whose state is known, a vector otherwise
        size_t known = n;
        if ( is_leaf[i] )
        {
            known = (size_t)states[(size_t)tree.sequence_row[i] * num_columns + column];
        }
        if ( known < n )
        {
            node_states[i] = (int)known;
            continue;
        }

        const size_t position = peel((int)i, e.alive_mask, column, category);
        const double* const fi = partial_work.data() + position;
        double total = 0.0;
        for (size_t g=0; g<n; g++)
        {
            weights[g] = ( h * tp[(size_t)a * n + g] + nh * frequencies[g] ) * fi[g];
            total += weights[g];
        }
        for (size_t g=0; g<n; g++)
        {
            weights[g] /= total;
        }
        node_states[i] = drawState(weights.data(), rng);
    }
}


/** Draw a state from the probabilities p (one for each state). */
int TKF91Chain::drawState(const double* p, RandomNumberGenerator& rng) const
{

    double u = rng.uniform01();
    int last = 0;
    for (size_t s=0; s<num_states; s++)
    {
        if ( p[s] > 0.0 )
        {
            last = (int)s;
            u -= p[s];
            if ( u < 0.0 )
            {
                break;
            }
        }
    }

    return last;
}


/**
 * The sets of nodes at which a link born at r can be present, given the tips
 * that have a residue in the column (emit_mask).
 */
void TKF91Chain::enumerateAlivePatterns(int r, std::uint64_t emit_mask, std::vector<std::uint64_t>& out) const
{

    out.clear();

    if ( is_leaf[r] )
    {
        // a link born at a leaf is present there, so the leaf must have the residue
        if ( (emit_mask >> r) & 1 )
        {
            out.push_back((std::uint64_t)1 << r);
        }
        return;
    }

    // The root is a tip with a descendant. Its sequence is observed, so a link
    // is present there exactly when the column has a residue there. (No silent
    // event is born at the root.)
    if ( tree.sequence_row[r] >= 0 && ((emit_mask >> r) & 1) == 0 )
    {
        return;
    }

    std::vector<std::uint64_t> options[2];

    for (int pass=0; pass<2; pass++)
    {
        const int c = (pass == 0) ? tree.left[r] : tree.right[r];

        if ( c < 0 )
        {
            options[pass].push_back(0);         // the root has one descendant only
            continue;
        }

        const std::uint64_t needed = emit_mask & subtree[c];
        if ( needed == 0 )
        {
            options[pass].push_back(0);         // the link is absent from the whole subtree of the descendant
        }

        if ( is_leaf[c] )
        {
            if ( needed != 0 )
            {
                options[pass].push_back((std::uint64_t)1 << c);
            }
        }
        else
        {
            std::vector<std::uint64_t> sub;
            enumerateAlivePatterns(c, emit_mask, sub);
            options[pass].insert(options[pass].end(), sub.begin(), sub.end());
        }
    }

    const std::uint64_t r_bit = ((std::uint64_t)1 << r);
    for (size_t i=0; i<options[0].size(); i++)
    {
        for (size_t j=0; j<options[1].size(); j++)
        {
            out.push_back(r_bit | options[0][i] | options[1][j]);
        }
    }
}


/**
 * The ways of reaching a state by one of the events of a table: each state
 * that has a probability in from, with each event that can happen in it and
 * leads to the state. They are put in the order of the state before and then
 * of the event, so that a draw among them does not depend on the order in
 * which the map holds its states.
 *
 * @param events    The table of events.
 * @param from      The probability of each state before the event.
 * @param state     The state after the event.
 * @param steps     On return, the ways of reaching the state.
 * @return          The sum of their weights.
 */
double TKF91Chain::findPrecedingEvents(const std::vector<Event>& events, const StateMap& from, std::uint64_t state, std::vector<Step>& steps) const
{

    steps.clear();

    for (StateMap::const_iterator it = from.begin(); it != from.end(); ++it)
    {
        const std::uint64_t s = it->first;
        for (size_t i=0; i<events.size(); i++)
        {
            const Event& e = events[i];
            if ( ((s >> e.birth_node) & 1) == 0 || ((s & ~e.clear_mask) | e.alive_mask) != state )
            {
                continue;
            }
            Step step;
            step.state  = s;
            step.event  = i;
            step.weight = it->second * e.weight;
            steps.push_back(step);
        }
    }

    std::sort(steps.begin(), steps.end(), [](const Step& a, const Step& b) { return a.state < b.state || ( a.state == b.state && a.event < b.event ); });

    double total = 0.0;
    for (size_t i=0; i<steps.size(); i++)
    {
        total += steps[i].weight;
    }

    return total;
}


/**
 * The weight of the event in which a link is born at r and is present at the
 * nodes of alive_mask. With more than one rate category it is the average of
 * the weights of the categories.
 *
 * @param ln_scale  On return, the log of the factor that the weight is given
 *                  without (0 unless a vector of peel was rescaled).
 */
double TKF91Chain::patternWeight(int r, std::uint64_t alive_mask, size_t column, double& ln_scale)
{

    // A link that is present at one node only crosses no branch, so its weight
    // is the same for every category.
    const bool one_node = ((alive_mask & (alive_mask - 1)) == 0);
    const size_t num_peels = (one_node == true) ? 1 : num_categories;

    // the vectors of the categories can have different factors; the weight is
    // given on the scale of the largest
    ln_scale = 0.0;
    bool same_scale = true;
    for (size_t k=0; k<num_peels; k++)
    {
        const double s = partial_ln_scale[ peel(r, alive_mask, column, k) / num_states ];
        if ( k == 0 )
        {
            ln_scale = s;
        }
        else if ( s != ln_scale )
        {
            same_scale = false;
            if ( s > ln_scale )
            {
                ln_scale = s;
            }
        }
    }

    double total = 0.0;
    for (size_t k=0; k<num_peels; k++)
    {
        const size_t position = peel(r, alive_mask, column, k);

        // the state of the new link is drawn from the stationary frequencies
        const double* const fr = partial_work.data() + position;
        if ( same_scale == true )
        {
            for (size_t a=0; a<num_states; a++)
            {
                total += frequencies[a] * fr[a];
            }
        }
        else
        {
            const double factor = std::exp( partial_ln_scale[position / num_states] - ln_scale );
            for (size_t a=0; a<num_states; a++)
            {
                total += factor * ( frequencies[a] * fr[a] );
            }
        }
    }
    if ( num_peels > 1 )
    {
        total /= (double)num_peels;
    }

    return birth_probability[r] * total;
}


/**
 * The probability of what lies below a node, given the state of the link at
 * the node, for one rate category and for the nodes of alive_mask at which the
 * link is present. The result is a vector with one entry for each state, in
 * the work space; its position there is returned.
 *
 * The vector depends on the nodes of alive_mask in the subtree of the node
 * only, and many events of a column are the same below a node. A vector is
 * therefore computed once for a column: partial_index has, for each node, the
 * vectors that are in the work space (see buildEventTable, which empties it).
 *
 * @param node          The node.
 * @param alive_mask    The nodes at which the link is present.
 * @param column        The column of the alignment, or silent_column.
 * @param category      The rate category.
 * @return              The position of the vector in partial_work.
 */
size_t TKF91Chain::peel(int node, std::uint64_t alive_mask, size_t column, size_t category)
{

    const size_t n = num_states;
    const size_t i = (size_t)node;
    const std::uint64_t mask = alive_mask & subtree[i];

    std::vector<Partial>& known = partial_index[i];
    for (size_t j=0; j<known.size(); j++)
    {
        if ( known[j].alive_mask == mask && known[j].category == category )
        {
            return known[j].position;
        }
    }

    // The vectors of the descendants come first, because making them can move
    // the work space. A descendant that is a tip with a known state needs no
    // vector: it has 1 for that state and 0 for the others.
    const size_t no_vector = static_cast<size_t>(-1);
    size_t descendant_position[2] = { no_vector, no_vector };
    size_t descendant_state[2]    = { n, n };
    for (int pass=0; pass<2; pass++)
    {
        const int c = (pass == 0) ? tree.left[i] : tree.right[i];
        if ( c < 0 || ((mask >> c) & 1) == 0 )
        {
            continue;
        }
        if ( is_leaf[c] )
        {
            descendant_state[pass] = (size_t)states[(size_t)tree.sequence_row[c] * num_columns + column];
        }
        if ( descendant_state[pass] >= n )
        {
            descendant_position[pass] = peel(c, mask, column, category);
        }
    }

    const size_t position = partial_work.size();
    partial_work.resize(position + n);
    partial_ln_scale.resize(position / n + 1, 0.0);
    partial_ln_scale[position / n] = 0.0;
    double* const fi = partial_work.data() + position;

    Partial p;
    p.alive_mask = mask;
    p.category   = category;
    p.position   = position;
    partial_index[i].push_back(p);

    if ( tree.sequence_row[i] >= 0 )
    {
        // A tip: 1 for the observed state (for each state of the set, if
        // the state is not known exactly), 0 otherwise. For the root this
        // is then multiplied by the factor of its descendant, below.
        // (A silent event has no tips.)
        std::memset(fi, 0, n * sizeof(double));
        const size_t s = (size_t)states[(size_t)tree.sequence_row[i] * num_columns + column];
        if ( s < n )
        {
            fi[s] = 1.0;
        }
        else
        {
            const std::vector<size_t>& set = state_sets[s - n];
            for (size_t j=0; j<set.size(); j++)
            {
                fi[ set[j] ] = 1.0;
            }
        }
        if ( is_leaf[i] )
        {
            return position;
        }
    }
    else
    {
        for (size_t a=0; a<n; a++)
        {
            fi[a] = 1.0;
        }
    }

    for (int pass=0; pass<2; pass++)
    {
        const int c = (pass == 0) ? tree.left[i] : tree.right[i];
        if ( c < 0 )
        {
            continue;                       // the root has one descendant only
        }

        if ( ((mask >> c) & 1) == 0 )
        {
            // the link is absent at the descendant and everywhere below it
            const double e = extinction_probability[c];
            for (size_t a=0; a<n; a++)
            {
                fi[a] *= e;
            }
            continue;
        }

        const double* const tp = transition_probabilities[(size_t)c * num_categories + category];
        const double hc = homologous_probability[c];
        const double nc = non_homologous_probability[c];

        // sum over the state g at the descendant of ( H p(a->g) + N pi(g) ) f(g).
        // The N part does not depend on a. A state a with probability 0 at
        // this node (the root with its residue) stays at 0 and is left out.
        if ( descendant_state[pass] < n )
        {
            // f is 1 for the state of the descendant and 0 for the others
            const size_t s = descendant_state[pass];
            const double new_term = nc * frequencies[s];
            for (size_t a=0; a<n; a++)
            {
                if ( fi[a] != 0.0 )
                {
                    const double dot = tp[a * n + s];
                    fi[a] *= (hc * dot + new_term);
                }
            }
            continue;
        }

        const double* const fc = partial_work.data() + descendant_position[pass];

        double pi_dot_f = 0.0;
        for (size_t g=0; g<n; g++)
        {
            pi_dot_f += frequencies[g] * fc[g];
        }
        const double new_term = nc * pi_dot_f;

        for (size_t a=0; a<n; a++)
        {
            if ( fi[a] != 0.0 )
            {
                const double* const row = tp + a * n;
                double dot = 0.0;
                for (size_t g=0; g<n; g++)
                {
                    dot += row[g] * fc[g];
                }
                fi[a] *= (hc * dot + new_term);
            }
        }
    }

    // The vector has the factors of the vectors below it. If its entries have
    // become very small, a factor is taken out of it too, so that the product
    // over many nodes does not underflow.
    double ln_scale = 0.0;
    for (int pass=0; pass<2; pass++)
    {
        if ( descendant_position[pass] != no_vector )
        {
            ln_scale += partial_ln_scale[ descendant_position[pass] / n ];
        }
    }
    double biggest = 0.0;
    for (size_t a=0; a<n; a++)
    {
        if ( fi[a] > biggest )
        {
            biggest = fi[a];
        }
    }
    if ( biggest > 0.0 && biggest < small_partial )
    {
        const double inv = 1.0 / biggest;
        for (size_t a=0; a<n; a++)
        {
            fi[a] *= inv;
        }
        ln_scale += std::log(biggest);
    }
    partial_ln_scale[position / n] = ln_scale;

    return position;
}


/**
 * Set the alignment.
 *
 * @param nr    The number of rows (the tips of the tree).
 * @param nc    The number of columns.
 * @param s     The states by row (row * nc + column): -1 for a gap; a state;
 *              or, for a residue whose state is not known exactly, the number
 *              of states plus the index of its set of states in sets.
 * @param sets  The sets of states of the residues whose state is not known
 *              exactly.
 */
void TKF91Chain::setAlignment(size_t nr, size_t nc, const std::vector<int>& s, const std::vector< std::vector<size_t> >& sets)
{

    if ( s.size() != nr * nc )
    {
        throw RbException("TKF91: the alignment does not have the size it was given.");
    }

    for (size_t k=0; k<sets.size(); k++)
    {
        if ( sets[k].empty() )
        {
            throw RbException("TKF91: a residue of the alignment has an empty set of states.");
        }
        for (size_t j=0; j<sets[k].size(); j++)
        {
            if ( sets[k][j] >= num_states )
            {
                throw RbException() << "TKF91: state " << sets[k][j] << " in the alignment, but the substitution model has " << num_states << " states.";
            }
        }
    }

    num_rows    = nr;
    num_columns = nc;
    states      = s;
    state_sets  = sets;
}


/**
 * Set the insertion rate lambda and the deletion rate mu, and compute the
 * factors of every branch. The tree must have been set. Requires
 * 0 < lambda < mu: without it the sequences have no stationary length
 * distribution.
 */
void TKF91Chain::setIndelRates(double lambda, double mu)
{

    if ( !(lambda > 0.0) || !(mu > lambda) || std::isfinite(mu) == false )
    {
        throw RbException("TKF91 requires 0 < insertion rate < deletion rate.");
    }

    immortal_probability = 1.0;
    for (size_t i=0; i<num_nodes; i++)
    {
        TKF91::BranchFactors f;
        if ( tree.parent[i] < 0 )
        {
            f = TKF91::rootFactors(lambda, mu);
        }
        else
        {
            f = TKF91::branchFactors(lambda, mu, tree.branch_length[i]);
        }
        birth_probability[i]          = f.birth;
        extinction_probability[i]     = f.extinction;
        homologous_probability[i]     = f.homologous;
        non_homologous_probability[i] = f.non_homologous;
        immortal_probability         *= f.one_minus_birth;
    }
}


/**
 * Set the sizes of the substitution model and its stationary frequencies. The
 * caller then gives the transition probabilities of every branch and rate
 * category (see setTransitionProbabilities). The tree must have been set.
 *
 * @param ns    The number of states.
 * @param nc    The number of rate categories.
 * @param f     The stationary frequencies.
 */
void TKF91Chain::setSubstitutionModel(size_t ns, size_t nc, const std::vector<double>& f)
{

    if ( ns == 0 || nc == 0 || f.size() != ns )
    {
        throw RbException("TKF91: the substitution model needs at least one state and one rate category, and one frequency for each state.");
    }

    num_states     = ns;
    num_categories = nc;
    frequencies    = f;

    transition_probabilities.assign(num_nodes * num_categories, NULL);
}


/**
 * Set the tree. The nodes must be in post-order and the tree must be rooted at
 * a tip (see TKF91Tree). A tree with more than max_nodes nodes can be set, and
 * an alignment can be drawn on it, but the probability of an alignment cannot
 * be computed on it.
 */
void TKF91Chain::setTree(const TKF91Tree& t)
{

    const size_t n = t.size();
    if ( t.left.size() != n || t.right.size() != n || t.sequence_row.size() != n || t.branch_length.size() != n )
    {
        throw RbException("TKF91: the vectors that describe the tree do not have the same size.");
    }
    tree      = t;
    num_nodes = n;

    is_leaf.assign(n, 0);
    subtree_size.assign(n, 0);
    subtree.assign(n, 0);
    disjoint_lower.assign(n, 0);
    birth_probability.assign(n, 0.0);
    extinction_probability.assign(n, 0.0);
    homologous_probability.assign(n, 0.0);
    non_homologous_probability.assign(n, 0.0);

    for (size_t i=0; i<n; i++)
    {
        const int l = tree.left[i];
        const int r = tree.right[i];
        const bool is_root = (tree.parent[i] < 0);
        const bool has_row = (tree.sequence_row[i] >= 0);

        if ( is_root != (i == n - 1) )
        {
            throw RbException("TKF91: the root of the tree must be its last node in post-order, and the only node without an ancestor.");
        }
        if ( l >= (int)i || r >= (int)i || (l < 0 && r >= 0) )
        {
            throw RbException("TKF91: the nodes of the tree are not in post-order.");
        }

        // the three kinds of node: the root (a tip with at most one descendant),
        // a leaf (a tip with none), and an interior node (two descendants, no sequence)
        const bool ok = is_root ? (has_row && r < 0)
                                : ( (l < 0 && has_row) || (l >= 0 && r >= 0 && has_row == false) );
        if ( ok == false )
        {
            throw RbException("TKF91: the tree must be rooted at a tip, and every interior node must have two descendants.");
        }

        is_leaf[i] = (l < 0) ? 1 : 0;

        // (the bitmasks are of use only when the tree has at most max_nodes nodes)
        std::uint64_t m = (i < max_nodes) ? ((std::uint64_t)1 << i) : 0;
        size_t sz = 1;
        if ( l >= 0 )
        {
            if ( tree.parent[l] != (int)i )
            {
                throw RbException("TKF91: the ancestors and the descendants of the tree do not agree.");
            }
            m  |= subtree[l];
            sz += subtree_size[l];
        }
        if ( r >= 0 )
        {
            if ( tree.parent[r] != (int)i )
            {
                throw RbException("TKF91: the ancestors and the descendants of the tree do not agree.");
            }
            m  |= subtree[r];
            sz += subtree_size[r];
        }
        subtree[i]      = m;
        subtree_size[i] = sz;
    }

    // the nodes that come before a node in post-order and are neither below it nor above it
    for (size_t r=0; r<n && n<=max_nodes; r++)
    {
        std::uint64_t m = 0;
        for (size_t k=0; k<r; k++)
        {
            const bool k_below_r = ((subtree[r] >> k) & 1) != 0;
            const bool r_below_k = ((subtree[k] >> r) & 1) != 0;
            if ( k_below_r == false && r_below_k == false )
            {
                m |= ((std::uint64_t)1 << k);
            }
        }
        disjoint_lower[r] = m;
    }
}


/**
 * Add to every state the probability of reaching it by any number of silent
 * events. The series stops when a term adds less than one part in 10^15.
 */
void TKF91Chain::silentClosure(StateMap& a)
{

    closure_current = a;

    double total_mass = 0.0;
    for (StateMap::const_iterator it = a.begin(); it != a.end(); ++it)
    {
        total_mass += std::fabs(it->second);
    }

    for (size_t iter=0; iter<max_closure_iterations; iter++)
    {
        applyEvents(silent_events, closure_current, closure_next);
        if ( closure_next.empty() )
        {
            return;
        }

        double added_mass = 0.0;
        for (StateMap::const_iterator it = closure_next.begin(); it != closure_next.end(); ++it)
        {
            a[it->first] += it->second;
            added_mass += std::fabs(it->second);
        }

        if ( added_mass <= 1.0e-15 * (total_mass > 0.0 ? total_mass : 1.0) )
        {
            return;
        }
        total_mass += added_mass;

        closure_current.swap(closure_next);
    }

    throw RbException("TKF91: the series over silent events did not converge.");
}


/**
 * Throw unless every branch of the tree has a transition probability matrix
 * for every rate category (see setTransitionProbabilities).
 */
void TKF91Chain::checkTransitionProbabilities(void) const
{

    for (size_t i=0; i<num_nodes; i++)
    {
        for (size_t k=0; k<num_categories; k++)
        {
            if ( tree.parent[i] >= 0 && transition_probabilities[i * num_categories + k] == NULL )
            {
                throw RbException("TKF91: a branch of the tree has no transition probabilities.");
            }
        }
    }
}


/**
 * Set the transition probability matrix of the branch above a node for one
 * rate category, after setSubstitutionModel: the entry from state a to state g
 * is at a * (number of states) + g. The chain keeps the pointer and does not
 * copy the matrix, so the caller must keep the matrix until the chain has been
 * used. The root has no branch and needs no matrix.
 */
void TKF91Chain::setTransitionProbabilities(size_t node, size_t category, const double* p)
{

    transition_probabilities[node * num_categories + category] = p;
}
