#include "TKF91StochasticMapper.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#include "RandomNumberGenerator.h"
#include "RbException.h"
#include "TKF91BranchFactors.h"
#include "TKF91Chain.h"

using namespace RevBayesCore;


/**
 * The links present on the branch above a node at a distance from its upper
 * end, in their order, with their states at that point.
 *
 * @param node  The node below the branch.
 * @param time  The distance from the upper end of the branch.
 * @param s     On return, the links and their states.
 */
void TKF91History::sequenceAt(size_t node, double time, std::vector<Residue>& s) const
{

    s = sequences[ (size_t)parent[node] ];

    const std::vector<Event>& on_branch = events[node];
    for (size_t i=0; i<on_branch.size(); i++)
    {
        const Event& e = on_branch[i];
        if ( e.time > time )
        {
            break;
        }

        size_t at = s.size();
        const int wanted = ( e.kind == INSERTION ) ? e.left : e.link;
        for (size_t j=0; j<s.size(); j++)
        {
            if ( s[j].link == wanted )
            {
                at = j;
                break;
            }
        }
        if ( at == s.size() && !( e.kind == INSERTION && e.left < 0 ) )
        {
            throw RbException("TKF91: a history has an event for a link that is not present.");
        }

        if ( e.kind == INSERTION )
        {
            Residue r;
            r.link  = e.link;
            r.state = e.to;
            s.insert( s.begin() + ( e.left < 0 ? 0 : (std::ptrdiff_t)at + 1 ), r );
        }
        else if ( e.kind == DELETION )
        {
            s.erase( s.begin() + (std::ptrdiff_t)at );
        }
        else
        {
            s[at].state = e.to;
        }
    }
}


TKF91StochasticMapper::TKF91StochasticMapper(void) :
    lambda( 0.0 ),
    mu( 0.0 ),
    num_states( 0 ),
    fastest( 0.0 )
{

}


/** beta of Thorne et al. (1991) for a time x. */
double TKF91StochasticMapper::beta(double x) const
{

    if ( !(x > 0.0) )
    {
        return 0.0;
    }

    return TKF91::branchFactors(lambda, mu, x).beta;
}


/**
 * The time at which a link is deleted, given that nothing of its family is
 * left a time tau after its insertion.
 *
 * A link that is deleted at time d has no family left at tau if each of its
 * children, born at rate lambda while it lives, leaves nothing. A child born
 * at time s leaves nothing with probability mu beta(tau - s), and
 *
 *     exp( - lambda int_0^d ( 1 - mu beta(tau - s) ) ds )
 *         = ( mu - lambda e^{(lambda-mu)(tau-d)} ) / ( mu - lambda e^{(lambda-mu) tau} ),
 *
 * so the density of d is proportional to
 * mu e^{-mu d} - lambda e^{(lambda-mu) tau} e^{-lambda d}, and its integral to
 * (1 - e^{-mu d}) - e^{(lambda-mu) tau} (1 - e^{-lambda d}). The integral is
 * inverted by bisection.
 *
 * @param rng   The random number generator.
 * @param tau   The time from the insertion of the link to the end of the branch.
 * @return      The time from the insertion to the deletion.
 */
double TKF91StochasticMapper::drawDeathOfExtinctFounder(RandomNumberGenerator& rng, double tau) const
{

    const double c = std::exp( (lambda - mu) * tau );
    const double total  = -std::expm1(-mu * tau) + c * std::expm1(-lambda * tau);
    const double target = rng.uniform01() * total;

    double lo = 0.0;
    double hi = tau;
    for (int i=0; i<64; i++)
    {
        const double mid = 0.5 * (lo + hi);
        const double f = -std::expm1(-mu * mid) + c * std::expm1(-lambda * mid);
        if ( f < target )
        {
            lo = mid;
        }
        else
        {
            hi = mid;
        }
    }

    return 0.5 * (lo + hi);
}


/**
 * The remaining time at which a link is deleted, given that it is deleted
 * and that links of its family are left a time tau after it starts.
 *
 * Let y be the time that remains when the link is deleted. The children that
 * leave links are born while the link lives, at remaining times between y and
 * tau, and the probability that they leave m > 0 links in all is
 *
 *     (1 - lambda beta(tau)) / (1 - lambda beta(y))
 *         (lambda beta(tau))^{m-1} lambda ( beta(tau) - beta(y) ).
 *
 * With the density mu e^{-mu (tau - y)} of the deletion, the density of y is
 * proportional, for every m, to
 *
 *     e^{mu y} ( beta(tau) - beta(y) ) / ( 1 - lambda beta(y) )
 *         = ( e^{mu y} (mu beta(tau) - 1) + e^{lambda y} (1 - lambda beta(tau)) ) / (mu - lambda).
 *
 * Its integral is inverted by bisection. On a short branch the two terms
 * nearly cancel, and the density is tau - y to first order, which is used
 * there.
 *
 * @param rng   The random number generator.
 * @param tau   The time from the start of the link to the end of the branch.
 * @return      The time that remains when the link is deleted.
 */
double TKF91StochasticMapper::drawDeathOfFounder(RandomNumberGenerator& rng, double tau) const
{

    const double u = rng.uniform01();

    const double b  = beta(tau);
    const double c1 = (mu * b - 1.0) / mu;
    const double c2 = (1.0 - lambda * b) / lambda;
    const double total = c1 * std::expm1(mu * tau) + c2 * std::expm1(lambda * tau);

    if ( mu * tau < 1.0e-4 || !(total > 0.0) || std::isfinite(total) == false )
    {
        return tau * ( 1.0 - std::sqrt(1.0 - u) );
    }

    const double target = u * total;
    double lo = 0.0;
    double hi = tau;
    for (int i=0; i<64; i++)
    {
        const double mid = 0.5 * (lo + hi);
        const double f = c1 * std::expm1(mu * mid) + c2 * std::expm1(lambda * mid);
        if ( f < target )
        {
            lo = mid;
        }
        else
        {
            hi = mid;
        }
    }

    return 0.5 * (lo + hi);
}


/** A waiting time with a rate. */
double TKF91StochasticMapper::drawExponential(RandomNumberGenerator& rng, double rate) const
{

    double u = rng.uniform01();
    while ( !(u > 0.0) )
    {
        u = rng.uniform01();
    }

    return -std::log(u) / rate;
}


/**
 * Draw the links of one family on a branch: a link at the upper end of the
 * branch (the founder) and the links inserted on the branch, directly or
 * through other inserted links, to its right.
 *
 * @param rng                   The random number generator.
 * @param length                The length of the branch.
 * @param founder_survives      Is the founder at the lower end? (The link that cannot be deleted always is.)
 * @param m                     The number of links of the family at the lower end, without the founder.
 * @param links                 On return, the links of the family; the first is the founder.
 * @param survivors             On return, the links at the lower end, without the founder, from left to right, as positions in links.
 */
void TKF91StochasticMapper::drawFamily(RandomNumberGenerator& rng, double length, bool founder_survives, size_t m, std::vector<BranchLink>& links, std::vector<int>& survivors) const
{

    links.clear();
    survivors.clear();

    BranchLink founder;
    founder.parent = -1;
    founder.birth  = 0.0;
    founder.death  = -1.0;
    links.push_back(founder);

    extendFamily(rng, length, 0, founder_survives, m, links, survivors);
}


/**
 * Draw a history of the alignment of a chain. The chain must be ready for
 * computeLnProbability (see TKF91Chain), and the rates of this object must be
 * those of the chain.
 *
 * @param chain     The chain.
 * @param rng       The random number generator.
 * @param h         On return, the history.
 */
void TKF91StochasticMapper::drawHistory(TKF91Chain& chain, RandomNumberGenerator& rng, TKF91History& h) const
{

    const TKF91Tree& tree = chain.getTree();
    const size_t num_nodes = tree.size();
    const size_t num_categories = chain.getNumberOfCategories();
    const size_t n = num_states;

    h.column.clear();
    h.parent        = tree.parent;
    h.branch_length = tree.branch_length;
    h.events.assign(num_nodes, std::vector<TKF91History::Event>());
    h.sequences.assign(num_nodes, std::vector<TKF91History::Residue>());

    if ( num_nodes == 0 )
    {
        return;
    }
    if ( n != chain.getNumberOfStates() || category_rates.size() != num_categories )
    {
        throw RbException("TKF91: the substitution model of a history is not that of its alignment.");
    }

    // 1. the events of the chain, with the rate category and the states of each
    std::vector<TKF91Chain::Event> lineages;
    chain.drawEvents(rng, lineages);

    const size_t num_lineages = lineages.size();
    std::vector<size_t> categories(num_lineages, 0);
    std::vector< std::vector<int> > states(num_lineages);
    std::vector< std::vector<int> > link_at(num_lineages, std::vector<int>(num_nodes, -1));
    for (size_t i=0; i<num_lineages; i++)
    {
        chain.drawLinkStates(lineages[i], rng, categories[i], states[i]);
    }

    // a link of an event at a node; called in the order of the sequence at the node
    auto place = [&](size_t lineage, size_t node, int link)
    {
        link_at[lineage][node] = link;
        if ( tree.sequence_row[node] >= 0 )
        {
            h.column[(size_t)link] = lineages[lineage].column;
        }
        TKF91History::Residue r;
        r.link  = link;
        r.state = states[lineage][node];
        h.sequences[node].push_back(r);
    };

    // the links at the root
    const size_t root = num_nodes - 1;
    for (size_t i=0; i<num_lineages; i++)
    {
        if ( (lineages[i].alive_mask >> root) & 1 )
        {
            h.column.push_back(-1);
            place(i, root, (int)h.column.size() - 1);
        }
    }

    struct Family {

        int                     lineage;        // the event of the founder, -1 for the link that cannot be deleted
        bool                    at_lower_end;   // is the event present at the lower end of the branch?
        std::vector<size_t>     born;           // the events born on the branch after the founder
    };

    std::vector<Family> families;
    std::vector<BranchLink> branch_links;
    std::vector<int> survivors;
    std::vector<int> ids;
    std::vector<int> lineage_of;
    std::vector<TKF91History::Residue> replayed;

    // 2. and 3. the branches, an upper branch before the branches below it
    for (size_t v=root; v-- > 0; )
    {
        const size_t u = (size_t)tree.parent[v];
        const double length = tree.branch_length[v];
        std::vector<TKF91History::Event>& events = h.events[v];

        // The families. The events are in the order of the sequence at every
        // node, so the links born on this branch after a link at the upper
        // end, and before the next such link, are its family.
        families.clear();
        Family first;
        first.lineage      = -1;
        first.at_lower_end = true;
        families.push_back(first);
        for (size_t i=0; i<num_lineages; i++)
        {
            const TKF91Chain::Event& e = lineages[i];
            if ( (e.alive_mask >> u) & 1 )
            {
                Family f;
                f.lineage      = (int)i;
                f.at_lower_end = ( ((e.alive_mask >> v) & 1) != 0 );
                families.push_back(f);
            }
            else if ( (size_t)e.birth_node == v )
            {
                if ( families.back().at_lower_end == false )
                {
                    throw RbException("TKF91: the events of a history are not in the order of the sequences.");
                }
                families.back().born.push_back(i);
            }
        }

        for (size_t k=0; k<families.size(); k++)
        {
            const Family& family = families[k];

            // is the founder at the lower end, and how many other links of its family are?
            bool survives = true;
            size_t m = family.born.size();
            int a = -1;
            int g = -1;
            double rate = 1.0;
            const double* tp = NULL;
            if ( family.lineage >= 0 )
            {
                const size_t l = (size_t)family.lineage;
                a    = states[l][u];
                rate = category_rates[ categories[l] ];
                if ( family.at_lower_end == false )
                {
                    survives = false;
                }
                else
                {
                    // the two terms of the factor of the branch: the link itself, or a link of its family in its place
                    g  = states[l][v];
                    tp = chain.getTransitionProbabilities(v, categories[l]);
                    const double same  = chain.getHomologousProbability(v) * tp[(size_t)a * n + (size_t)g];
                    const double other = chain.getNonHomologousProbability(v) * frequencies[(size_t)g];
                    survives = ( rng.uniform01() * (same + other) < same );
                    if ( survives == false )
                    {
                        m++;
                    }
                }
            }

            drawFamily(rng, length, survives, m, branch_links, survivors);
            if ( survivors.size() != m )
            {
                throw RbException("TKF91: a family of links of a history does not have the size it was given.");
            }

            // the number of each link in the history, and the event of each link at the lower end
            ids.assign(branch_links.size(), -1);
            lineage_of.assign(branch_links.size(), -1);
            ids[0] = ( family.lineage >= 0 ) ? link_at[(size_t)family.lineage][u] : -1;
            for (size_t i=1; i<branch_links.size(); i++)
            {
                h.column.push_back(-1);
                ids[i] = (int)h.column.size() - 1;
            }

            size_t next = 0;
            if ( family.lineage >= 0 && family.at_lower_end == true )
            {
                if ( survives == true )
                {
                    place((size_t)family.lineage, v, ids[0]);
                }
                else
                {
                    lineage_of[ (size_t)survivors[0] ] = family.lineage;
                    next = 1;
                }
            }
            for (size_t i=0; i<family.born.size(); i++)
            {
                lineage_of[ (size_t)survivors[next + i] ] = (int)family.born[i];
            }
            for (size_t i=0; i<survivors.size(); i++)
            {
                place((size_t)lineage_of[ (size_t)survivors[i] ], v, ids[ (size_t)survivors[i] ]);
            }

            // the founder
            if ( family.lineage >= 0 )
            {
                if ( survives == true )
                {
                    if ( drawPath(rng, rate, length, a, g, tp[(size_t)a * n + (size_t)g], ids[0], 0.0, events) == false )
                    {
                        throw RbException("TKF91: failed to draw the substitutions of a link between its two states.");
                    }
                }
                else
                {
                    TKF91History::Event d;
                    d.kind = TKF91History::DELETION;
                    d.time = branch_links[0].death;
                    d.link = ids[0];
                    d.from = drawPathForward(rng, rate, branch_links[0].death, a, ids[0], 0.0, events);
                    d.to   = -1;
                    d.left = -1;
                    events.push_back(d);
                }
            }

            // the links inserted on the branch
            for (size_t i=1; i<branch_links.size(); i++)
            {
                const BranchLink& b = branch_links[i];

                TKF91History::Event born;
                born.kind = TKF91History::INSERTION;
                born.time = b.birth;
                born.link = ids[i];
                born.from = -1;
                born.left = ids[ (size_t)b.parent ];
                const size_t at = events.size();
                events.push_back(born);

                if ( b.death < 0.0 )
                {
                    // at the lower end: its state there is known, so go back from it
                    const size_t l = (size_t)lineage_of[i];
                    const int first_state = drawPathBackward(rng, category_rates[ categories[l] ], length - b.birth, states[l][v], ids[i], b.birth, events);
                    events[at].to = first_state;
                }
                else
                {
                    // inserted and deleted on the branch: nothing is known about it
                    size_t category = 0;
                    if ( num_categories > 1 )
                    {
                        category = std::min( (size_t)(rng.uniform01() * (double)num_categories), num_categories - 1 );
                    }
                    const int first_state = drawState(rng, frequencies.data());
                    events[at].to = first_state;

                    TKF91History::Event d;
                    d.kind = TKF91History::DELETION;
                    d.time = b.death;
                    d.link = ids[i];
                    d.from = drawPathForward(rng, category_rates[category], b.death - b.birth, first_state, ids[i], b.birth, events);
                    d.to   = -1;
                    d.left = -1;
                    events.push_back(d);
                }
            }
        }

        std::stable_sort(events.begin(), events.end(), [](const TKF91History::Event& x, const TKF91History::Event& y) { return x.time < y.time; });

        // Go through the events of the branch: this gives the link to the left
        // of each deleted link, and the sequence at the lower end, which must
        // be the one the events of the chain gave.
        replayed = h.sequences[u];
        for (size_t i=0; i<events.size(); i++)
        {
            TKF91History::Event& e = events[i];
            size_t at = replayed.size();
            const int wanted = ( e.kind == TKF91History::INSERTION ) ? e.left : e.link;
            for (size_t j=0; j<replayed.size(); j++)
            {
                if ( replayed[j].link == wanted )
                {
                    at = j;
                    break;
                }
            }
            if ( e.kind == TKF91History::INSERTION )
            {
                if ( at == replayed.size() && e.left >= 0 )
                {
                    throw RbException("TKF91: a link of a history is inserted after a link that is not present.");
                }
                TKF91History::Residue r;
                r.link  = e.link;
                r.state = e.to;
                replayed.insert( replayed.begin() + ( e.left < 0 ? 0 : (std::ptrdiff_t)at + 1 ), r );
                continue;
            }
            if ( at == replayed.size() || replayed[at].state != e.from )
            {
                throw RbException("TKF91: an event of a history does not start from the state of its link.");
            }
            if ( e.kind == TKF91History::DELETION )
            {
                e.left = ( at > 0 ) ? replayed[at - 1].link : -1;
                replayed.erase( replayed.begin() + (std::ptrdiff_t)at );
            }
            else
            {
                replayed[at].state = e.to;
            }
        }

        bool same = ( replayed.size() == h.sequences[v].size() );
        for (size_t i=0; i<replayed.size() && same==true; i++)
        {
            same = ( replayed[i].link == h.sequences[v][i].link && replayed[i].state == h.sequences[v][i].state );
        }
        if ( same == false )
        {
            throw RbException("TKF91: the events of a history do not give the sequence at the lower end of a branch.");
        }
    }
}


/**
 * Draw the substitutions of a link on a stretch of a branch, given its states
 * at both ends, by uniformization.
 *
 * With m the largest rate of leaving a state and R = I + Q / m, the number of
 * steps k has probability proportional to Poisson(k; m r t) (R^k)_ag. Given k,
 * the times of the steps are uniform on the stretch, and the states are drawn
 * one after the other, the state c after the state x at step i in proportion
 * to R_xc (R^(k-i))_cg. A step that stays in its state is no substitution.
 *
 * @param rng           The random number generator.
 * @param rate          The rate of the rate category.
 * @param length        The length of the stretch.
 * @param from          The state at its start.
 * @param to            The state at its end.
 * @param probability   The probability of the end state given the start state; the sum over k stops when it reaches a point drawn below it.
 * @param link          The link.
 * @param offset        The time at which the stretch starts.
 * @param out           The substitutions are added at the end.
 * @return              False if no path could be drawn.
 */
bool TKF91StochasticMapper::drawPath(RandomNumberGenerator& rng, double rate, double length, int from, int to, double probability, int link, double offset, std::vector<TKF91History::Event>& out) const
{

    const size_t n = num_states;
    const size_t a = (size_t)from;
    const size_t g = (size_t)to;
    const double* const q = rate_matrix.data();

    const double expected_steps = fastest * rate * length;
    if ( !(expected_steps > 0.0) || std::isfinite(expected_steps) == false )
    {
        return a == g;                      // nothing can happen on this stretch
    }

    // 1. the number of steps. work holds the vectors w_k = R^k e_g, so that (R^k)_ag = w_k[a].
    const size_t max_steps = (size_t)(expected_steps + 12.0 * std::sqrt(expected_steps) + 40.0);
    const double u = rng.uniform01();
    const double target = u * probability;
    const double ln_expected = std::log(expected_steps);
    double ln_poisson = -expected_steps;
    double sum = 0.0;
    bool found = false;
    size_t num_steps = 0;

    std::vector<double> terms;
    std::vector<double> work(n, 0.0);
    work[g] = 1.0;
    for (size_t k=0; k<=max_steps; k++)
    {
        if ( k > 0 )
        {
            // w_k = R w_(k-1) = w_(k-1) + Q w_(k-1) / m
            work.resize((k + 1) * n);
            const double* const previous = work.data() + (k - 1) * n;
            double* const next = work.data() + k * n;
            for (size_t x=0; x<n; x++)
            {
                const double* const row = q + x * n;
                double dot = 0.0;
                for (size_t c=0; c<n; c++)
                {
                    dot += row[c] * previous[c];
                }
                const double value = previous[x] + dot / fastest;
                next[x] = ( value > 0.0 ) ? value : 0.0;
            }
            ln_poisson += ln_expected - std::log((double)k);
        }
        const double term = std::exp(ln_poisson) * work[k * n + a];
        terms.push_back(term);
        sum += term;
        if ( sum > 0.0 && probability > 0.0 && sum >= target )
        {
            num_steps = k;
            found = true;
            break;
        }
    }
    if ( found == false )
    {
        // the probability given was more than the sum: draw from the terms themselves
        if ( !(sum > 0.0) )
        {
            return false;
        }
        const double target2 = u * sum;
        double acc = 0.0;
        for (size_t k=0; k<terms.size(); k++)
        {
            acc += terms[k];
            if ( terms[k] > 0.0 )
            {
                num_steps = k;              // the last term that is possible, if rounding leaves acc short
                if ( acc >= target2 )
                {
                    break;
                }
            }
        }
    }
    if ( num_steps == 0 )
    {
        return true;
    }

    // 2. the times of the steps
    terms.resize(num_steps);
    for (size_t i=0; i<num_steps; i++)
    {
        terms[i] = rng.uniform01() * length;
    }
    std::sort(terms.begin(), terms.end());

    // 3. the states
    size_t current = a;
    for (size_t i=1; i<=num_steps; i++)
    {
        const double* const w = work.data() + (num_steps - i) * n;
        const double* const row = q + current * n;
        double norm = 0.0;
        for (size_t c=0; c<n; c++)
        {
            const double r = ( (c == current) ? 1.0 : 0.0 ) + row[c] / fastest;
            if ( r > 0.0 )
            {
                norm += r * w[c];
            }
        }
        if ( !(norm > 0.0) )
        {
            return false;
        }
        const double point = rng.uniform01() * norm;
        double acc = 0.0;
        size_t next = n;
        size_t last_possible = n;
        for (size_t c=0; c<n; c++)
        {
            const double r = ( (c == current) ? 1.0 : 0.0 ) + row[c] / fastest;
            const double weight = ( r > 0.0 ) ? r * w[c] : 0.0;
            if ( weight > 0.0 )
            {
                last_possible = c;
                acc += weight;
                if ( acc >= point )
                {
                    next = c;
                    break;
                }
            }
        }
        if ( next == n )
        {
            next = last_possible;
        }
        if ( next != current )
        {
            TKF91History::Event e;
            e.kind = TKF91History::SUBSTITUTION;
            e.time = offset + terms[i - 1];
            e.link = link;
            e.from = (int)current;
            e.to   = (int)next;
            e.left = -1;
            out.push_back(e);
            current = next;
        }
    }

    return current == g;
}


/**
 * Draw the substitutions that lead to a state over a stretch of a branch,
 * when nothing is known about the start: the link starts from the stationary
 * frequencies. The substitution process is the same in both directions of
 * time, so the path is drawn from the end state and turned around.
 *
 * @param rng       The random number generator.
 * @param rate      The rate of the rate category.
 * @param length    The length of the stretch.
 * @param to        The state at its end.
 * @param link      The link.
 * @param offset    The time at which the stretch starts.
 * @param out       The substitutions are added at the end, in the order of time.
 * @return          The state at the start of the stretch.
 */
int TKF91StochasticMapper::drawPathBackward(RandomNumberGenerator& rng, double rate, double length, int to, int link, double offset, std::vector<TKF91History::Event>& out) const
{

    const size_t first = out.size();
    const int start = drawPathForward(rng, rate, length, to, link, 0.0, out);

    std::reverse(out.begin() + (std::ptrdiff_t)first, out.end());
    for (size_t i=first; i<out.size(); i++)
    {
        out[i].time = offset + (length - out[i].time);
        std::swap(out[i].from, out[i].to);
    }

    return start;
}


/**
 * Draw the substitutions that follow a state over a stretch of a branch, when
 * nothing is known about the end.
 *
 * @param rng       The random number generator.
 * @param rate      The rate of the rate category.
 * @param length    The length of the stretch.
 * @param from      The state at its start.
 * @param link      The link.
 * @param offset    The time at which the stretch starts.
 * @param out       The substitutions are added at the end, in the order of time.
 * @return          The state at the end of the stretch.
 */
int TKF91StochasticMapper::drawPathForward(RandomNumberGenerator& rng, double rate, double length, int from, int link, double offset, std::vector<TKF91History::Event>& out) const
{

    const size_t n = num_states;
    size_t current = (size_t)from;
    double time = 0.0;

    while ( true )
    {
        const double* const row = rate_matrix.data() + current * n;
        const double leaving = -row[current] * rate;
        if ( !(leaving > 0.0) )
        {
            break;
        }
        time += drawExponential(rng, leaving);
        if ( time >= length )
        {
            break;
        }

        double u = rng.uniform01() * (-row[current]);
        size_t next = current;
        for (size_t c=0; c<n; c++)
        {
            if ( c == current || !(row[c] > 0.0) )
            {
                continue;
            }
            next = c;
            u -= row[c];
            if ( u < 0.0 )
            {
                break;
            }
        }
        if ( next == current )
        {
            break;
        }

        TKF91History::Event e;
        e.kind = TKF91History::SUBSTITUTION;
        e.time = offset + time;
        e.link = link;
        e.from = (int)current;
        e.to   = (int)next;
        e.left = -1;
        out.push_back(e);
        current = next;
    }

    return (int)current;
}


/** A state from probabilities (one for each state). */
int TKF91StochasticMapper::drawState(RandomNumberGenerator& rng, const double* p) const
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
 * Draw the links of the family of one link on a branch, given whether the
 * link is at the lower end and how many other links of its family are.
 *
 * Time is counted as the time that remains to the lower end. Let the link
 * start with tau remaining and be deleted with y remaining (y = 0 if it is
 * not deleted). While it lives, a child is inserted to its right at rate
 * lambda. A child inserted with x remaining leaves j links at the lower end
 * (itself included, if it is there) with probability
 *
 *     mu beta(x)                                             for j = 0,
 *     (1 - mu beta(x)) (1 - lambda beta(x)) (lambda beta(x))^{j-1}   for j > 0.
 *
 * The children that leave nothing are therefore a Poisson process of rate
 * lambda mu beta(x), and do not depend on the others. They are drawn by
 * keeping a child of the process of rate lambda with probability mu beta(x).
 *
 * The children that leave links: the probability that the children born
 * between remaining times y and t leave k links in all is, with
 * b = beta(t) and c = beta(y),
 *
 *     V(0) = (1 - lambda b) / (1 - lambda c),
 *     V(k) = V(0) (lambda b)^{k-1} lambda (b - c)            for k > 0.
 *
 * From this, the first child that leaves links is born at a remaining time x
 * for which beta(x) has the distribution function b'^{k-1} (b' - c), scaled
 * to 1 at b, between c and b; it leaves all k links with probability
 * b' / (k b' - (k-1) c) and each number from 1 to k-1 with equal probability.
 * The rest of the links come from the children born after it, between y and
 * x, in the same way. (For a link that is not deleted, c = 0: beta(x) is the
 * largest of k uniform numbers on (0, b), and the number of links of the
 * child is uniform on 1, ..., k.)
 *
 * A child that leaves j > 0 links is itself at the lower end with
 * probability H / (H + N) of the time x, and then has j - 1 other links;
 * otherwise it is deleted and has j. Its family is drawn in the same way.
 *
 * A child is inserted directly to the right of its parent, so the links of a
 * child born later come before those of a child born earlier.
 *
 * @param rng                   The random number generator.
 * @param length                The length of the branch.
 * @param founder               The link, as a position in links.
 * @param founder_survives      Is the link at the lower end?
 * @param m                     The number of other links of its family at the lower end.
 * @param links                 The links of the branch; new links are added at the end.
 * @param survivors             The links at the lower end, from left to right; those of this family are added at the end.
 */
void TKF91StochasticMapper::extendFamily(RandomNumberGenerator& rng, double length, int founder, bool founder_survives, size_t m, std::vector<BranchLink>& links, std::vector<int>& survivors) const
{

    const double start = links[(size_t)founder].birth;
    const double tau = length - start;

    // the time that remains when the founder is deleted
    double y = 0.0;
    if ( founder_survives == false )
    {
        y = ( m == 0 ) ? tau - drawDeathOfExtinctFounder(rng, tau) : drawDeathOfFounder(rng, tau);
        y = std::min( std::max(y, 0.0), tau );
        links[(size_t)founder].death = length - y;
    }

    // the children that leave links: the remaining time at their birth and the number of links
    std::vector< std::pair<double,size_t> > blocks;
    const double b_low = beta(y);
    double upper = tau;
    size_t k = m;
    while ( k > 0 )
    {
        const double b_high = beta(upper);
        const double u = rng.uniform01();

        double b = b_high;
        if ( !(b_low > 0.0) )
        {
            b = b_high * std::pow(u, 1.0 / (double)k);
        }
        else if ( k == 1 )
        {
            b = b_low + u * (b_high - b_low);
        }
        else
        {
            // r^{k-1} (r - c) = u (1 - c) for r = b / b_high between c = b_low / b_high and 1
            const double c = b_low / b_high;
            const double target = u * (1.0 - c);
            double lo = c;
            double hi = 1.0;
            for (int i=0; i<64; i++)
            {
                const double mid = 0.5 * (lo + hi);
                if ( std::pow(mid, (double)(k - 1)) * (mid - c) < target )
                {
                    lo = mid;
                }
                else
                {
                    hi = mid;
                }
            }
            b = b_high * 0.5 * (lo + hi);
        }

        const double x = std::min( std::max(timeOfBeta(b), y), upper );

        size_t j = k;
        if ( k > 1 && !( rng.uniform01() * ((double)k * b - (double)(k - 1) * b_low) < b ) )
        {
            j = 1 + std::min( (size_t)(rng.uniform01() * (double)(k - 1)), k - 2 );
        }

        blocks.push_back( std::make_pair(x, j) );
        k -= j;
        upper = x;
    }

    // the children that leave nothing
    const double end = length - y;
    double time = start;
    while ( true )
    {
        time += drawExponential(rng, lambda);
        if ( time >= end )
        {
            break;
        }
        if ( rng.uniform01() < TKF91::branchFactors(lambda, mu, length - time).extinction )
        {
            BranchLink child;
            child.parent = founder;
            child.birth  = time;
            child.death  = -1.0;
            links.push_back(child);

            std::vector<int> none;
            extendFamily(rng, length, (int)links.size() - 1, false, 0, links, none);
        }
    }

    // the children that leave links, the last one born first
    for (size_t i=blocks.size(); i-- > 0; )
    {
        const double x = blocks[i].first;
        const size_t j = blocks[i].second;

        BranchLink child;
        child.parent = founder;
        child.birth  = length - x;
        child.death  = -1.0;
        links.push_back(child);
        const int position = (int)links.size() - 1;

        const TKF91::BranchFactors f = TKF91::branchFactors(lambda, mu, x);
        if ( rng.uniform01() * (f.homologous + f.non_homologous) < f.homologous )
        {
            survivors.push_back(position);
            extendFamily(rng, length, position, true, j - 1, links, survivors);
        }
        else
        {
            extendFamily(rng, length, position, false, j, links, survivors);
        }
    }
}


/**
 * Set the insertion rate and the deletion rate. Requires
 * 0 < insertion rate < deletion rate.
 */
void TKF91StochasticMapper::setIndelRates(double l, double m)
{

    if ( !(l > 0.0) || !(m > l) || std::isfinite(m) == false )
    {
        throw RbException("TKF91 requires 0 < insertion rate < deletion rate.");
    }

    lambda = l;
    mu     = m;
}


/**
 * Set the rates of the substitution process.
 *
 * @param n     The number of states.
 * @param q     The rates by rows (from state a to state g at a * n + g); the diagonal is not read.
 * @param f     The stationary frequencies.
 * @param r     The rate of each rate category.
 */
void TKF91StochasticMapper::setRateMatrix(size_t n, const std::vector<double>& q, const std::vector<double>& f, const std::vector<double>& r)
{

    if ( n == 0 || q.size() != n * n || f.size() != n || r.empty() )
    {
        throw RbException("TKF91: a history needs a rate for every pair of states, a frequency for every state and a rate for every rate category.");
    }

    num_states     = n;
    rate_matrix    = q;
    frequencies    = f;
    category_rates = r;

    fastest = 0.0;
    for (size_t a=0; a<n; a++)
    {
        double leaving = 0.0;
        for (size_t g=0; g<n; g++)
        {
            if ( g != a )
            {
                leaving += rate_matrix[a * n + g];
            }
        }
        rate_matrix[a * n + a] = -leaving;
        fastest = std::max(fastest, leaving);
    }
}


/** The time x at which beta(x) = b: e^{(lambda-mu) x} = (1 - mu b) / (1 - lambda b). */
double TKF91StochasticMapper::timeOfBeta(double b) const
{

    if ( !(b > 0.0) )
    {
        return 0.0;
    }

    const double z = (mu - lambda) * b / (1.0 - lambda * b);
    if ( !(z < 1.0) )
    {
        return std::numeric_limits<double>::infinity();
    }

    return -std::log1p(-z) / (mu - lambda);
}
