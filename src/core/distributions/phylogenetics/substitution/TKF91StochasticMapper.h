#ifndef TKF91StochasticMapper_H
#define TKF91StochasticMapper_H

#include <cstddef>
#include <vector>

namespace RevBayesCore {

    class RandomNumberGenerator;
    class TKF91Chain;

    /**
     * @brief One history of an alignment under the TKF91 model.
     *
     * The history is given on the tree of the alignment (see TKF91Tree): for
     * each node, the links that are present there, in their order in the
     * sequence, and for each branch, the insertions, deletions and
     * substitutions on it, in the order of time. A link is one residue from
     * its insertion to its deletion. Links are numbered from 0 within a
     * history.
     */
    struct TKF91History {

        enum EventKind { INSERTION, DELETION, SUBSTITUTION };

        /** One event on a branch. */
        struct Event {

            EventKind                       kind;                                       //!< What happens
            double                          time;                                       //!< Distance from the upper end of the branch
            int                             link;                                       //!< The link that is inserted, is deleted or changes its state
            int                             from;                                       //!< The state before a substitution or a deletion, -1 otherwise
            int                             to;                                         //!< The state after a substitution or an insertion, -1 otherwise
            int                             left;                                       //!< For an insertion or a deletion: the link to the left of the link at that time, -1 if it is the first
        };

        /** A link at a node. */
        struct Residue {

            int                             link;                                       //!< The link
            int                             state;                                      //!< Its state at the node
        };

        std::vector<int>                    column;                                     //!< For each link: the column of the alignment of the chain that holds it if it is present at a tip, -1 otherwise (two links have the same column where one takes the place of the other)
        std::vector<int>                    parent;                                     //!< For each node: its ancestor, as in the tree of the alignment
        std::vector<double>                 branch_length;                              //!< For each node: the length of the branch above it
        std::vector< std::vector<Event> >   events;                                     //!< For each node: the events on the branch above it
        std::vector< std::vector<Residue> > sequences;                                  //!< For each node: the links present there, in order

        void                                sequenceAt(size_t node, double time, std::vector<Residue>& s) const;    //!< The links present on the branch above a node at a distance from its upper end
    };


    /**
     * @brief Draws histories of an alignment under the TKF91 model.
     *
     * A history is drawn from its distribution given the alignment, the tree,
     * the insertion and deletion rates and the substitution model, in three
     * steps.
     *
     * 1. The events of the chain of Lunter et al. (2003) (TKF91Chain::drawEvents).
     *    An event is one column of the alignment, or a set of residues that
     *    reaches no tip, with the nodes at which it has a residue. The rate
     *    category and the states at those nodes follow (drawLinkStates).
     *
     * 2. Insertions and deletions. On a branch, every link at the upper end
     *    founds a family: the link and the links inserted, directly or
     *    through other inserted links, to its right. The events say whether
     *    the founder is at the lower end and how many links of its family
     *    are there. Given that, the times of the insertions and deletions are
     *    drawn from the linear birth-death process of the model (drawFamily),
     *    the links that leave nothing at the lower end included.
     *
     * 3. Substitutions. A link that is at both ends of a branch gets a path
     *    between its two states (drawPath). A link that is deleted on the
     *    branch gets a path forward from its state; a link that is inserted
     *    on the branch and is at the lower end gets a path backward from its
     *    state there; a link that is inserted and deleted on the branch
     *    starts from the stationary frequencies.
     *
     * The times in a family (step 2) use beta of Thorne et al. (1991),
     *
     *     beta(x) = (1 - e^{(lambda-mu) x}) / (mu - lambda e^{(lambda-mu) x}),
     *
     * with d beta / dx = (1 - lambda beta)(1 - mu beta). For a link that
     * lives until remaining time y of a branch (y = 0 if it is not deleted)
     * and has m links of its family at the lower end, the first of its
     * children that leaves links there is born at remaining time x with
     * beta(x) distributed as b^{m-1} (b - beta(y)) between beta(y) and beta of
     * the start; the child leaves all m links with probability
     * b / (m b - (m-1) beta(y)), and each smaller number with equal
     * probability. The children that leave nothing are a Poisson process of
     * rate lambda mu beta(x). See the comments in the source file.
     */
    class TKF91StochasticMapper {

    public:

        /** A link on one branch. */
        struct BranchLink {

            int                             parent;                                     //!< The link to whose right it is inserted (a position in the same vector), -1 for the founder
            double                          birth;                                      //!< Time of the insertion, 0 for the founder
            double                          death;                                      //!< Time of the deletion, -1 if the link is at the lower end
        };

                                            TKF91StochasticMapper(void);                                        //!< Constructor

        void                                drawFamily(RandomNumberGenerator& rng, double length, bool founder_survives, size_t m, std::vector<BranchLink>& links, std::vector<int>& survivors) const; //!< Draw the links of one family on a branch
        void                                drawHistory(TKF91Chain& chain, RandomNumberGenerator& rng, TKF91History& h) const; //!< Draw a history of the alignment of the chain
        bool                                drawPath(RandomNumberGenerator& rng, double rate, double length, int from, int to, double probability, int link, double offset, std::vector<TKF91History::Event>& out) const; //!< Draw the substitutions between two states
        int                                 drawPathForward(RandomNumberGenerator& rng, double rate, double length, int from, int link, double offset, std::vector<TKF91History::Event>& out) const; //!< Draw the substitutions that follow a state; returns the last state
        int                                 drawPathBackward(RandomNumberGenerator& rng, double rate, double length, int to, int link, double offset, std::vector<TKF91History::Event>& out) const; //!< Draw the substitutions that lead to a state; returns the first state
        void                                setIndelRates(double l, double m);                                  //!< Set the insertion and deletion rates
        void                                setRateMatrix(size_t n, const std::vector<double>& q, const std::vector<double>& f, const std::vector<double>& r); //!< Set the rates of the substitution process

    private:

        double                              beta(double x) const;                                               //!< beta of a time
        double                              drawDeathOfExtinctFounder(RandomNumberGenerator& rng, double tau) const; //!< When a link that leaves nothing is deleted
        double                              drawDeathOfFounder(RandomNumberGenerator& rng, double tau) const;   //!< The remaining time at which a link that leaves links is deleted
        double                              drawExponential(RandomNumberGenerator& rng, double rate) const;     //!< A waiting time
        int                                 drawState(RandomNumberGenerator& rng, const double* p) const;       //!< A state from probabilities
        void                                extendFamily(RandomNumberGenerator& rng, double length, int founder, bool founder_survives, size_t m, std::vector<BranchLink>& links, std::vector<int>& survivors) const; //!< The links of the family of one link
        double                              timeOfBeta(double b) const;                                         //!< The time that has a beta

        double                              lambda;                                                             //!< The insertion rate
        double                              mu;                                                                 //!< The deletion rate
        size_t                              num_states;                                                         //!< The number of states
        std::vector<double>                 rate_matrix;                                                        //!< The rates by rows, with the diagonal
        std::vector<double>                 frequencies;                                                        //!< The stationary frequencies
        std::vector<double>                 category_rates;                                                     //!< The rate of each rate category
        double                              fastest;                                                            //!< The largest rate of leaving a state
    };

}

#endif
