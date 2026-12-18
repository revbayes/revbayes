#ifndef TKF91Chain_H
#define TKF91Chain_H

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace RevBayesCore {

    class RandomNumberGenerator;

    /**
     * @brief The tree of one alignment for the TKF91 model, rooted at a tip.
     *
     * The nodes are held in post-order, so the descendants of a node come before
     * it and the root is the last node. The root is a tip: it has a row in the
     * alignment and one descendant, held as the left one. Every other tip has no
     * descendants and every interior node has two. With n tips the tree has
     * 2n-2 nodes.
     *
     * Why copy the tree in the first place? We would need to process the RevBayes
     * tree in three ways:
     *
     * 1. The algorithm we use roots the tree on a tip, so the RB tree would have
     *    to be rerooted.
     * 2. A sequence that is missing, or contains all missing data, is pruned from
     *    the tree, so the likelihood is only computed for the remaining taxa. This
     *    was a choice made early on. Strictly speaking, a sequence can disappear
     *    and reappear under the TKF91 model, so one does not need to prune away a
     *    taxon with no sequence. However, the idea is that it may be that the biologist
     *    simply didn't sample that taxon or, for linguistic data, the cognate is missing
     *    for some other reason. This decision can be reversed.
     * 3. We need a consistent postorder numbering of the nodes, and converting the
     *    tree to this format was an easy way to do this. The indices of the RB tree
     *    do not have a numbering consistent with the way this algorithm is designed.
     *
     * We could use the RB way of representing trees, but we would end up making a copy
     * of that tree anyway.
     */
    struct TKF91Tree {

        std::vector<int>                    left;                                       //!< Position of the first descendant, -1 when absent
        std::vector<int>                    right;                                      //!< Position of the second descendant, -1 when absent
        std::vector<int>                    parent;                                     //!< Position of the ancestor, -1 for the root
        std::vector<int>                    sequence_row;                               //!< Row of the alignment for a tip (the root included), -1 otherwise
        std::vector<double>                 branch_length;                              //!< Length of the branch above the node (not used for the root)

        size_t                              size(void) const { return parent.size(); }  //!< The number of nodes
    };


    /**
     * @brief The Markov chain of Lunter et al. (2003), Appendix C, for one alignment.
     *
     * The chain gives the probability of an alignment under the TKF91 model of
     * insertion, deletion and substitution, for a tree, a pair of insertion and
     * deletion rates, and a time-reversible substitution model.
     *
     * A state of the chain is the set of nodes at which a link may still be born,
     * held as a bitmask over the post-order positions of the nodes. An event is
     * the birth of one link at a node r together with the set of nodes below r at
     * which the link is present. An event either emits one column of the
     * alignment or is silent (the link reaches no tip). The probability of the
     * alignment is the sum over the paths of the chain that emit its columns in
     * their order.
     *
     * The alignment is column-ordered: two alignments that differ only in the
     * order of their columns are different alignments, and each has its own
     * probability. That probability depends on the tip the tree is rooted at and
     * on the order of the two descendants of each node, so both must be fixed by
     * a rule that does not depend on how the tree was built (see PhyloTKF91).
     *
     * With several rate categories for the substitution process, a column has the
     * rate of one category, each category with the same probability. The rate
     * applies to the substitutions of the column on every branch. It does not
     * change the insertion and deletion factors, so it does not change which
     * events there are, only the weight of an event: the weight is the average,
     * over the categories, of the weight computed with the transition
     * probabilities of the category.
     *
     * A residue whose state is not known exactly (an ambiguity code) is a residue
     * all the same: it is given as a set of states, and the probability is the
     * sum over the states of the set.
     *
     * To use the chain, call setTree, setIndelRates, setSubstitutionModel (and
     * setTransitionProbabilities for every branch and rate category) and
     * setAlignment, in that order, and then computeLnProbability. drawAlignment draws an alignment from the chain;
     * it needs the same calls except setAlignment.
     *
     * Thorne JL, Kishino H, Felsenstein J. 1991. An evolutionary model for maximum
     * likelihood alignment of DNA sequences. Journal of Molecular Evolution 33:114-124.
     *
     * Lunter GA, Miklos I, Song YS, Hein J. 2003. An efficient algorithm for statistical
     * multiple alignment on arbitrary phylogenetic trees. Journal of Computational
     * Biology 10:869-889.
     */
    class TKF91Chain {

    public:

        /** One event of the chain: the birth of a link and the nodes at which it is present. */
        struct Event {

            std::uint64_t                   alive_mask;                                 //!< Nodes at which the link is present
            std::uint64_t                   clear_mask;                                 //!< Nodes at which no link may be born after the event
            double                          weight;                                     //!< Probability of the event
            int                             birth_node;                                 //!< The node at which the link is born
            int                             column;                                     //!< Column of the alignment, or -1 for a silent event
        };

        /** One way of reaching a state: the state before, the event, and the probability of the two together. */
        struct Step {

            std::uint64_t                   state;                                      //!< The state before the event
            size_t                          event;                                      //!< The position of the event in its table
            double                          weight;                                     //!< Probability of the state before times that of the event
        };

        typedef std::unordered_map<std::uint64_t,double> StateMap;                                                                  //!< The probability of each state; a state is the set of nodes at which a link may still be born

        /** A vector made by peel: where it is, and what it was made for. */
        struct Partial {

            std::uint64_t                   alive_mask;                                 //!< The nodes of the subtree at which the link is present
            size_t                          category;                                   //!< The rate category
            size_t                          position;                                   //!< The position of the vector in partial_work
        };

                                            TKF91Chain(void);                                                                       //!< Constructor

        double                              computeLnProbability(void);                                         //!< The log probability of the alignment
        void                                drawAlignment(RandomNumberGenerator& rng, std::vector<int>& s, size_t& nc) const; //!< Draw an alignment from the chain
        void                                drawEvents(RandomNumberGenerator& rng, std::vector<Event>& drawn);  //!< Draw the events of the alignment, in the order of the chain
        void                                drawLinkStates(const Event& e, RandomNumberGenerator& rng, size_t& category, std::vector<int>& node_states); //!< Draw the rate category of an event and the state of its link at each node
        double                              getHomologousProbability(size_t node) const { return homologous_probability[node]; }         //!< H of the branch above a node
        double                              getNonHomologousProbability(size_t node) const { return non_homologous_probability[node]; }  //!< N of the branch above a node
        const double*                       getTransitionProbabilities(size_t node, size_t category) const { return transition_probabilities[node * num_categories + category]; } //!< The matrix of the branch above a node
        const TKF91Tree&                    getTree(void) const { return tree; }                                //!< The tree
        const std::vector<double>&          getFrequencies(void) const { return frequencies; }                  //!< The stationary frequencies
        size_t                              getNumberOfCategories(void) const { return num_categories; }        //!< The number of rate categories
        size_t                              getNumberOfNodes(void) const { return num_nodes; }                  //!< The number of nodes of the tree
        size_t                              getNumberOfStates(void) const { return num_states; }                //!< The number of states
        void                                setAlignment(size_t nr, size_t nc, const std::vector<int>& s, const std::vector< std::vector<size_t> >& sets = std::vector< std::vector<size_t> >()); //!< Set the alignment, by row
        void                                setIndelRates(double lambda, double mu);                            //!< Set the insertion and deletion rates
        void                                setSubstitutionModel(size_t ns, size_t nc, const std::vector<double>& f); //!< Set the sizes and the stationary frequencies
        void                                setTree(const TKF91Tree& t);                                        //!< Set the tree
        void                                setTransitionProbabilities(size_t node, size_t category, const double* p); //!< Set the matrix (by rows, from x to) of the branch above a node; the chain does not copy it

        static const size_t                 max_nodes = 64;                                                     //!< A state is a bitmask over the nodes

    private:

        void                                applyEvents(const std::vector<Event>& events, const StateMap& in, StateMap& out) const; //!< Move the probability of every state along every event that can happen in it
        void                                buildColumns(void);                                                                     //!< Turn the alignment into one bitmask per column
        void                                checkTransitionProbabilities(void) const;                           //!< Throw unless every branch has a matrix for every rate category
        double                              buildEventTable(std::uint64_t emit_mask, size_t column, std::vector<Event>& out);       //!< The events that emit a column; returns the log of the factor that was taken out of their weights
        void                                drawBirths(size_t u, size_t nr, RandomNumberGenerator& rng, std::vector<int>& columns) const; //!< Draw the links born at a node after a link that is present there
        double                              findPrecedingEvents(const std::vector<Event>& events, const StateMap& from, std::uint64_t state, std::vector<Step>& steps) const; //!< The ways of reaching a state by one event, and the sum of their weights
        int                                 drawState(const double* p, RandomNumberGenerator& rng) const;                           //!< Draw a state from the probabilities p
        void                                enumerateAlivePatterns(int r, std::uint64_t emit_mask, std::vector<std::uint64_t>& out) const; //!< The sets of nodes at which a link born at r can be present
        double                              patternWeight(int r, std::uint64_t alive_mask, size_t column, double& ln_scale);        //!< The weight of the event of a link born at r, without the factor exp(ln_scale)
        size_t                              peel(int node, std::uint64_t alive_mask, size_t column, size_t category);               //!< The probability of what lies below a node, given the state of the link at the node; returns its position in the work space
        void                                silentClosure(StateMap& a);                                                             //!< Add to every state the probability of reaching it by any number of silent events

        static const size_t                 silent_column = static_cast<size_t>(-1);                            //!< Column index of a silent event
        static const size_t                 max_closure_iterations = 1000;                                      //!< Limit on the length of a series over silent events

        // the tree
        TKF91Tree                           tree;                                                                                   //!< The tree, rooted at a tip, with its nodes in post-order
        size_t                              num_nodes;                                                                              //!< The number of nodes of the tree
        std::vector<char>                   is_leaf;                                    //!< 1 for a node with no descendants
        std::vector<size_t>                 subtree_size;                                                                           //!< The number of nodes of the subtree of a node
        std::vector<std::uint64_t>          subtree;                                    //!< Bitmask of the nodes of the subtree of a node
        std::vector<std::uint64_t>          disjoint_lower;                             //!< Nodes that are not in line with a node and come before it

        // insertion and deletion
        double                              immortal_probability;                       //!< The product of 1 - B over all nodes, the root included
        std::vector<double>                 birth_probability;                          //!< B
        std::vector<double>                 extinction_probability;                     //!< E
        std::vector<double>                 homologous_probability;                     //!< H
        std::vector<double>                 non_homologous_probability;                 //!< N

        // substitution
        size_t                              num_states;                                                                             //!< The number of states of the substitution model
        size_t                              num_categories;                                                                         //!< The number of rate categories
        std::vector<double>                 frequencies;                                                                            //!< The stationary frequencies
        std::vector<const double*>          transition_probabilities;                   //!< One matrix for each node and category, kept by the caller

        // the alignment
        size_t                              num_rows;                                                                               //!< The number of sequences
        size_t                              num_columns;                                                                            //!< The number of columns of the alignment
        std::vector<int>                    states;                                                             //!< By row: -1 for a gap, a state, or the number of states plus the index of a set of states
        std::vector< std::vector<size_t> >  state_sets;                                                         //!< The sets of states of the residues whose state is not known exactly
        std::vector<std::uint64_t>          column_emit;                                //!< Tips with a residue in a column, as a bitmask
        std::vector<Event>                  silent_events;                                                                          //!< The events that emit no column

        // work space, kept between calls
        std::vector<double>                 partial_work;                                                                           //!< The vectors made by peel for the column at hand
        std::vector<double>                 scale_work;                                                                             //!< Work space of buildEventTable: the log of the factor of each event
        std::vector<double>                 partial_ln_scale;                                                                       //!< For each vector of partial_work: the log of the factor that was taken out of it, so that it does not underflow
        static constexpr double             small_partial = 1.0E-100;                                                               //!< A vector whose largest entry is below this is rescaled
        std::vector< std::vector<Partial> > partial_index;                                                                          //!< For each node, the vectors that are in partial_work
        std::vector<std::uint64_t>          pattern_work;                                                                           //!< The sets of nodes found by enumerateAlivePatterns
        std::vector<Event>                  column_events;                                                                          //!< The events of the column at hand
        StateMap                            alpha_current;                                                                          //!< The probability of each state before a column
        StateMap                            alpha_next;                                                                             //!< The probability of each state after a column
        StateMap                            closure_current;                                                                        //!< The terms of the series over silent events
        StateMap                            closure_next;                                                                           //!< The next terms of the series over silent events
    };

}

#endif
