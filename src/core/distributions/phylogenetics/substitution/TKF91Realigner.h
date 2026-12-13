#ifndef TKF91Realigner_H
#define TKF91Realigner_H

#include <cstddef>
#include <vector>

#include "TKF91Chain.h"

namespace RevBayesCore {

    class RandomNumberGenerator;

    /**
     * @brief Proposal of a new alignment for a window of a TKF91 alignment.
     *
     * The proposal of Lunter et al. (2005) for a multiple alignment on a tree:
     *
     *  1. A window of adjacent columns is chosen. Its length starts at one
     *     column and is extended by one column with a given probability, as
     *     long as there are columns left; its position is uniform.
     *  2. The gaps are taken out of the window, which leaves each sequence
     *     with its residues of the window.
     *  3. The sequences are aligned again along the tree, from the tips to
     *     the root. At each node the alignments (profiles) of its two
     *     descendants are aligned with a Needleman-Wunsch table, and the
     *     path through the table is drawn at random: at each step the three
     *     moves (a column of the left profile, a column of the right
     *     profile, or one of each in the same column) have probabilities
     *     proportional to basis^score. The tree is rooted at a tip, so the
     *     last step aligns the sequence of the root tip with the profile of
     *     its one descendant.
     *  4. The new columns take the place of the window.
     *
     * A state of the Markov chain is a column-ordered alignment, and each
     * ordering of the columns of the window corresponds to exactly one set
     * of paths. The probability of proposing the old window from the new one
     * is therefore that of the paths that give the old columns, and the
     * Hastings ratio is
     *
     *   P(old paths) / P(new paths) * extension^(new length - old length).
     *
     * The last factor is the ratio of the probabilities of choosing the
     * window; the number of positions and the factor for stopping are the
     * same in both directions.
     *
     * The scores come from the substitution model: the score of a residue x
     * in the left profile against a residue y in the right one is the log of
     * P(x, y) / (pi_x pi_y), with P(x, y) the probability of the two residues
     * at the ends of the two branches, and the score of two columns is the
     * average over the pairs of residues. The scores only shape the proposal:
     * the same scores give the probability of the proposal and of its
     * reverse, so they affect how often a proposal is accepted and not what
     * is sampled. For that reason a residue whose state is not known exactly
     * is simply left out of the average, and with rate variation among sites
     * the transition probabilities averaged over the rate categories are
     * used.
     *
     * Of the scores of the pairs of states only those are computed that the
     * residues of the window ask for, each when it is first needed.
     *
     * This class knows nothing about DAG nodes. To use it, call setTree,
     * setSubstitutionModel (and setTransitionProbabilities for every branch),
     * and then propose.
     *
     * Lunter G, Miklos I, Drummond A, Jensen JL, Hein J. 2005. Bayesian
     * coestimation of phylogeny and sequence alignment. BMC Bioinformatics 6:83.
     */
    class TKF91Realigner {

    public:
                                            TKF91Realigner(void);                                                                   //!< Constructor

        double                              propose(size_t nr, size_t nc, const std::vector<int>& cells, double extension_probability, RandomNumberGenerator& rng,
                                                    std::vector<int>& new_cells, size_t& new_nc);               //!< Propose a new alignment; returns the log of the Hastings ratio
        void                                setSubstitutionModel(size_t ns, const std::vector<double>& f);      //!< Set the number of states and the stationary frequencies
        void                                setTree(const TKF91Tree& t);                                        //!< Set the tree
        void                                setTransitionProbabilities(size_t node, const double* p);           //!< Set the matrix (by rows, from x to) of the branch above a node; the realigner does not copy it

    private:

        /** The alignment of the sequences below a node, for the columns of the window. */
        struct Profile {
            std::vector<size_t>             rows;                                       //!< The rows of the alignment in the profile
            size_t                          num_columns;                                                                            //!< The number of columns of the profile
            std::vector<int>                cells;                                      //!< By row of the profile: -1 for a gap, or the residue

            int                             cell(size_t r, size_t c) const { return cells[r * num_columns + c]; }                   //!< The cell in row r and column c
        };

        void                                chooseScores(size_t left, size_t right);                                                 //!< Choose the two nodes whose branches the scores are for
        Profile                             extract(const std::vector<size_t>& rows, size_t nc, const std::vector<int>& cells, size_t pos, size_t len) const; //!< The profile of a set of rows for the columns of a window
        void                                fillTable(const Profile& left, const Profile& right);                                   //!< Fill the Needleman-Wunsch table for two profiles
        double                              score(size_t x, size_t y) const;                                    //!< The score of a residue x in the left profile against a residue y in the right one
        double                              matchScore(const Profile& left, const Profile& right, size_t i, size_t j) const;        //!< The score of a column of the left profile in the same column as one of the right profile
        void                                moveProbabilities(const Profile& left, const Profile& right, size_t i, size_t j, double& p_left, double& p_right, double& p_both) const; //!< The probabilities of the three moves that lead to an entry of the table
        double                              traceback(const Profile& left, const Profile& right, Profile& merged, RandomNumberGenerator* rng) const; //!< Draw a path through the table, or follow the path of a given profile; returns the log of its probability

        static constexpr double             basis       = 1.5;                          //!< A move through the table has probability proportional to basis^score
        static constexpr double             gap_penalty = -5.0;                         //!< The score of a column of one profile only

        TKF91Tree                           tree;                                                                                   //!< The tree, rooted at a tip, with its nodes in post-order
        size_t                              num_nodes;                                                                              //!< The number of nodes of the tree
        size_t                              num_states;                                                                             //!< The number of states of the substitution model
        std::vector<double>                 frequencies;                                                                            //!< The stationary frequencies
        std::vector<const double*>          transition_probabilities;                   //!< One matrix for each node, kept by the caller
        const double*                       left_probabilities;                         //!< The matrix of the left node of the two nodes at hand, NULL for the root
        const double*                       right_probabilities;                        //!< The matrix of the right node of the two nodes at hand
        mutable std::vector<double>         scores;                                     //!< The log scores of the pairs of states that were asked for, for the two nodes at hand
        mutable std::vector<unsigned int>   score_stamps;                               //!< A score is known when its stamp is the stamp of the two nodes at hand
        unsigned int                        stamp;                                      //!< The stamp of the two nodes at hand
        std::vector<double>                 table;                                      //!< The Needleman-Wunsch table
        size_t                              table_width;                                                                            //!< The number of entries in a row of the table
    };

}

#endif
