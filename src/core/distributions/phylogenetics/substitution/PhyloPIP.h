#ifndef PhyloPIP_H
#define PhyloPIP_H

#include <string>
#include <map>
#include <cstddef>
#include <vector>

#include "AbstractPhyloIndelProcess.h"

namespace RevBayesCore {

    /**
     * @brief The probability of an alignment on a tree under the Poisson Indel Process.
     *
     * The Poisson Indel Process (Bouchard-Cote and Jordan 2013) describes the
     * insertion, deletion and substitution of the residues of a sequence.
     * Insertions arrive on the tree as a Poisson process with rate lambda for
     * each unit of branch length, whatever the length of the sequence, and at
     * the root with weight 1/mu, so that the sequence there has its stationary
     * (Poisson) length, with mean lambda/mu. An inserted residue has a state
     * from the stationary frequencies of the substitution model, changes
     * according to that model, and is deleted at rate mu. Unlike under TKF91
     * (see PhyloTKF91) the insertion rate is a rate for the sequence as a
     * whole, not for each residue, so it need not be less than the deletion
     * rate.
     *
     * Each residue makes one column of the alignment, independently of the
     * others, so the probability of a column-ordered alignment of n columns is
     *
     *     nu^n exp(-nu (1 - p0)) / n!  *  product over the columns of p(c),
     *
     * with nu = lambda (tree length + 1/mu), p(c) the probability that one
     * residue makes the column c and p0 the probability that it makes a column
     * without a residue, which is not seen. The order of the columns does not
     * change the value.
     *
     * p(c) is the sum, over the nodes v that have every residue of the column
     * at or below them, of
     *
     *     iota(v) beta(v) sum_s pi(s) L_v(s)
     *
     * where iota(v) is the probability that the residue was inserted on the
     * branch above v (the length of the branch over tree length + 1/mu; 1/mu
     * over the same at the root), beta(v) the probability that it was still
     * there at v ((1 - exp(-mu b)) / (mu b); 1 at the root), and L_v(s) the
     * probability of the column at and below v when the residue has state s at
     * v. L is computed in one pass up the tree, so the work for an alignment
     * is proportional to its number of columns times the number of nodes, and
     * there is no limit on the number of taxa.
     *
     * The value, the taxa without the sequence, ambiguous states, the branch
     * rates, the site rates, the shared store of matrices, the threads and the
     * checkpoint are those of AbstractPhyloIndelProcess, from which this class takes them.
     * The tree of an alignment is made in the same way, rooted at a tip. The
     * substitution model is time reversible, so the probability does not
     * depend on that tip, nor on the root of the RevBayes tree. The site rates
     * multiply the rate of substitution only, so p0 is as without them.
     *
     * Bouchard-Cote A, Jordan MI. 2013. Evolutionary inference via the Poisson
     * Indel Process. Proceedings of the National Academy of Sciences 110:1160-1166.
     */
    class PhyloPIP : public AbstractPhyloIndelProcess {

    public:

                                                            PhyloPIP(const TypedDagNode<Tree>* t, const TypedDagNode<RateGenerator>* q, const TypedDagNode<double>* l, const TypedDagNode<double>* m, AbstractHomologousDiscreteCharacterData* v, AbstractDiscreteTaxonData* r); //!< Constructor: as that of PhyloTKF91
        virtual                                            ~PhyloPIP(void);                                                                 //!< Destructor

        PhyloPIP*                                           clone(void) const;                                                              //!< Create an independent clone
        void                                                drawStochasticMap(std::vector<MappedEvent>& rows);                              //!< Draw a history of the alignment, on the branches of the tree

    protected:

        double                                              computeLoaded(void);                                                            //!< The log probability of the alignment
        void                                                drawStates(std::vector<int>& new_states, size_t& new_num_columns);              //!< Draw the states of an alignment from the model
        std::string                                         getModelName(void) const { return "PIP"; }                                      //!< The name of the model, for messages
        void                                                loadModel(void);                                                                //!< Nothing to load: computeLoaded reads what prepareTree and fetchMatrices have put in place
        bool                                                ratesAreAllowed(double lambda, double mu) const;                                //!< Both rates must be greater than zero

    private:

        double                                              columnProbability(size_t column, double& ln_scale);                             //!< p(c) for one column, without the factor exp(ln_scale)
        int                                                 readColumn(size_t column);                                                      //!< Find the residues of a column at and below every node
        void                                                setBranchFactors(void);                                                         //!< Compute what depends on the tree and the two rates only
        void                                                upwardPass(size_t k, int num_residues);                                         //!< One pass up the tree for a rate category

        static constexpr double                             small_partial = 1.0E-100;                                                       //!< A partial below this is brought back to one, and its log kept

        // for the branch above each node of the tree of the alignment
        std::vector<double>                                 survival;                                                                       //!< exp(-mu b): a residue at the top of the branch is still there at the node
        std::vector<double>                                 iota_beta;                                                                      //!< iota(v) beta(v)
        std::vector<double>                                 no_residue_below;                                                               //!< The branch and everything below it show no residue, given a residue at the top
        double                                              nu;                                                                             //!< lambda (tree length + 1/mu)
        double                                              empty_column;                                                                   //!< p0

        // scratch, for one column
        std::vector<int>                                    residues_below;                                                                 //!< The number of residues of the column at and below a node
        std::vector<int>                                    tip_state;                                                                      //!< For a tip: -1 for a gap, a state, or the number of states plus the index of a set of states
        std::vector<double>                                 partials;                                                                       //!< L_v(s), by node
        std::vector<double>                                 ln_scales;                                                                      //!< The log of the factor taken out of the partials of a node and of those below it
        std::vector<double>                                 term_value;                                                                     //!< A term of p(c)
        std::vector<double>                                 term_ln_scale;                                                                  //!< The log of the factor taken out of it
        std::vector<int>                                    term_node;                                                                      //!< The node of the term
        std::vector<int>                                    term_category;                                                                  //!< Its rate category

        /**
         * The probabilities of the columns that were computed for one state of
         * everything a column probability depends on other than the column: the
         * tree of the alignment and its taxa, the transition probability
         * matrices, the factors of the branches and the stationary frequencies.
         * A move on the alignment changes a few columns; the others are found here.
         */
        struct ColumnCache {
            bool                                            is_set = false;             //!< Does it hold anything?
            std::vector<int>                                left;                       //!< The tree of the alignment
            std::vector<int>                                right;
            std::vector<int>                                sequence_row;
            std::vector<std::string>                        taxon_names;                //!< The taxa of the rows
            std::vector<TKF91MatrixStore::MatrixPointer>    matrices;                   //!< The matrices; held here, so that a matrix at the same place is the same matrix
            std::vector<double>                             survival;                   //!< The factors of the branches
            std::vector<double>                             iota_beta;
            std::vector<double>                             no_residue_below;
            std::vector<double>                             frequencies;                //!< The stationary frequencies
            std::map< std::vector<int>, double >            ln_probability;             //!< By the states of the rows of a column: ln p(c)
        };
        static constexpr size_t                             most_cached_columns = 4096;                                                     //!< The cache of a state is emptied when it has more columns
        ColumnCache                                         column_cache[2];                                                                //!< For the state as it is, and for the one before (a rejected move goes back to it)
        size_t                                              cache_in_use = 0;                                                               //!< Which of the two was used last

    };

}

#endif
