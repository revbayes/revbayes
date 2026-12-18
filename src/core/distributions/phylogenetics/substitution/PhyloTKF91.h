#ifndef PhyloTKF91_H
#define PhyloTKF91_H

#include <cstddef>
#include <string>
#include <vector>

#include "AbstractPhyloIndelProcess.h"
#include "TKF91Chain.h"

namespace RevBayesCore {

    /**
     * @brief The probability of an alignment on a tree under the TKF91 model.
     *
     * The TKF91 model (Thorne, Kishino and Felsenstein 1991) describes the
     * insertion, deletion and substitution of the residues of a sequence. A
     * sequence is a chain of links. Each link carries one residue, is deleted at
     * rate mu, and has a new link inserted to its right at rate lambda; one
     * immortal link at the left end of the sequence is never deleted. A residue
     * changes according to a time-reversible substitution model, and a new
     * residue is drawn from its stationary frequencies. The length of a sequence
     * has a stationary (geometric) distribution when lambda < mu.
     *
     * The value of the distribution is an alignment: a gap means that the taxon
     * has no residue in the column. A taxon whose row is all missing data ("?"),
     * or that has no row, does not have the sequence at all; it is pruned from
     * the tree for this alignment, and the branches on the two sides of a node
     * left with one descendant are joined. Columns in which no taxon has a
     * residue are ignored. In a taxon that has the sequence, an ambiguous state
     * is a residue that is one of the states of the ambiguity code, and "?" is a
     * residue of unknown state (as "N" is for DNA), not a possible gap; the
     * probability is the sum over the states the residue can have.
     *
     * The probability is that of the column-ordered alignment, computed with the
     * Markov chain of Lunter et al. (2003) (see TKF91Chain). It depends on the
     * tip the tree is rooted at and on the order of the two descendants of each
     * node. Both are fixed here by the names of the taxa: the tree of an
     * alignment is rooted at its taxon whose name comes first in alphabetical
     * order, and of the two descendants of a node the first is the one that has
     * the alphabetically first taxon below it. The root of the RevBayes tree
     * plays no part, so the tree may be rooted or unrooted. Summed over all
     * alignments of the sequences, the probability does not depend on these
     * choices.
     *
     * The length of a branch is the branch length of the tree times the branch
     * rate. Insertions, deletions and substitutions all run on that length. The
     * site rates multiply the rate of substitution only; each column has the rate
     * of one of the categories, with equal probabilities.
     *
     * A variable that is not clamped has an alignment drawn from the model, with
     * a sequence for every taxon of the tree (see redrawValue).
     *
     * The transition probability matrices are not computed by each distribution
     * for itself: the distributions with the same rate matrix node share them
     * (see TKF91MatrixStore).
     *
     * A data set usually has many alignments, and a change of the tree, of the
     * rate matrix or of the insertion or deletion rate changes the probability
     * of every one of them. When RevBayes runs with more than one thread (the
     * option numThreads, see ThreadPool), the first of these distributions that
     * is asked for its probability computes the probabilities of all of them
     * that share its store and have been touched, on the threads of the thread
     * pool, and each of the others gives the number computed for it when it is
     * asked (see computeLnProbability). The numbers are the same as with one
     * thread.
     *
     * The sequences of a clamped variable are data, but their alignment can be
     * changed during an analysis (see TKF91AlignmentProposal). So that a
     * restarted analysis goes on from the alignment it had reached, the
     * alignment of a clamped variable is written to the checkpoint file (see
     * getHiddenStateString).
     *
     * Thorne JL, Kishino H, Felsenstein J. 1991. An evolutionary model for maximum
     * likelihood alignment of DNA sequences. Journal of Molecular Evolution 33:114-124.
     *
     * Lunter GA, Miklos I, Song YS, Hein J. 2003. An efficient algorithm for statistical
     * multiple alignment on arbitrary phylogenetic trees. Journal of Computational
     * Biology 10:869-889.
     */
    class PhyloTKF91 : public AbstractPhyloIndelProcess {

    public:

                                                            PhyloTKF91(const TypedDagNode<Tree>* t, const TypedDagNode<RateGenerator>* q, const TypedDagNode<double>* l, const TypedDagNode<double>* m, AbstractHomologousDiscreteCharacterData* v, AbstractDiscreteTaxonData* r); //!< Constructor

        PhyloTKF91*                                         clone(void) const;                                                              //!< Create an independent clone
        void                                                drawStochasticMap(std::vector<MappedEvent>& rows);                              //!< Draw a history of the alignment, on the branches of the tree

    protected:

        double                                              computeLoaded(void);                                                            //!< The log probability, from what loadModel has put in place
        void                                                drawStates(std::vector<int>& new_states, size_t& new_num_columns);             //!< Draw the states of an alignment from the model
        std::string                                         getModelName(void) const { return "TKF91"; }                                    //!< The name of the model, for messages
        void                                                loadModel(void);                                                                //!< Give the chain what prepareTree and fetchMatrices have put in place
        bool                                                ratesAreAllowed(double lambda, double mu) const;                                //!< Does the model have a distribution of alignments with these rates?

    private:

        void                                                setSubstitutionModel(void);                                                     //!< Give the chain the frequencies and the transition probabilities

        TKF91Chain                                          chain;                                                                          //!< Computes the probability of the alignment and draws an alignment
    };

}

#endif
