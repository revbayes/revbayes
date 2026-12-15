#ifndef PhyloTKF91_H
#define PhyloTKF91_H

#include <cstddef>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "AbstractDiscreteTaxonData.h"
#include "AbstractHomologousDiscreteCharacterData.h"
#include "RbVector.h"
#include "TKF91Chain.h"
#include "TKF91MatrixStore.h"
#include "TKF91Realigner.h"
#include "TypedDagNode.h"
#include "TypedDistribution.h"

namespace RevBayesCore {

    class DagNode;
    class RateGenerator;
    class RateMatrix;
    class TopologyNode;
    class Tree;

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
    class PhyloTKF91 : public TypedDistribution< AbstractHomologousDiscreteCharacterData > {

    public:

        /**
         * One line of a history of the alignment, as drawStochasticMap gives
         * it: a link that is present at the start, or an event on a branch of
         * the tree.
         */
        struct MappedEvent {

            enum Kind { START, INSERTION, DELETION, SUBSTITUTION };

            Kind                                            kind;                                                                           //!< What the line is
            size_t                                          node;                                                                           //!< Index of the node below the branch of the event; for START, of the node at which the history starts
            double                                          time;                                                                           //!< Distance of the event from the upper end of the branch, in units of branch length; -1 for START
            int                                             link;                                                                           //!< The link, numbered from 0 within the history
            int                                             after;                                                                          //!< For START and INSERTION: the link to its left, -1 if it is the first
            int                                             column;                                                                         //!< The column of the link, from 0, in the alignment of the history, in which each link at a tip has its own column; -1 if it is at no tip
            int                                             from;                                                                           //!< The state before a substitution or a deletion, -1 otherwise
            int                                             to;                                                                             //!< The state after a substitution or an insertion, and of a link at the start, -1 otherwise
        };

                                                            PhyloTKF91(const TypedDagNode<Tree>* t, const TypedDagNode<RateGenerator>* q, const TypedDagNode<double>* l, const TypedDagNode<double>* m, AbstractHomologousDiscreteCharacterData* v, AbstractDiscreteTaxonData* r); //!< Constructor: tree, rate matrix, insertion rate, deletion rate, an alignment of the data type without taxa, and a row of it with one character
        virtual                                            ~PhyloTKF91(void);                                                       //!< Destructor

        // public member functions
        PhyloTKF91*                                         clone(void) const;                                                              //!< Create an independent clone
        double                                              computeLnProbability(void);                                                     //!< The log probability of the alignment
        void                                                drawStochasticMap(std::vector<MappedEvent>& rows);                              //!< Draw a history of the alignment, on the branches of the tree
        std::string                                         getHiddenStateString(void) const;                                               //!< The alignment of the clamped sequences, for a checkpoint
        std::vector<std::string>                            getStateLabels(void) const;                                                     //!< The symbol of each state
        bool                                                hasHiddenStateWhenClamped(void) const { return true; }                          //!< The alignment of clamped sequences changes during the analysis
        double                                              proposeAlignment(double extension_probability);                                 //!< Change the alignment of a window of columns; returns the log of the Hastings ratio
        void                                                redrawValue(void);                                                              //!< Draw an alignment from the model
        void                                                setHiddenStateFromString(const std::string& s);                                 //!< Put back the alignment that a checkpoint holds
        void                                                setClockRate(const TypedDagNode<double>* r);                                    //!< Set one rate for all branches
        void                                                setClockRate(const TypedDagNode< RbVector<double> >* r);                        //!< Set a rate for each branch
        void                                                setSiteRates(const TypedDagNode< RbVector<double> >* r);                        //!< Set the rates of the rate categories
        void                                                undoAlignmentProposal(void);                                                    //!< Put back the alignment as it was before the last proposal

    protected:
        void                                                keepSpecialization(const DagNode* affecter);                                    //!< A change was accepted: let go of the matrices from before it
        void                                                restoreSpecialization(const DagNode* restorer);                                 //!< A change was rejected: go back to the matrices from before it
        void                                                swapParameterInternal(const DagNode* old_p, const DagNode* new_p);              //!< Swap a parameter
        void                                                touchSpecialization(const DagNode* toucher, bool touchAll);                     //!< A parameter is about to change: note whether it is the rate matrix

    private:

        /**
         * The store of matrices that the distribution uses. The store knows its
         * users, so a copy of a distribution starts without a store and takes
         * the store of its rate matrix node at its first computation.
         */
        class StoreUse {

        public:
                                                            StoreUse(void) : owner( NULL ) {}                                               //!< No store
                                                            StoreUse(const StoreUse&) : owner( NULL ) {}                                    //!< A copy has no store
                                                           ~StoreUse(void) { release(); }                                                   //!< Leave the store
            StoreUse&                                       operator=(const StoreUse&) { release(); return *this; }                         //!< Leave the store; the store of the other distribution is not taken
            TKF91MatrixStore*                               operator->(void) const { return store.get(); }                                  //!< The store
            bool                                            isSet(void) const { return store != NULL; }                                     //!< Is there a store?
            void                                            release(void);                                                                  //!< Leave the store
            void                                            take(PhyloTKF91* o, const DagNode* rate_matrix_node);                           //!< Become a user of the store of a rate matrix node

        private:
            std::shared_ptr<TKF91MatrixStore>               store;                                                                          //!< The store
            PhyloTKF91*                                     owner;                                                                          //!< The distribution that uses it
        };

        /**
         * What the distribution knows about its next computation. A copy of a
         * distribution starts as one that has to compute.
         */
        struct ComputationState {

                                                            ComputationState(void) : is_needed( true ), is_ready( false ), ln_probability( 0.0 ) {} //!< Nothing is computed
                                                            ComputationState(const ComputationState&) : is_needed( true ), is_ready( false ), ln_probability( 0.0 ) {} //!< A copy has nothing computed
            ComputationState&                               operator=(const ComputationState&) { is_needed = true; is_ready = false; return *this; } //!< Nothing is computed

            bool                                            is_needed;                                                                      //!< Was the distribution touched since its probability was last computed?
            bool                                            is_ready;                                                                       //!< Was the probability computed together with that of another distribution, and not yet asked for?
            double                                          ln_probability;                                                                 //!< That probability
        };

        /** One branch of the RevBayes tree, as part of a branch of the tree of the alignment. */
        struct PathStep {

            size_t                                          node;                                                                           //!< Index of the node below the branch
            bool                                            down;                                                                           //!< Does the branch of the tree of the alignment run from the upper end of this branch to its lower end?
            double                                          length;                                                                         //!< Its length times its branch rate
        };

        /** Where the branches of the tree of the alignment lie on the RevBayes tree. */
        struct TreePaths {

            std::vector< std::vector<PathStep> >            steps;                                                                          //!< For each node of the tree of the alignment, the branches that make up the branch above it, from its upper end
            size_t                                          root_tip;                                                                       //!< Index of the tip at which the tree of the alignment is rooted
        };

        /** A node of the tree of the alignment while it is being built. */
        struct WordNode {

            int                                             left;                                                                   //!< First descendant, -1 for a tip
            int                                             right;                                                                  //!< Second descendant, -1 for a tip
            int                                             row;                                                                            //!< Row of the alignment for a tip, -1 otherwise
            int                                             first_row;                                                                      //!< The smallest row below the node
            double                                          length;                                                                         //!< Length of the branch above the node
        };

        double                                              branchLength(const TopologyNode& node) const;                                   //!< Length of the branch above a node of the RevBayes tree
        void                                                fetchMatrices(void);                                                            //!< Take the matrices of the branches from the store, for loadChain
        void                                                loadChain(void);                                                                //!< Give the chain what prepareTree and fetchMatrices have read; reads no DAG node and does not use the store
        void                                                buildTree(TreePaths* paths = NULL);                                             //!< Make the tree of the alignment from the RevBayes tree
        int                                                 placeInPostOrder(int w, const std::vector<WordNode>& nodes, TKF91Tree& t, std::vector<int>* word_nodes = NULL) const; //!< Number the nodes of the tree of the alignment in post-order
        void                                                prepareChain(void);                                                             //!< Give the chain the tree, the rates, the matrices and the alignment
        bool                                                prepareTree(double& ln_probability);                                            //!< Read the alignment and make its tree; false if the probability is known without the chain
        const RateMatrix*                                   wantedMatrices(std::vector< std::pair<double,double> >& wanted);                //!< Add the branch lengths and rates of the matrices the chain will need; returns the rate matrix
        bool                                                readAlignment(void);                                                            //!< Read the taxa with a sequence and their states from the value
        const RateMatrix&                                   readSubstitutionModel(std::vector<double>& rates);                              //!< Check the rate matrix, bring the store of matrices up to date, and get the rates of the rate categories
        int                                                 reduceSubtree(const TopologyNode& node, const TopologyNode* from, double length, const std::map<std::string,int>& rows, std::vector<WordNode>& nodes, std::vector< std::vector<PathStep> >* paths = NULL) const; //!< The part of the tree of the alignment reached through a node of the RevBayes tree
        void                                                setSubstitutionModel(void);                                                     //!< Give the chain the frequencies and the transition probabilities of the branches
        void                                                writeAlignment(const std::vector< std::vector<char> >& kinds, size_t nc);       //!< Give the value a new arrangement of its residues

        // parameters
        const TypedDagNode<Tree>*                           tau;                                                                    //!< The tree
        const TypedDagNode<RateGenerator>*                  rate_matrix;                                                            //!< The rate matrix of the substitution process
        const TypedDagNode<double>*                         insertion_rate;                                                         //!< The insertion rate (lambda)
        const TypedDagNode<double>*                         deletion_rate;                                                          //!< The deletion rate (mu)
        const TypedDagNode<double>*                         homogeneous_clock_rate;                                                         //!< NULL means a rate of 1
        const TypedDagNode< RbVector<double> >*             heterogeneous_clock_rates;                                              //!< A rate for each branch, or NULL
        const TypedDagNode< RbVector<double> >*             site_rates;                                                                     //!< NULL means one category of rate 1

        // what a new value is made of
        std::shared_ptr<const AbstractHomologousDiscreteCharacterData>  empty_alignment;                                                    //!< An alignment of the data type without taxa
        std::shared_ptr<const AbstractDiscreteTaxonData>    template_row;                                                                   //!< A row of the data type with one character

        // the alignment as the chain reads it
        std::vector<std::string>                            taxon_names;                                                                    //!< The taxa with a sequence, in alphabetical order
        size_t                                              num_columns;                                                            //!< The number of columns that have a residue
        std::vector<int>                                    states;                                                                         //!< By row: -1 for a gap, a state, or the number of states plus the index of a set of states
        std::vector< std::vector<size_t> >                  state_sets;                                                                     //!< The sets of states of the residues whose state is not known exactly
        std::vector<size_t>                                 data_rows;                                                                      //!< The row of the value for each row the chain reads

        TKF91Tree                                           word_tree;                                                              //!< The tree of the taxa with a sequence, rooted at a tip
        TKF91Chain                                          chain;                                                                  //!< Computes the probability of the alignment and draws alignments

        // the transition probability matrices
        StoreUse                                            matrix_store;                                                                   //!< The matrices shared with the distributions that have the same rate matrix node
        ComputationState                                    computation;                                                                    //!< For computing the probabilities of several alignments together
        double                                              read_insertion_rate;                                                            //!< The insertion rate that prepareTree read
        double                                              read_deletion_rate;                                                             //!< The deletion rate that prepareTree read
        size_t                                              num_fetched_categories;                                                         //!< The number of rate categories of the matrices that fetchMatrices took
        std::vector<TKF91MatrixStore::MatrixPointer>        held_matrices;                                                                  //!< The matrices of the last computation
        std::vector<TKF91MatrixStore::MatrixPointer>        stored_matrices;                                                                //!< The matrices from before the changes that are not yet accepted or rejected
        bool                                                has_stored_matrices;                                                            //!< Does stored_matrices hold those matrices?
        std::vector<TKF91MatrixStore::MatrixPointer>        held_mean_matrices;                                                             //!< The matrices of the last alignment proposal
        bool                                                rate_matrix_touched;                                                            //!< Was the rate matrix touched since the last change was accepted or rejected?

        // the proposal of a new alignment
        TKF91Realigner                                      realigner;                                                              //!< Proposes a new alignment for a window of columns
        std::vector< std::vector<char> >                    stored_alignment;                                                               //!< The alignment before the last proposal, by row of the value (see writeAlignment)
        size_t                                              stored_num_columns;                                                     //!< The number of columns before the last proposal
        bool                                                has_stored_alignment;                                                   //!< Is there an alignment to put back?
    };

}

#endif
