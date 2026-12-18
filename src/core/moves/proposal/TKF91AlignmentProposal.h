#ifndef TKF91AlignmentProposal_H
#define TKF91AlignmentProposal_H

#include <iosfwd>
#include <string>

#include "Proposal.h"

namespace RevBayesCore {

    class AbstractHomologousDiscreteCharacterData;
    class DagNode;
    template <class valueType> class StochasticNode;

    /**
     * @brief Proposal of a new alignment for a variable with a TKF91 distribution.
     *
     * Under the TKF91 model the alignment is not an observation: the sequences
     * are, and the alignment is a random variable of the model. The variable is
     * clamped to an alignment of the sequences, and this proposal changes the
     * alignment and leaves the sequences as they are. It takes a window of
     * adjacent columns, takes the gaps out, and aligns the residues of the
     * window again along the tree (see TKF91Realigner and AbstractPhyloIndelProcess).
     *
     * The tuning parameter is the probability of adding one more column to the
     * window: the window has one column, and each further column is added with
     * this probability as long as there are columns left.
     *
     * Lunter G, Miklos I, Drummond A, Jensen JL, Hein J. 2005. Bayesian
     * coestimation of phylogeny and sequence alignment. BMC Bioinformatics 6:83.
     */
    class TKF91AlignmentProposal : public Proposal {

    public:
                                                                    TKF91AlignmentProposal(StochasticNode<AbstractHomologousDiscreteCharacterData>* n, double e, double p=0.44); //!< Constructor: the alignment variable and the probability of adding a column to the window

        // Basic utility functions
        bool                                                        allowClamped(void) const override { return true; }             //!< The alignment is the value of a clamped variable
        void                                                        cleanProposal(void) override;                                   //!< Clean up after the proposal
        TKF91AlignmentProposal*                                     clone(void) const override;                                     //!< Clone object
        double                                                      doProposal(void) override;                                      //!< Perform proposal
        const std::string&                                          getProposalName(void) const override;                           //!< Get the name of the proposal for summary printing
        double                                                      getProposalTuningParameter(void) const override;                //!< Get the probability of adding a column to the window
        void                                                        prepareProposal(void) override;                                 //!< Prepare the proposal
        void                                                        printParameterSummary(std::ostream &o, bool name_only) const override; //!< Print the parameter summary
        void                                                        setProposalTuningParameter(double tp) override;                 //!< Set the probability of adding a column to the window
        void                                                        tune(double r) override;                                        //!< Tune the proposal to achieve a better acceptance/rejection ratio
        void                                                        undoProposal(void) override;                                    //!< Reject the proposal

    protected:

        void                                                        swapNodeInternal(DagNode *oldN, DagNode *newN) override;        //!< Swap the DAG nodes the proposal is working on

    private:

        StochasticNode<AbstractHomologousDiscreteCharacterData>*    variable;                                                       //!< The alignment
        double                                                      extension_probability;                                          //!< The probability of adding a column to the window
    };

}

#endif
