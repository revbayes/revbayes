#include "TKF91AlignmentProposal.h"

#include <ostream>

#include "AbstractHomologousDiscreteCharacterData.h"
#include "DagNodeTypeUtilities.h"
#include "AbstractPhyloIndelProcess.h"
#include "RbException.h"
#include "StochasticNode.h"

using namespace RevBayesCore;


/**
 * Constructor.
 *
 * @param n     The alignment: a variable with a TKF91 distribution.
 * @param e     The probability of adding a column to the window.
 * @param p     The acceptance rate that tuning aims for.
 */
TKF91AlignmentProposal::TKF91AlignmentProposal(StochasticNode<AbstractHomologousDiscreteCharacterData>* n, double e, double p) : Proposal(p),
    variable( n ),
    extension_probability( e )
{

    if ( dynamic_cast<AbstractPhyloIndelProcess*>( &variable->getDistribution() ) == NULL )
    {
        throw RbException("The alignment move works on a variable with the distribution dnPhyloTKF91 or dnPhyloPIP only.");
    }
    if ( !(extension_probability > 0.0) || extension_probability > 1.0 )
    {
        throw RbException("The probability of adding a column to the window of the alignment move must be larger than 0 and at most 1.");
    }

    addNode( variable );
}


/**
 * Nothing to clean up after an accepted proposal: the new alignment is the value.
 */
void TKF91AlignmentProposal::cleanProposal(void)
{
    // nothing to clean up: the distribution holds the previous alignment
}


/**
 * Create an independent clone of the proposal.
 */
TKF91AlignmentProposal* TKF91AlignmentProposal::clone(void) const
{

    return new TKF91AlignmentProposal( *this );
}


/**
 * Perform the proposal: the distribution changes the alignment of a window
 * of columns of its value.
 *
 * @return The log of the Hastings ratio.
 */
double TKF91AlignmentProposal::doProposal(void)
{

    AbstractPhyloIndelProcess& dist = dynamic_cast<AbstractPhyloIndelProcess&>( variable->getDistribution() );

    return dist.proposeAlignment(extension_probability);
}


/**
 * The name of the proposal, as shown in the summary of the moves.
 */
const std::string& TKF91AlignmentProposal::getProposalName(void) const
{
    static std::string name = "TKF91Alignment";

    return name;
}


/**
 * The tuning parameter: the probability of adding a column to the window.
 */
double TKF91AlignmentProposal::getProposalTuningParameter(void) const
{

    return extension_probability;
}


/**
 * Nothing to prepare before a proposal.
 */
void TKF91AlignmentProposal::prepareProposal(void)
{

}


/**
 * Print the tuning parameter for the summary of the moves.
 */
void TKF91AlignmentProposal::printParameterSummary(std::ostream &o, bool name_only) const
{

    o << "extension = ";
    if ( name_only == false )
    {
        o << extension_probability;
    }
}


/**
 * Set the tuning parameter: the probability of adding a column to the window.
 */
void TKF91AlignmentProposal::setProposalTuningParameter(double tp)
{

    extension_probability = tp;
}


/**
 * Replace the alignment variable with another node.
 */
void TKF91AlignmentProposal::swapNodeInternal(DagNode *oldN, DagNode *newN)
{

    if ( oldN == variable )
    {
        replaceNodeReference(variable, newN);
    }
}


/**
 * Tune the proposal. With a larger probability of adding a column the
 * windows are longer and the proposals are accepted less often. The
 * probability stays between 0.0001 and 0.9999.
 *
 * @param rate  The acceptance rate so far.
 */
void TKF91AlignmentProposal::tune(double rate)
{

    const double p = this->targetAcceptanceRate;
    if ( rate > p )
    {
        extension_probability *= (1.0 + ((rate - p) / (1.0 - p)));
    }
    else
    {
        extension_probability /= (2.0 - rate / p);
    }

    if ( extension_probability < 0.0001 )
    {
        extension_probability = 0.0001;
    }
    else if ( extension_probability > 0.9999 )
    {
        extension_probability = 0.9999;
    }
}


/**
 * Reject the proposal: the distribution puts the previous alignment back.
 */
void TKF91AlignmentProposal::undoProposal(void)
{

    AbstractPhyloIndelProcess& dist = dynamic_cast<AbstractPhyloIndelProcess&>( variable->getDistribution() );

    dist.undoAlignmentProposal();
}
