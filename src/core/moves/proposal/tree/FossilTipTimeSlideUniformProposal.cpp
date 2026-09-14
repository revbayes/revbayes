#include "TimeInterval.h"
#include "DagNodeTypeUtilities.h"
#include <cmath>
#include <iostream>
#include <cstddef>
#include <vector>

#include "DistributionUniform.h"
#include "FossilTipTimeSlideUniformProposal.h"
#include "RandomNumberFactory.h"
#include "RandomNumberGenerator.h"
#include "RbException.h"
#include "RbMathHelper.h"
#include "TypedDagNode.h"
#include "Proposal.h"
#include "StochasticNode.h"
#include "TopologyNode.h"
#include "Tree.h"

namespace RevBayesCore { class DagNode; }

using namespace RevBayesCore;

/**
 * Constructor
 *
 * Here we simply allocate and initialize the Proposal object.
 */
FossilTipTimeSlideUniformProposal::FossilTipTimeSlideUniformProposal( StochasticNode<Tree> *n, TypedDagNode<double> *o, TypedDagNode<double> *ma, TypedDagNode<double> *mi, const std::string& t, double l, double r ) : Proposal(r),
    tree( n ),
    origin( o ),
    max( ma ),
    min( mi ),
    tip_taxon( t ),
    lambda( l )
{
    // Explicit bounds define one proposal interval; do not combine a supplied endpoint with
    // an implicit endpoint from the taxon. Validate before registering any DAG nodes.
    if ((min == nullptr) != (max == nullptr))
        throw RbException() << "mv" << getProposalName() << ": min and max must be supplied together.";

    // tell the base class to add the node
    addNode( tree );
    addNode( origin );
    addNode( max );
    addNode( min );
    
    if ( tip_taxon == "" )
    {
        use_index = false;
    }
    else
    {
        use_index = true;
    }
    
}


/**
 * The cleanProposal function may be called to clean up memory allocations after AbstractMove
 * decides whether to accept, reject, etc. the proposed value.
 *
 */
void FossilTipTimeSlideUniformProposal::cleanProposal( void )
{
    // do nothing
}

/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the proposal.
 */
FossilTipTimeSlideUniformProposal* FossilTipTimeSlideUniformProposal::clone( void ) const
{
    
    return new FossilTipTimeSlideUniformProposal( *this );
}


/**
 * Get Proposals' name of object
 *
 * \return The Proposals' name.
 */
const std::string& FossilTipTimeSlideUniformProposal::getProposalName( void ) const
{
    static std::string name = "FossilTipTimeSlideUniform";
    
    return name;
}


double FossilTipTimeSlideUniformProposal::getProposalTuningParameter( void ) const
{
    // get the scaling parameter for the proposal
    return lambda;
}


/**
 * Perform the proposal.
 *
 * A Uniform-simplex proposal randomly changes some values of a simplex, although the other values
 * change too because of the renormalization.
 * First, some random indices are drawn. Then, the proposal draws a new somplex
 *   u ~ Uniform(val[index] * alpha)
 * where alpha is the tuning parameter.The new value is set to u.
 * The simplex is then renormalized.
 *
 * \return The hastings ratio.
 */
double FossilTipTimeSlideUniformProposal::doProposal( void )
{
    
    // Get random number generator
    RandomNumberGenerator* rng     = GLOBAL_RNG;
    
    Tree& tau = tree->getValue();
    
    // We shouldn't have to do this -- it should be enough to, say, invalidate the node_index in the constructor, check that
    // use_index is true AND node_index is invalidated in the prepareProposal() function, and then let that function compute
    // the node_index if (and only if) both conditions are met. However, this is not enough to prevent mismatches between the
    // node_index and tree->getValue().getTipIndex( tip_taxon ) later on. Recomputing the former every time we perform the
    // proposal is the only reliable way to get rid of this problem, so we just do that and eat the extra computational cost.
    if ( use_index )
    {
        // Always recompute node_index
        node_index = tree->getValue().getTipIndex( tip_taxon );
    }
    else
    {
        std::vector<size_t> tips;
        for (size_t i = 0; i < tau.getNumberOfTips(); ++i)
        {
            TopologyNode* node = &tau.getNode(i);
            if ( node->isFossil() )
            {
                tips.push_back(i);
            }

        }

        if ( tips.empty() )
        {
            failed = true;
            return 0;
        }

        // pick a random fossil node
        double u = rng->uniform01();
        node_index = tips[ size_t( std::floor(tips.size() * u) ) ];
    }
    
    TopologyNode& node = tau.getNode(node_index);

    // An absent constraint is not a fixed age. Require an attached interval even when the move
    // supplies bounds, so a missing constraint cannot silently disable an age-changing move.
    if (not node.getTaxon().getAgeRange())
        throw RbException() << "mv" << getProposalName() << ": taxon '" << node.getName()
                            << "' has no attached age interval; this move requires one.";


    TopologyNode& parent = node.getParent();

    // we need to work with the times
    double parent_age   = parent.getAge();
    double my_age       = node.getAge();    
    double min_age;
    double max_age;
    
    // Explicit bounds are supplied as a pair; otherwise use the required attached interval.
    if (min != nullptr)
    {
        min_age = min->getValue();
        max_age = max->getValue();
    }
    else
    {
        const auto& interval = *node.getTaxon().getAgeRange();
        min_age = interval.getMin();
        max_age = interval.getMax();
    }

    if ( node.isSampledAncestorTip() == true )
    {
        TopologyNode *sibling = &parent.getChild( 0 );
        if ( sibling == &node )
        {
            sibling = &parent.getChild( 1 );
        }

        double sib_age = sibling->getAge();
        min_age = fmax(min_age, sib_age);

        if ( parent.isRoot() )
        {
            if (origin == NULL)
            {
                throw RbException("Attempting to move root sampled ancestor, but no origin time provided.");
            }
            
            double origin_age = origin->getValue();
            
            // set the max age either to the boundary or the parent max age
            max_age = fmin(max_age, origin_age);
        }
        else
        {
            TopologyNode& grandParent = parent.getParent();

            double grandparent_age = grandParent.getAge();
            
            // set the max age either to the boundary or the parent max age
            max_age = fmin(max_age, grandparent_age);
        }
    } else {
        max_age = fmin(max_age, parent_age);
    }
    
    // Abort the move if we don't have a valid interval
    if (not (min_age < max_age))
        throw RbException(RbException::SKIP_PROPOSAL);

    // now we store all necessary values
    stored_age = my_age;
    
    double size = max_age - min_age;
    assert(size >= 0); // sanity check
    double two_size = size + size;
    
    double u      = rng->uniform01();
    double delta  = ( lambda * ( u - 0.5 ) );
    
    // Slide the current age by delta, then bounce back into [min_age, max_age].
    // If |delta| is larger than twice the window, first wrap delta into that range.
    // Helper::fma makes delta - n*two_size a single rounding so platforms do not
    // disagree on the wrap. reflectIntoInterval then does the bounce; if rounding
    // leaves the age still outside the window, it uses min_age or max_age rather
    // than bouncing one more time.
    if ( fabs(delta) > two_size )
    {
        double n = std::floor(delta / two_size);
        delta = RbMath::Helper::fma(-n, two_size, delta);
        
        if ( delta < 0.0 )
        {
            delta += two_size;
        }
        else if ( delta >= two_size )
        {
            delta -= two_size;
        }
    }
    
    double new_age = RbMath::Helper::reflectIntoInterval(my_age + delta, min_age, max_age);
    
    // set the age
    node.setAge( new_age );
    
    
    // this is a symmetric proposal so the hasting ratio is 0.0
    return 0.0;
}


/**
 *
 */
void FossilTipTimeSlideUniformProposal::prepareProposal( void )
{
    
}


/**
 * Print the summary of the Proposal.
 *
 * The summary just contains the current value of the tuning parameter.
 * It is printed to the stream that it passed in.
 *
 * \param[in]     o     The stream to which we print the summary.
 */
void FossilTipTimeSlideUniformProposal::printParameterSummary(std::ostream &o, bool name_only) const
{
    
    o << "delta = ";
    if (name_only == false)
    {
        o << lambda;
    }
}


/**
 * Reject the Proposal.
 *
 * Since the Proposal stores the previous value and it is the only place
 * where complex undo operations are known/implement, we need to revert
 * the value of the variable/DAG-node to its original value.
 */
void FossilTipTimeSlideUniformProposal::undoProposal( void )
{
    
    // undo the proposal
    Tree& tau = tree->getValue();
    TopologyNode* node = &tau.getNode(node_index);
    node->setAge( stored_age );
}


/**
 * Swap the current variable for a new one.
 *
 * \param[in]     oldN     The old variable that needs to be replaced.
 * \param[in]     newN     The new RevVariable.
 */
void FossilTipTimeSlideUniformProposal::swapNodeInternal(DagNode *oldN, DagNode *newN)
{
    
    if (oldN == tree)
    {
        replaceNodeReference(tree, newN) ;
        if ( tip_taxon != "" )
        {
            node_index = tree->getValue().getTipIndex( tip_taxon );
        }
    }
    else if (oldN == origin)
    {
        replaceNodeReference(origin, newN) ;
    }
    else if (oldN == max)
    {
        replaceNodeReference(max, newN) ;
    }
    else if (oldN == min)
    {
        replaceNodeReference(min, newN) ;
    }
    
}


void FossilTipTimeSlideUniformProposal::setProposalTuningParameter(double tp)
{
    lambda = tp;
}


/**
 * Tune the Proposal to accept at the desired acceptance ratio.
 *
 * The acceptance ratio for this Proposal should be around 0.44.
 * If it is too large, then we increase the proposal size,
 * and if it is too small, then we decrease the proposal size.
 */
void FossilTipTimeSlideUniformProposal::tune( double rate )
{
    
    double p = this->targetAcceptanceRate;
    if ( rate > p )
    {
        lambda *= (1.0 + ((rate - p)/(1.0 - p)));
    }
    else
    {
        lambda /= (2.0 - rate/p);
    }
    
    lambda = fmin(10000, lambda);
    
}
