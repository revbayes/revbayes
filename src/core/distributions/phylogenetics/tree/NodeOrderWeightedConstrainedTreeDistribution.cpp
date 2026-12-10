#include <cstddef>
#include <iosfwd>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "RelativeNodeAgeWeightedConstraints.h"
#include "NodeOrderWeightedConstrainedTreeDistribution.h"
#include "TreeUtilities.h"
#include "Cloneable.h"
#include "Tree.h"
#include "TypedDagNode.h"
#include "TypedDistribution.h"

namespace RevBayesCore { class DagNode; }
namespace RevBayesCore { template <class variableType> class StochasticNode; }

using namespace RevBayesCore;


/**
 * Constructor.
 *
 * The constructor connects the parameters of the birth-death process (DAG structure)
 * and initializes the probability density by computing the combinatorial constant of the tree structure.
 *
 * \param[in]    o         Origin or time of the process.
 * \param[in]    cdt       The condition of the process (time/survival/nTaxa)
 * \param[in]    nTaxa     Number of taxa (used for initialization during simulation).
 * \param[in]    tn        Taxon names used during initialization.
 * \param[in]    c         Clade constraints.
 */
NodeOrderWeightedConstrainedTreeDistribution::NodeOrderWeightedConstrainedTreeDistribution(TypedDistribution<Tree> *base_dist, const RelativeNodeAgeWeightedConstraints &c, const TypedDagNode<double> &betaValue) : TypedDistribution<Tree>( NULL ),
    base_distribution( base_dist ),
    constraints( c ),
    constrainedNodes(),
    nodeAges(),
    beta( betaValue.getValue() )
{
    // add the parameters to our set (in the base class)
    // in that way other class can easily access the set of our parameters
    // this will also ensure that the parameters are not getting deleted before we do

    // add the parameters of the distribution
    const std::vector<const DagNode*>& pars = base_distribution->getParameters();
    for (std::vector<const DagNode*>::const_iterator it = pars.begin(); it != pars.end(); ++it)
    {
        this->addParameter( *it );
    }

    // hold the base distribution's tree; later replacements made through the base
    // show up when this class next uses 'value'
    useValueOf( *base_distribution );

    updateSetOfConstrainedNodes();
}


NodeOrderWeightedConstrainedTreeDistribution::NodeOrderWeightedConstrainedTreeDistribution(const NodeOrderWeightedConstrainedTreeDistribution &d) : TypedDistribution<Tree>( d ),
    base_distribution( d.base_distribution->clone() ),
    constraints( d.constraints ),
    constrainedNodes( d.constrainedNodes ),
    nodeAges( d.nodeAges ),
    beta( d.beta )
{
    // the copy constructor of the TypedDistribution creates a new copy of the value
    // however, here we want to hold exactly the same value as the base distribution
    // the cloned base may already be listening to its own copy, so we give ours up
    useValueOf( *base_distribution );
    
    // add the parameters of the base distribution
    const std::vector<const DagNode*>& pars = base_distribution->getParameters();
    for (std::vector<const DagNode*>::const_iterator it = pars.begin(); it != pars.end(); ++it)
    {
        this->addParameter( *it );
    }

}



NodeOrderWeightedConstrainedTreeDistribution::~NodeOrderWeightedConstrainedTreeDistribution()
{

    delete base_distribution;
    // The shared tree is freed when the last distribution holding it is destroyed.

}


NodeOrderWeightedConstrainedTreeDistribution* NodeOrderWeightedConstrainedTreeDistribution::clone( void ) const
{

    return new NodeOrderWeightedConstrainedTreeDistribution( *this );
}


/**
 * Compute the log-transformed probability of the current value under the current parameter values.
 *
 */
double NodeOrderWeightedConstrainedTreeDistribution::computeLnProbability( void )
{

    // since we and the base distribution own the same value,
    // we do not need to set the value of the base distribution
    double lnProb = base_distribution->computeLnProbability() + computeConstraintScore();

    return lnProb;
}


/**
 * We check here if all the constraints are satisfied.
 * These are hard constraints, that is, the clades must be monophyletic.
 *
 * \return     True if the constraints are matched, false otherwise.
 */
double NodeOrderWeightedConstrainedTreeDistribution::computeConstraintScore( void )
{

    updateMapOfNodeAges();

    std::vector < std::pair < std::pair < std::pair<std::string, std::string>, std::pair<std::string, std::string> >, double > > constra = constraints.getConstraints();

    for (size_t i = 0; i < constra.size() ; ++i) {
        constrainedNodes.insert(constra[i].first.first);
        constrainedNodes.insert(constra[i].first.second);
    }

    double score = 0.0;
    for (size_t i = 0; i < constra.size() ; ++i) {
        if ( nodeAges.at(constra[i].first.first) <  nodeAges.at(constra[i].first.second) ) {
          score += beta * constra[i].second * (nodeAges.at(constra[i].first.first) - nodeAges.at(constra[i].first.second)) ;
        }
    }
    return score;

}


void NodeOrderWeightedConstrainedTreeDistribution::updateSetOfConstrainedNodes()
{
    std::vector < std::pair < std::pair < std::pair<std::string, std::string>, std::pair<std::string, std::string> >, double > > constra = constraints.getConstraints();
    for (size_t i = 0; i < constra.size() ; ++i) {
        constrainedNodes.insert(constra[i].first.first);
        constrainedNodes.insert(constra[i].first.second);
    }
    return;
}


//Here we compute node ages from the current tree.
void NodeOrderWeightedConstrainedTreeDistribution::updateMapOfNodeAges()
{

    nodeAges.clear();
    for (std::set< std::pair < std::string, std::string > >::iterator elem=constrainedNodes.begin(); elem != constrainedNodes.end(); ++elem)
    {
        nodeAges[(*elem)] = TreeUtilities::getAgeOfMRCA(*value, elem->first, elem->second);
    }

}


/**
 * Redraw the current value. We delegate this to the simulate method.
 */
void NodeOrderWeightedConstrainedTreeDistribution::redrawValue( void )
{

    // redrawing through the base replaces the shared tree
    base_distribution->redrawValue();

}


/**
 * Set the DAG node.
 */
void NodeOrderWeightedConstrainedTreeDistribution::setStochasticNode( StochasticNode<Tree> *n )
{
    
    // delegate to base class first
    TypedDistribution<Tree>::setStochasticNode( n );
    
    if ( base_distribution != NULL )
    {
        base_distribution->setStochasticNode( n );
    }
    
}


/**
 * Set the current value.
 */
void NodeOrderWeightedConstrainedTreeDistribution::setValue(Tree *v, bool f )
{

    // installing v on the base updates the shared value
    base_distribution->setValue(v, f);

    updateSetOfConstrainedNodes();


    //    if ( rootAge != NULL )
    //    {
    //        const StochasticNode<double> *stoch_root_age = dynamic_cast<const StochasticNode<double>* >(rootAge);
    //        if ( stoch_root_age != NULL )
    //        {
    //            const_cast<StochasticNode<double> *>(stoch_root_age)->setValue( new double( value->getRoot().getAge() ), f);
    //        }
    //        else
    //        {
    //            //            double factor = rootAge->getValue() / value->getRoot().getAge();
    //            //            TreeUtilities::rescaleTree( value, &value->getRoot(), factor);
    //
    //            value->getRoot().setAge( rootAge->getValue() );
    //        }
    //
    //    }

}


/**
 * Swap the parameters held by this distribution.
 *
 *
 * \param[in]    oldP      Pointer to the old parameter.
 * \param[in]    newP      Pointer to the new parameter.
 */
void NodeOrderWeightedConstrainedTreeDistribution::swapParameterInternal( const DagNode *oldP, const DagNode *newP )
{

    base_distribution->swapParameter(oldP,newP);

}


// Forward checkpoint repair to the tree distribution without evaluating a modified copy.
void NodeOrderWeightedConstrainedTreeDistribution::repairCheckpointValue(Tree& tree)
{
    base_distribution->repairCheckpointValue(tree);
}


// Prepare observations through the underlying tree distribution before installing wrapper state.
void NodeOrderWeightedConstrainedTreeDistribution::prepareForClamping(Tree& tree)
{
    base_distribution->prepareForClamping(tree);
}
