#include <cstddef>
#include <iosfwd>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "RelativeNodeAgeConstraints.h"
#include "NodeOrderConstrainedTreeDistribution.h"
#include "RbConstants.h"
#include "TopologyNode.h"
#include "TreeUtilities.h"
#include "Cloneable.h"
#include "Tree.h"
#include "TypedDistribution.h"

namespace RevBayesCore { class DagNode; }
namespace RevBayesCore { template <class valueType> class RbOrderedSet; }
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
NodeOrderConstrainedTreeDistribution::NodeOrderConstrainedTreeDistribution(TypedDistribution<Tree> *base_dist, const RelativeNodeAgeConstraints &c) : TypedDistribution<Tree>( NULL ),
    base_distribution( base_dist ),
    constraints( c ),
    constrained_nodes(),
    node_ages()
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


NodeOrderConstrainedTreeDistribution::NodeOrderConstrainedTreeDistribution(const NodeOrderConstrainedTreeDistribution &d) : TypedDistribution<Tree>( d ),
    base_distribution( d.base_distribution->clone() ),
    constraints( d.constraints ),
    constrained_nodes( d.constrained_nodes ),
    node_ages( d.node_ages )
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



NodeOrderConstrainedTreeDistribution::~NodeOrderConstrainedTreeDistribution()
{

    delete base_distribution;
    // The shared tree is freed when the last distribution holding it is destroyed.

}


NodeOrderConstrainedTreeDistribution* NodeOrderConstrainedTreeDistribution::clone( void ) const
{

    return new NodeOrderConstrainedTreeDistribution( *this );
}


/**
 * Compute the log-transformed probability of the current value under the current parameter values.
 *
 */
double NodeOrderConstrainedTreeDistribution::computeLnProbability( void )
{

    // first check if the current tree matches the clade constraints
    if ( !matchesConstraints() )
    {
        return RbConstants::Double::neginf;
    }

    // since we and the base distribution own the same value,
    // we do not need to set the value of the base distribution
    double lnProb = base_distribution->computeLnProbability();

    return lnProb;
}


/**
 * Touch the current value and reset some internal flags.
 * If the root age variable has been restored, then we need to change the root age of the tree too.
 */
void NodeOrderConstrainedTreeDistribution::getAffected(RbOrderedSet<DagNode *> &affected, const DagNode *affecter)
{

    // delegate to the base distribution
    base_distribution->getAffected(affected, affecter);
}


/**
 * We check here if all the constraints are satisfied.
 * These are hard constraints, that is, the clades must be monophyletic.
 *
 * \return     True if the constraints are matched, false otherwise.
 */
bool NodeOrderConstrainedTreeDistribution::matchesConstraints( void )
{


    updateMapOfNodeAges();

    std::vector <std::pair < std::pair<std::string, std::string>, std::pair<std::string, std::string> > > constra = constraints.getConstraints();
    /*
    for (size_t i = 0; i < constra.size() ; ++i)
    {
        constrained_nodes.insert(constra[i].first);
        constrained_nodes.insert(constra[i].second);
    }

    for (size_t i = 0; i < constra.size() ; ++i) {
        constrained_nodes.insert(constra[i].first);
        constrained_nodes.insert(constra[i].second);
    }*/

    for (size_t i = 0; i < constra.size() ; ++i)
    {
      //std::cout << "FIRST: "<<    node_ages.at(constra[i].first)<<" and SECOND: " << node_ages.at(constra[i].second) << std::endl;

      //std::cout << value->getPlainNewickRepresentation() << std::endl;

        if ( node_ages.at(constra[i].first) <  node_ages.at(constra[i].second) )
        {

          //std::cout << "NodeOrderConstrainedTreeDistribution::matchesConstraints: FALSE" <<std::endl;

            return false;
        }
    }
    //std::cout << "NodeOrderConstrainedTreeDistribution::matchesConstraints: TRUE; "<< constra.size() <<std::endl;

    return true;

}


void NodeOrderConstrainedTreeDistribution::updateSetOfConstrainedNodes()
{
    //std::vector <std::pair < std::pair<std::string, std::string>, std::pair<std::string, std::string> > >
    constra = constraints.getConstraints();
    for (size_t i = 0; i < constra.size() ; ++i)
    {
        constrained_nodes.insert(constra[i].first);
        constrained_nodes.insert(constra[i].second);
    }
    return;
}


//Here we compute node ages from the current tree.
void NodeOrderConstrainedTreeDistribution::updateMapOfNodeAges()
{

    node_ages.clear();
    for (std::set< std::pair < std::string, std::string > >::iterator elem=constrained_nodes.begin(); elem != constrained_nodes.end(); ++elem)
    {
        node_ages[(*elem)] = TreeUtilities::getAgeOfMRCA(*value, elem->first, elem->second);
    }
    
}



/**
 * Redraw the current value. We delegate this to the simulate method.
 */
void NodeOrderConstrainedTreeDistribution::redrawValue( void )
{

    // redrawing through the base replaces the shared tree
    base_distribution->redrawValue();

}


/**
 * Set the DAG node.
 */
void NodeOrderConstrainedTreeDistribution::setStochasticNode( StochasticNode<Tree> *n )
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
void NodeOrderConstrainedTreeDistribution::setValue(Tree *v, bool f )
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
void NodeOrderConstrainedTreeDistribution::swapParameterInternal( const DagNode *oldP, const DagNode *newP )
{

    base_distribution->swapParameter(oldP,newP);

}

/**
 * Touch the current value and reset some internal flags.
 * If the root age variable has been restored, then we need to change the root age of the tree too.
 */
void NodeOrderConstrainedTreeDistribution::touchSpecialization(const DagNode *affecter, bool touchAll)
{
    base_distribution->touch(affecter, touchAll);
    double a = base_distribution->getValue().getRoot().getAge();
    value->getRoot().setAge( a );
}

void NodeOrderConstrainedTreeDistribution::keepSpecialization(const DagNode *affecter)
{
    base_distribution->keep(affecter);
    double a = base_distribution->getValue().getRoot().getAge();
    value->getRoot().setAge( a );
}

void NodeOrderConstrainedTreeDistribution::restoreSpecialization(const DagNode *restorer)
{
    base_distribution->restore(restorer);
    double a = base_distribution->getValue().getRoot().getAge();
    value->getRoot().setAge( a );

}


// Forward checkpoint repair to the tree distribution without evaluating a modified copy.
void NodeOrderConstrainedTreeDistribution::repairCheckpointValue(Tree& tree)
{
    base_distribution->repairCheckpointValue(tree);
}


// Prepare observations through the underlying tree distribution before installing wrapper state.
void NodeOrderConstrainedTreeDistribution::prepareForClamping(Tree& tree)
{
    base_distribution->prepareForClamping(tree);
}
