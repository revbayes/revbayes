#include "DagNodeTypeUtilities.h"
#include "TreePairwiseDistances.h"

#include "Tree.h"
#include "TreeUtilities.h"

namespace RevBayesCore { class DagNode; }


using namespace RevBayesCore;

TreePairwiseDistances::TreePairwiseDistances(const TypedDagNode<Tree> *t) : TypedFunction<RevBayesCore::DistanceMatrix>( new RevBayesCore::DistanceMatrix(t->getValue().getNumberOfTips()) ),
    tree( t )
{
    // add the tree parameter as a parent
    addParameter( tree );
    
    update();
}

TreePairwiseDistances::~TreePairwiseDistances( void )
{
    // We don't delete the parameters, because they might be used somewhere else too. The model needs to do that!
}


TreePairwiseDistances* TreePairwiseDistances::clone( void ) const
{
    return new TreePairwiseDistances( *this );
}


void TreePairwiseDistances::update( void )
{
    *value = TreeUtilities::getDistanceMatrix(tree->getValue());
}


void TreePairwiseDistances::swapParameterInternal(const DagNode *oldP, const DagNode *newP)
{
    
    if (oldP == tree)
    {
        replaceNodeReference(tree, newP);
    }
    
}
