#include "DagNodeTypeUtilities.h"
#include "TreePairwiseNodalDistances.h"

#include "Tree.h"
#include "TreeUtilities.h"

namespace RevBayesCore { class DagNode; }


using namespace RevBayesCore;


TreePairwiseNodalDistances::TreePairwiseNodalDistances(const TypedDagNode<Tree> *t) : TypedFunction<RevBayesCore::DistanceMatrix>( new RevBayesCore::DistanceMatrix(t->getValue().getNumberOfTips()) ),
    tree( t )
{
    addParameter( tree );
    
    update();
}

TreePairwiseNodalDistances::~TreePairwiseNodalDistances( void )
{
}


TreePairwiseNodalDistances* TreePairwiseNodalDistances::clone( void ) const
{
    return new TreePairwiseNodalDistances( *this );
}


void TreePairwiseNodalDistances::update( void )
{
    *value = TreeUtilities::getNodalDistanceMatrix(tree->getValue());
}


void TreePairwiseNodalDistances::swapParameterInternal(const DagNode *oldP, const DagNode *newP)
{
    
    if (oldP == tree)
    {
        replaceNodeReference(tree, newP);
    }
    
}
