#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include "Move_MPQTree.h"

#include <cstddef>
#include <string>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "MPQTreeProposal.h"
#include "RlBoolean.h"
#include "MetropolisHastingsMove.h"
#include "ModelVector.h"
#include "Real.h"
#include "RealPos.h"
#include "RevObject.h"
#include "RlRateGenerator.h"
#include "RlTree.h"
#include "TypedDagNode.h"
#include "TypeSpec.h"
#include "ModelObject.h"
#include "Move.h"
#include "RbBoolean.h"
#include "StochasticNode.h"
#include "StringUtilities.h"

namespace RevBayesCore { class MatrixReal; }
namespace RevBayesCore { class Proposal; }
namespace RevBayesCore { template <class valueType> class RbVector; }


using namespace RevLanguage;

Move_MPQTree::Move_MPQTree() : Move() {
    
}

/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Move_MPQTree* Move_MPQTree::clone(void) const {
    
    return new Move_MPQTree(*this);
}


void Move_MPQTree::constructInternalObject( void ) {

    // we free the memory first
    delete value;
    
    // now allocate a new sliding move
    double w = valueForRevType<RealPos>(weight);
    RevBayesCore::TypedDagNode<RevBayesCore::Tree >* tmp_tree = dagNodeForRevType<Tree>(tree);
    RevBayesCore::StochasticNode<RevBayesCore::Tree > *t = cast_to_derived<RevBayesCore::StochasticNode<RevBayesCore::Tree> *>( tmp_tree );

    bool ur = valueForRevType<RlBoolean>(update_root);
    
    RevBayesCore::Proposal *p = new RevBayesCore::MPQTreeProposal(t, ur);
    // the proposal has nothing to tune
    value = new RevBayesCore::MetropolisHastingsMove(p,w,false);

}


/** Get class name of object */
const std::string& Move_MPQTree::getClassType(void) {
    
    static std::string revClassType = "Move_MPQTree";
    
    return revClassType;
}

/** Get class type spec describing type of object */
const TypeSpec& Move_MPQTree::getClassTypeSpec(void) {
    
    static TypeSpec revClassTypeSpec = TypeSpec( getClassType(), new TypeSpec( Move::getClassTypeSpec() ) );
    
    return revClassTypeSpec;
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Move_MPQTree::getMoveName( void ) const {

    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "MPQTree";
    
    return c_name;
}



/** Return member rules (no members) */
const MemberRules& Move_MPQTree::getParameterRules(void) const {
    
    static MemberRules move_member_rules;
    static bool rules_set = false;
    
    if ( !rules_set )
        {
        /* No Q argument. This move does not read or modify the rate matrix, and a
           move that registers a node it does not change makes RevBayes touch that
           node on every proposal, which here would dirty the whole CTMC and force
           a full likelihood recomputation for what is only a branch-length change. */
        move_member_rules.push_back( new ArgumentRule( "tree"  , Tree::getClassTypeSpec(),                 "The phylogeny.", ArgumentRule::BY_REFERENCE, ArgumentRule::STOCHASTIC ) );
        move_member_rules.push_back( new ArgumentRule( "updateRoot", RlBoolean::getClassTypeSpec(),        "Should the position of the root be updated? Set this to FALSE whenever an outgroup has been assigned. The move cannot work this out for itself: the tree prior does not enforce the outgroup once the MCMC is running (RevBayes issue #157), so a root move would walk the root off the outgroup and nothing would object.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        
        /* Inherit weight (but not tuneTarget!) from Move and put it after the arguments created above */
        const MemberRules& inheritedRules = Move::getParameterRules();
        for (size_t i = 0; i < inheritedRules.size(); ++i)
            {
            if ( inheritedRules[i].getArgumentLabel() == "weight" )
                {
                move_member_rules.push_back( inheritedRules[i].clone() );
                }
            }
        
        rules_set = true;
        }
    
    return move_member_rules;
}

/** Get type spec */
const TypeSpec& Move_MPQTree::getTypeSpec( void ) const {
    
    static TypeSpec type_spec = getClassTypeSpec();
    return type_spec;
}


/** Get type spec */
void Move_MPQTree::printValue(std::ostream &o) const {
    
    o << "Move_MPQTree(";
    if (tree != NULL)
        {
        o << tree->getName();
        }
    else
        {
        o << "?";
        }
    o << ")";
}


/** Set a member variable */
void Move_MPQTree::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var) {
    
    if ( name == "tree" )
        {
        tree = var;
        }
    else if ( name == "weight" )
        {
        weight = var;
        }
    else if ( name == "updateRoot" )
        {
        update_root = var;
        }
    else
        {
        Move::setConstParameter(name, var);
        }
}

