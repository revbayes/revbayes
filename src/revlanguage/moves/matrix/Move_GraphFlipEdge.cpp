#include <memory>
/*
 * File:   Move_GraphFlipEdge.cpp
 * Author: nl
 *
 * Created on 13 juillet 2014, 18:13
 */

#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include "Move_GraphFlipEdge.h"

#include <cstddef>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "RlBoolean.h"
#include "GraphFlipEdgeProposal.h"
#include "MetropolisHastingsMove.h"
#include "ModelVector.h"
#include "Natural.h"
#include "Probability.h"
#include "RealPos.h"
#include "RevObject.h"
#include "RlMatrixRealSymmetric.h"
#include "TypedDagNode.h"
#include "TypeSpec.h"
#include "ConstantNode.h"
#include "DagNode.h"
#include "DeterministicNode.h"
#include "DynamicNode.h"
#include "IndirectReferenceFunction.h"
#include "ModelObject.h"
#include "Move.h"
#include "RbBoolean.h"
#include "RbVector.h"
#include "RlConstantNode.h"
#include "StochasticNode.h"
#include "StringUtilities.h"
#include "TypedFunction.h"
#include "UserFunctionNode.h"

namespace RevBayesCore { class MatrixReal; }
namespace RevBayesCore { class Proposal; }


using namespace RevLanguage;

Move_GraphFlipEdge::Move_GraphFlipEdge() : Move()
{
    
}

/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Move_GraphFlipEdge* Move_GraphFlipEdge::clone(void) const
{
    
    return new Move_GraphFlipEdge(*this);
}


void Move_GraphFlipEdge::constructInternalObject( void )
{
    // we free the memory first
    delete value;
    
    // now allocate a new sliding move
    double l = valueForRevType<Probability>(prob);
    double w = valueForRevType<RealPos>(weight);
    bool t = valueForRevType<RlBoolean>(tune);
    const RevBayesCore::RbVector<RevBayesCore::RbVector<std::int64_t> >&e = valueForRevType<ModelVector<ModelVector<Natural> >>(edges);
    double tt = valueForRevType<Probability>(tuneTarget);
    
    RevBayesCore::Proposal *p = NULL;
    
    RevBayesCore::TypedDagNode<RevBayesCore::MatrixReal >* tmp = dagNodeForRevType<MatrixRealSymmetric>(v);
    RevBayesCore::StochasticNode<RevBayesCore::MatrixReal > *n = cast_to_derived<RevBayesCore::StochasticNode<RevBayesCore::MatrixReal> *>( tmp );
    bool symm = v->getRevObject().isType( MatrixRealSymmetric::getClassTypeSpec() );
    
    p = new RevBayesCore::GraphFlipEdgeProposal(n, e, l, symm );
    p->setTargetAcceptanceRate(tt);
    
    value = new RevBayesCore::MetropolisHastingsMove(p, w, t);
    
}


/** Get class name of object */
const std::string& Move_GraphFlipEdge::getClassType(void) {
    
    static std::string revClassType = "Move_GraphFlipEdge";
    
    return revClassType;
}

/** Get class type spec describing type of object */
const TypeSpec& Move_GraphFlipEdge::getClassTypeSpec(void)
{
    
    static TypeSpec revClassTypeSpec = TypeSpec( getClassType(), new TypeSpec( Move::getClassTypeSpec() ) );
    
    return revClassTypeSpec;
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Move_GraphFlipEdge::getMoveName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "GraphFlipEdge";
    
    return c_name;
}



/** Return member rules (no members) */
const MemberRules& Move_GraphFlipEdge::getParameterRules(void) const
{
    
    static MemberRules move_member_rules;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        std::vector<TypeSpec> matTypes;
        matTypes.push_back( MatrixRealSymmetric::getClassTypeSpec() );
        move_member_rules.push_back( std::make_shared<const ArgumentRule>( "x"     , matTypes, "The variable on which this move operates.", ArgumentRule::BY_REFERENCE, ArgumentRule::STOCHASTIC ) );
        move_member_rules.push_back( std::make_shared<const ArgumentRule>( "p", Probability::getClassTypeSpec()   , "The probability of flipping each edge in edges (min flips == 1).", ArgumentRule::BY_VALUE    , ArgumentRule::ANY, std::make_unique<Probability>(0.0) ) );
        move_member_rules.push_back( std::make_shared<const ArgumentRule>( "edges" , ModelVector<ModelVector<Natural> >::getClassTypeSpec(), "A vector of [i,j] edges to target with this proposal. An empty vector is interpreted as the full list of edges.", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY, std::make_unique<ModelVector<ModelVector<Natural>>>() ) );
        
        move_member_rules.push_back( std::make_shared<const ArgumentRule>( "tune"  , RlBoolean::getClassTypeSpec() , "Should we tune the scaling factor during burnin?", ArgumentRule::BY_VALUE    , ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        
        /* Inherit weight from Move, put it after variable */
        const MemberRules& inheritedRules = Move::getParameterRules();
        move_member_rules.insert( move_member_rules.end(), inheritedRules.begin(), inheritedRules.end() );
        
        rules_set = true;
    }
    
    return move_member_rules;
}

/** Get type spec */
const TypeSpec& Move_GraphFlipEdge::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Get type spec */
void Move_GraphFlipEdge::printValue(std::ostream &o) const
{
    
    o << "Move_GraphFlipEdge(";
    if (v != NULL)
    {
        o << v->getName();
    }
    else
    {
        o << "?";
    }
    o << ")";
}


/** Set a member variable */
void Move_GraphFlipEdge::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var) {
    
    if ( name == "x" )
    {
        v = var;
    }
    else if ( name == "edges" )
    {
        edges = var;
    }
    else if ( name == "p" )
    {
        prob = var;
    }
    else if ( name == "weight" ) {
        weight = var;
    }
    else if ( name == "tune" ) {
        tune = var;
    }
    else {
        Move::setConstParameter(name, var);
    }
}

