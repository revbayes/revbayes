#include <memory>
/* 
 * File:   Move_CorrelationMatrixSpecificElementBeta.cpp
 * Author: Michael R. May
 *
 * Created on 5 August 2017
 */

#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include "Move_CorrelationMatrixSpecificElementBeta.h"

#include <cstddef>
#include <string>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "RlBoolean.h"
#include "CorrelationMatrixSpecificElementBetaProposal.h"
#include "MetropolisHastingsMove.h"
#include "Natural.h"
#include "Probability.h"
#include "Real.h"
#include "RealPos.h"
#include "RevObject.h"
#include "RlMatrixReal.h"
#include "TypeSpec.h"
#include "Move.h"
#include "RbBoolean.h"
#include "StochasticNode.h"
#include "StringUtilities.h"

namespace RevBayesCore { class MatrixReal; }
namespace RevBayesCore { class Proposal; }
namespace RevBayesCore { template <class valueType> class TypedDagNode; }


using namespace RevLanguage;

Move_CorrelationMatrixSpecificElementBeta::Move_CorrelationMatrixSpecificElementBeta() : Move()
{
    
}

/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Move_CorrelationMatrixSpecificElementBeta* Move_CorrelationMatrixSpecificElementBeta::clone(void) const
{
    
	return new Move_CorrelationMatrixSpecificElementBeta(*this);
}


void Move_CorrelationMatrixSpecificElementBeta::constructInternalObject( void )
{
    // we free the memory first
    delete value;
    
    // now allocate a new sliding move
    size_t i = valueForRevType<Natural>(row);
    size_t j = valueForRevType<Natural>(col);
    double a = valueForRevType<RealPos>(alpha);
    double w = valueForRevType<RealPos>(weight);
    double r = valueForRevType<Probability>(tuneTarget);
    RevBayesCore::TypedDagNode<RevBayesCore::MatrixReal >* tmp = dagNodeForRevType<MatrixReal>(v);
    RevBayesCore::StochasticNode<RevBayesCore::MatrixReal > *n = cast_to_derived<RevBayesCore::StochasticNode<RevBayesCore::MatrixReal> *>( tmp );
    bool t = valueForRevType<RlBoolean>(tune);
    
    RevBayesCore::Proposal *p = new RevBayesCore::CorrelationMatrixSpecificElementBetaProposal(n,i,j,a,r);
    value = new RevBayesCore::MetropolisHastingsMove(p,w,t);

}


/** Get class name of object */
const std::string& Move_CorrelationMatrixSpecificElementBeta::getClassType(void) { 
    
    static std::string revClassType = "Move_CorrelationMatrixSpecificElementBeta";
    
	return revClassType; 
}

/** Get class type spec describing type of object */
const TypeSpec& Move_CorrelationMatrixSpecificElementBeta::getClassTypeSpec(void)
{
    
    static TypeSpec revClassTypeSpec = TypeSpec( getClassType(), new TypeSpec( Move::getClassTypeSpec() ) );
    
	return revClassTypeSpec; 
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Move_CorrelationMatrixSpecificElementBeta::getMoveName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "CorrelationMatrixSpecificElementBeta";
    
    return c_name;
}



/** Return member rules (no members) */
const MemberRules& Move_CorrelationMatrixSpecificElementBeta::getParameterRules(void) const
{
    
    static MemberRules move_member_rules;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        
        move_member_rules.push_back( std::make_shared<const ArgumentRule>( "x"     , MatrixReal::getClassTypeSpec(), "The variable on which this move operates.", ArgumentRule::BY_REFERENCE, ArgumentRule::STOCHASTIC ) );
        move_member_rules.push_back( std::make_shared<const ArgumentRule>( "row"    , Natural::getClassTypeSpec(), "The row of the variable on which this move operates.", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY ) );
        move_member_rules.push_back( std::make_shared<const ArgumentRule>( "col"    , Natural::getClassTypeSpec(), "The column of the variable on which this move operates.", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY ) );
        move_member_rules.push_back( std::make_shared<const ArgumentRule>( "alpha",  RealPos::getClassTypeSpec()   , "The shape of the beta distribution to draw from.", ArgumentRule::BY_VALUE    , ArgumentRule::ANY, std::make_unique<RealPos>(10.0) ) );
        move_member_rules.push_back( std::make_shared<const ArgumentRule>( "tune"  , RlBoolean::getClassTypeSpec() , "Should we tune the scaling factor during burnin?", ArgumentRule::BY_VALUE    , ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        
        /* Inherit weight from Move, put it after variable */
        const MemberRules& inheritedRules = Move::getParameterRules();
        move_member_rules.insert( move_member_rules.end(), inheritedRules.begin(), inheritedRules.end() );
        
        rules_set = true;
    }
    
    return move_member_rules;
}

/** Get type spec */
const TypeSpec& Move_CorrelationMatrixSpecificElementBeta::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Get type spec */
void Move_CorrelationMatrixSpecificElementBeta::printValue(std::ostream &o) const
{
    
    o << "Move_CorrelationMatrixSpecificElementBeta(";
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
void Move_CorrelationMatrixSpecificElementBeta::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var) {
    
    if ( name == "x" )
    {
        v = var;
    }
    else if ( name == "row" )
    {
        row = var;
    }
    else if ( name == "col" )
    {
        col = var;
    }
    else if ( name == "alpha" )
    {
        alpha = var;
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

