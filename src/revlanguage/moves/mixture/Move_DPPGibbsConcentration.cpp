#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <cstddef>
#include <ostream>
#include <string>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "Move_DPPGibbsConcentration.h"
#include "DPPGibbsConcentrationMove.h"
#include "RealPos.h"
#include "RevObject.h"
#include "TypeSpec.h"
#include "DeterministicNode.h"
#include "Integer.h"
#include "Move.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlMove.h"
#include "StochasticNode.h"

namespace RevBayesCore { template <class valueType> class TypedDagNode; }


using namespace RevLanguage;

Move_DPPGibbsConcentration::Move_DPPGibbsConcentration() : Move()
{
    
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Move_DPPGibbsConcentration* Move_DPPGibbsConcentration::clone(void) const
{
    
	return new Move_DPPGibbsConcentration(*this);
}


void Move_DPPGibbsConcentration::constructInternalObject( void )
{
    // we free the memory first
    delete value;
    
    // now allocate a new vector-scale move
    double ne = valueForRevType<RealPos>(numElements);
    double w = valueForRevType<RealPos>(weight);
    RevBayesCore::TypedDagNode<double>* tmp = dagNodeForRevType<RealPos>(cp);
    RevBayesCore::StochasticNode< double > *sn = cast_to_derived<RevBayesCore::StochasticNode<double> *>( tmp );
    RevBayesCore::TypedDagNode<std::int64_t>* tmpNC = dagNodeForRevType<Integer>(numCats);
    RevBayesCore::DeterministicNode<std::int64_t> *nc = static_cast<RevBayesCore::DeterministicNode<std::int64_t> *>( tmpNC );
    RevBayesCore::TypedDagNode<double>* gS = dagNodeForRevType<RealPos>(gammaShape);
    RevBayesCore::TypedDagNode<double>* gR = dagNodeForRevType<RealPos>(gammaRate);

    
    value = new RevBayesCore::DPPGibbsConcentrationMove(sn, nc, gS, gR, ne, w);
}


/** Get class name of object */
const std::string& Move_DPPGibbsConcentration::getClassType(void)
{
    
    static std::string revClassType = "Move_DPPGibbsConcentration";
    
	return revClassType; 
}

/** Get class type spec describing type of object */
const TypeSpec& Move_DPPGibbsConcentration::getClassTypeSpec(void)
{
    
    static TypeSpec revClassTypeSpec = TypeSpec( getClassType(), new TypeSpec( Move::getClassTypeSpec() ) );
    
	return revClassTypeSpec; 
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Move_DPPGibbsConcentration::getMoveName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "DPPGibbsConcentration";
    
    return c_name;
}


/** Return member rules (no members) */
const MemberRules& Move_DPPGibbsConcentration::getParameterRules(void) const
{
    
    static MemberRules dppMove;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        
        dppMove.push_back( std::make_shared<const ArgumentRule>( "concentration", RealPos::getClassTypeSpec(), "", ArgumentRule::BY_REFERENCE, ArgumentRule::STOCHASTIC ) );
        dppMove.push_back( std::make_shared<const ArgumentRule>( "numDPPCats"   , Integer::getClassTypeSpec(), "", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
        dppMove.push_back( std::make_shared<const ArgumentRule>( "gammaShape"   , RealPos::getClassTypeSpec(), "", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
        dppMove.push_back( std::make_shared<const ArgumentRule>( "gammaRate"    , RealPos::getClassTypeSpec(), "", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
        dppMove.push_back( std::make_shared<const ArgumentRule>( "numElements"  , RealPos::getClassTypeSpec(), "", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
       
        /* Inherit weight (but not tuneTarget!) from Move and put it after the arguments created above */
        const MemberRules& inheritedRules = Move::getParameterRules();
        for (const auto& rule : inheritedRules)
        {
            if ( rule->getArgumentLabel() == "weight" )
            {
                dppMove.push_back( rule );
            }
        }
        
        rules_set = true;
    }
    
    return dppMove;
}

/** Get type spec */
const TypeSpec& Move_DPPGibbsConcentration::getTypeSpec( void ) const {
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Get type spec */
void Move_DPPGibbsConcentration::printValue(std::ostream &o) const {
    
    o << "Move_DPPGibbsConcentration(";
    if (cp != NULL) {
        o << cp->getName();
    }
    else if (numCats != NULL) {
        o << numCats->getName();
    }
    else if (gammaShape != NULL) {
        o << gammaShape->getName();
    }
    else if (gammaRate != NULL) {
        o << gammaRate->getName();
    }
    else if (numElements != NULL) {
        o << numElements->getName();
    }
    else {
        o << "?";
    }
    o << ")";
}


/** Set a member variable */
void Move_DPPGibbsConcentration::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var) {
    
    if ( name == "concentration" ) {
        cp = var;
    }
    else if ( name == "numDPPCats" ) {
        numCats = var;
    }
    else if ( name == "gammaShape" ) {
        gammaShape = var;
    }
    else if ( name == "gammaRate" ) {
        gammaRate = var;
    }
    else if ( name == "numElements" ) {
        numElements = var;
    }
    else {
        Move::setConstParameter(name, var);
    }
}
