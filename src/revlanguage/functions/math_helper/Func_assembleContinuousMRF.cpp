#include <memory>
#include "RevTypeUtilities.h"
#include <cstddef>
#include <iosfwd>
#include <vector>

#include "AssembleOrder1ContinuousMRFFunction.h"
#include "AssembleOrder2ContinuousMRFFunction.h"
#include "Func_assembleContinuousMRF.h"
#include "Natural.h"
#include "RlBoolean.h"
#include "RlDeterministicNode.h"
#include "TypedDagNode.h"
#include "Argument.h"
#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "ConstantNode.h"
#include "DagNode.h"
#include "DeterministicNode.h"
#include "DynamicNode.h"
#include "IndirectReferenceFunction.h"
#include "ModelObject.h"
#include "ModelVector.h"
#include "RbBoolean.h"
#include "RbException.h"
#include "RbVector.h"
#include "Real.h"
#include "RealPos.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlConstantNode.h"
#include "RlFunction.h"
#include "RlTypedFunction.h"
#include "StringUtilities.h"
#include "TypeSpec.h"
#include "TypedFunction.h"
#include "UserFunctionNode.h"

using namespace RevLanguage;

/** default constructor */
Func_assembleContinuousMRF::Func_assembleContinuousMRF( void ) : TypedFunction< ModelVector<RealPos> >( )
{

}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Func_assembleContinuousMRF* Func_assembleContinuousMRF::clone( void ) const
{

    return new Func_assembleContinuousMRF( *this );
}


RevBayesCore::TypedFunction<RevBayesCore::RbVector<double> >* Func_assembleContinuousMRF::createFunction( void ) const
{

    RevBayesCore::TypedDagNode<double>* theta1                              = dagNodeForRevType<Real>(this->args[0].getVariable());
    RevBayesCore::TypedDagNode<RevBayesCore::RbVector<double> >* increments = dagNodeForRevType<ModelVector<Real>>(this->args[1].getVariable());
    bool theta1_is_log_scale                                                = valueForRevType<RlBoolean>(args[4].getVariable());
    size_t order                                                            = valueForRevType<Natural>(args[5].getVariable());

    
    RevBayesCore::TypedDagNode<double>* beta                                = dagNodeForRevType<Real>(this->args[2].getVariable());
    RevBayesCore::TypedDagNode<RevBayesCore::RbVector<double> >* predictors = NULL;
    if (this->args[3].getVariable()->getRevObject() != RevNullObject::getInstance())
    {
        predictors = dagNodeForRevType<ModelVector<Real>>(this->args[3].getVariable());
    }
    
    if (order == 1)
    {
      RevBayesCore::AssembleOrder1ContinuousMRFFunction* f = new RevBayesCore::AssembleOrder1ContinuousMRFFunction( theta1, increments, predictors, beta, theta1_is_log_scale );
      return f;

    }
    else if (order == 2)
    {
      RevBayesCore::AssembleOrder2ContinuousMRFFunction* f = new RevBayesCore::AssembleOrder2ContinuousMRFFunction( theta1, increments, theta1_is_log_scale );
      return f;

    }
    else
    {
      throw(RbException("Unsupported order selected in assembleContinuousMRF"));
    }
}


/* Get argument rules */
const ArgumentRules& Func_assembleContinuousMRF::getArgumentRules( void ) const
{

    static ArgumentRules argumentRules = ArgumentRules();
    static bool          rules_set = false;

    if ( rules_set == false )
    {


        argumentRules.push_back( std::make_shared<const ArgumentRule>( "initialValue"           , Real::getClassTypeSpec()              , "The first value in the MRF.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "increments"             , ModelVector<Real>::getClassTypeSpec() , "The increments of the process, assumed to be on the log-scale.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "beta"                   , Real::getClassTypeSpec()              , "The correlation coefficient for the predictor variables.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, std::make_unique<Real>(0.0) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "predictors"             , ModelVector<Real>::getClassTypeSpec() , "The predictor variables, assumed to be.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "initialValueIsLogScale" , RlBoolean::getClassTypeSpec()         , "Is valueInitial on the log-scale, like the increments?", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "order"                  , Natural::getClassTypeSpec()           , "The order of the MRF (1 or 2).", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );

        rules_set = true;
    }

    return argumentRules;
}


const std::string& Func_assembleContinuousMRF::getClassType(void)
{

    static std::string rev_type = "Func_assembleContinuousMRF";

	return rev_type;
}


/* Get class type spec describing type of object */
const TypeSpec& Func_assembleContinuousMRF::getClassTypeSpec(void)
{

    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Function::getClassTypeSpec() ) );

	return rev_type_spec;
}


/**
 * Get the primary Rev name for this function.
 */
std::string Func_assembleContinuousMRF::getFunctionName( void ) const
{
    // create a name variable that is the same for all instance of this class
    std::string f_name = "fnassembleContinuousMRF";

    return f_name;
}


const TypeSpec& Func_assembleContinuousMRF::getTypeSpec( void ) const
{

    static TypeSpec type_spec = getClassTypeSpec();

    return type_spec;
}
