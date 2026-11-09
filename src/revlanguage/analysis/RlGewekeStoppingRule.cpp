#include <memory>

#include "RevTypeUtilities.h"
#include <cstddef>
#include <iosfwd>
#include <string>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "GewekeStoppingRule.h"
#include "Probability.h"
#include "RlGewekeStoppingRule.h"
#include "RlString.h"
#include "TypeSpec.h"
#include "IntegerPos.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlAbstractConvergenceStoppingRule.h"
#include "StoppingRule.h"

namespace RevBayesCore { class BurninEstimatorContinuous; }


using namespace RevLanguage;

/**
 * Default constructor.
 * Create the default instance.
 */
GewekeStoppingRule::GewekeStoppingRule(void) : AbstractConvergenceStoppingRule()
{
    
}


/**
 * Clone object
 */
GewekeStoppingRule* GewekeStoppingRule::clone(void) const
{
    
    return new GewekeStoppingRule(*this);
}


void GewekeStoppingRule::constructInternalObject( void )
{
    // we free the memory first
    delete value;
    
    // now allocate a new stopping rule
    double p = valueForRevType<Probability>(prob);
    double f1 = valueForRevType<Probability>(frac1);
    double f2 = valueForRevType<Probability>(frac2);
    int fq = (int)valueForRevType<IntegerPos>(frequency);
    const std::string &fn = valueForRevType<RlString>(filename);
    
    RevBayesCore::BurninEstimatorContinuous *burninEst = constructBurninEstimator();
    
    value = new RevBayesCore::GewekeStoppingRule(p, f1, f2, fn, size_t(fq), burninEst);
    
}


/** Get Rev type of object */
const std::string& GewekeStoppingRule::getClassType(void)
{
    
    static std::string rev_type = "GewekeStoppingRule";
    
    return rev_type;
}

/** Get class type spec describing type of object */
const TypeSpec& GewekeStoppingRule::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( AbstractConvergenceStoppingRule::getClassTypeSpec() ) );
    
    return rev_type_spec;
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string GewekeStoppingRule::getConstructorFunctionName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "srGeweke";
    
    return c_name;
}


/** Return member rules */
const MemberRules& GewekeStoppingRule::getParameterRules(void) const
{
    
    static MemberRules memberRules;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        
        memberRules.push_back( std::make_shared<const ArgumentRule>( "prob" , Probability::getClassTypeSpec() , "The significance level.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.05) ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>( "frac1", Probability::getClassTypeSpec() , "The fraction of samples used for the first window.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.1) ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>( "frac2", Probability::getClassTypeSpec() , "The fraction of samples used for the second window.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.5) ) );
        
        /* Inherit weight from Move, put it after variable */
        const MemberRules& inheritedRules = AbstractConvergenceStoppingRule::getParameterRules();
        memberRules.insert( memberRules.end(), inheritedRules.begin(), inheritedRules.end() );
        
        
        rules_set = true;
    }
    
    return memberRules;
}

/** Get type spec */
const TypeSpec& GewekeStoppingRule::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Set a member variable */
void GewekeStoppingRule::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
{
    
    if ( name == "prob" )
    {
        prob = var;
    }
    else if ( name == "frac1" )
    {
        frac1 = var;
    }
    else if ( name == "frac2" )
    {
        frac2 = var;
    }
    else
    {
        AbstractConvergenceStoppingRule::setConstParameter(name, var);
    }
    
}
