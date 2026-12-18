#include "Move_TKF91Alignment.h"

#include <memory>
#include <ostream>
#include <string>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "MetropolisHastingsMove.h"
#include "Probability.h"
#include "RealPos.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevTypeUtilities.h"
#include "RevVariable.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlBoolean.h"
#include "RlMove.h"
#include "StochasticNode.h"
#include "TKF91AlignmentProposal.h"
#include "TypeSpec.h"
#include "TypeUtilities.h"

namespace RevBayesCore { class AbstractHomologousDiscreteCharacterData; }
namespace RevBayesCore { template <class valueType> class TypedDagNode; }

using namespace RevLanguage;


Move_TKF91Alignment::Move_TKF91Alignment() : Move()
{

}


/**
 * Create an independent clone of the object.
 */
Move_TKF91Alignment* Move_TKF91Alignment::clone(void) const
{

    return new Move_TKF91Alignment(*this);
}


/**
 * Create the internal move object from the arguments.
 */
void Move_TKF91Alignment::constructInternalObject( void )
{
    // we free the memory first
    delete value;

    // move/proposal arguments
    double w  = valueForRevType<RealPos>(weight);
    double e  = valueForRevType<Probability>(extension);
    bool   t  = valueForRevType<RlBoolean>(tune);
    double tt = valueForRevType<Probability>(tuneTarget);

    // move/proposal parameters
    RevBayesCore::TypedDagNode<RevBayesCore::AbstractHomologousDiscreteCharacterData>* tdn   = dagNodeForRevType<RevLanguage::AbstractHomologousDiscreteCharacterData>(x);
    RevBayesCore::StochasticNode<RevBayesCore::AbstractHomologousDiscreteCharacterData>* sn  = cast_to_derived<RevBayesCore::StochasticNode<RevBayesCore::AbstractHomologousDiscreteCharacterData>* >(tdn);

    // create the proposal
    RevBayesCore::Proposal *p = new RevBayesCore::TKF91AlignmentProposal(sn, e, tt);
    value = new RevBayesCore::MetropolisHastingsMove(p, w, t);
}


/**
 * Get the Rev name of the class.
 */
const std::string& Move_TKF91Alignment::getClassType(void)
{
    static std::string rev_type = "Move_TKF91Alignment";

    return rev_type;
}


/**
 * Get the type spec of the class.
 */
const TypeSpec& Move_TKF91Alignment::getClassTypeSpec(void)
{
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Move::getClassTypeSpec() ) );

    return rev_type_spec;
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Move_TKF91Alignment::getMoveName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "TKF91Alignment";

    return c_name;
}


/**
 * The arguments of the move, in addition to those of every move.
 */
const MemberRules& Move_TKF91Alignment::getParameterRules(void) const
{
    static MemberRules member_rules;
    static bool rules_set = false;

    if ( !rules_set )
    {
        member_rules.push_back( std::make_shared<const ArgumentRule>( "x"        , AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "The alignment: a variable with the distribution dnPhyloTKF91 or dnPhyloPIP, clamped to an alignment of the sequences.", ArgumentRule::BY_REFERENCE, ArgumentRule::STOCHASTIC ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>( "extension", Probability::getClassTypeSpec(), "The probability of adding one more column to the window of columns that is aligned again.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.5) ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>( "tune"     , RlBoolean::getClassTypeSpec(), "Should we tune the extension probability during burnin?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );

        /* Inherit weight from Move, put it after variable */
        const MemberRules& inherited_rules = Move::getParameterRules();
        member_rules.insert( member_rules.end(), inherited_rules.begin(), inherited_rules.end() );

        rules_set = true;
    }

    return member_rules;
}


/**
 * Get the type spec of the instance.
 */
const TypeSpec& Move_TKF91Alignment::getTypeSpec( void ) const
{
    static TypeSpec type_spec = getClassTypeSpec();

    return type_spec;
}


/**
 * Print the name of the move and the variable it works on.
 */
void Move_TKF91Alignment::printValue(std::ostream &o) const
{

    o << "TKF91Alignment(";
    if ( x != NULL )
    {
        o << x->getName();
    }
    else
    {
        o << "?";
    }
    o << ")";
}


/**
 * Set a member variable from an argument.
 */
void Move_TKF91Alignment::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
{

    if ( name == "x" )
    {
        x = var;
    }
    else if ( name == "extension" )
    {
        extension = var;
    }
    else if ( name == "tune" )
    {
        tune = var;
    }
    else
    {
        Move::setConstParameter(name, var);
    }
}
