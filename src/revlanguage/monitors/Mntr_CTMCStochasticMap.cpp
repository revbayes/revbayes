#include "Mntr_CTMCStochasticMap.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>

#include "AbstractHomologousDiscreteCharacterData.h"
#include "CTMCStochasticMapMonitor.h"
#include "CharTypeApply.h"
#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "IntegerPos.h"
#include "Monitor.h"
#include "RevObject.h"
#include "RevTypeUtilities.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlBoolean.h"
#include "RlString.h"
#include "TypeSpec.h"
#include "TypeUtilities.h"
#include "TypedDagNode.h"

using namespace RevLanguage;


Mntr_CTMCStochasticMap::Mntr_CTMCStochasticMap(void) : FileMonitor()
{

}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Mntr_CTMCStochasticMap* Mntr_CTMCStochasticMap::clone(void) const
{

    return new Mntr_CTMCStochasticMap(*this);
}


/**
 * Create the internal monitor object from the arguments.
 */
void Mntr_CTMCStochasticMap::constructInternalObject(void)
{

    const std::string&  fn  = valueForRevType<RlString>(filename);
    const std::string&  sep = valueForRevType<RlString>(separator);
    unsigned int        g   = (int)valueForRevType<IntegerPos>(printgen);
    bool                ap  = valueForRevType<RlBoolean>(append);
    bool                wv  = valueForRevType<RlBoolean>(version);

    RevBayesCore::TypedDagNode<RevBayesCore::AbstractHomologousDiscreteCharacterData>* node = dagNodeForRevType<RevLanguage::AbstractHomologousDiscreteCharacterData>(ctmc);

    // the monitor is made for the type of the characters
    const std::string data_type = node->getValue().getDataType();

    auto make_monitor = [&]<typename T>()
    {
        delete value;
        auto m = new RevBayesCore::CTMCStochasticMapMonitor<T>(node, (std::uint64_t)g, fn, sep);
        m->setAppend( ap );
        m->setPrintVersion( wv );
        value = m;
    };

    apply_to_character_type(make_monitor, data_type);
}


/** Get Rev type of object */
const std::string& Mntr_CTMCStochasticMap::getClassType(void)
{

    static std::string rev_type = "Mntr_CTMCStochasticMap";

    return rev_type;
}


/** Get class type spec describing type of object */
const TypeSpec& Mntr_CTMCStochasticMap::getClassTypeSpec(void)
{

    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Monitor::getClassTypeSpec() ) );

    return rev_type_spec;
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Mntr_CTMCStochasticMap::getMonitorName(void) const
{

    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "CTMCStochasticMap";

    return c_name;
}


/** Return member rules */
const MemberRules& Mntr_CTMCStochasticMap::getParameterRules(void) const
{

    static MemberRules member_rules;
    static bool rules_set = false;

    if ( !rules_set )
    {
        member_rules.push_back( std::make_shared<const ArgumentRule>( "ctmc", AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "The alignment: a variable with the distribution dnPhyloCTMC.", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY ) );

        // add the rules from the base class
        const MemberRules& parent_rules = FileMonitor::getParameterRules();
        member_rules.insert(member_rules.end(), parent_rules.begin(), parent_rules.end());

        rules_set = true;
    }

    return member_rules;
}


/** Get type spec */
const TypeSpec& Mntr_CTMCStochasticMap::getTypeSpec(void) const
{

    static TypeSpec type_spec = getClassTypeSpec();

    return type_spec;
}


/** Print value for user */
void Mntr_CTMCStochasticMap::printValue(std::ostream &o) const
{

    o << "Mntr_CTMCStochasticMap";
}


/** Set a member variable */
void Mntr_CTMCStochasticMap::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
{

    if ( name == "ctmc" )
    {
        ctmc = var;
    }
    else
    {
        FileMonitor::setConstParameter(name, var);
    }
}
