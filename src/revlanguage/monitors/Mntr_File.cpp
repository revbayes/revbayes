#include <memory>

#include "RevTypeUtilities.h"
#include <algorithm>
#include <string>
#include <ostream>
#include <vector>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "Ellipsis.h"
#include "VariableMonitor.h"
#include "Mntr_File.h"
#include "IntegerPos.h"
#include "RevObject.h"
#include "RlString.h"
#include "TypeSpec.h"
#include "Monitor.h"
#include "RbBoolean.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlBoolean.h"
#include "RlMonitor.h"

namespace RevBayesCore { class DagNode; }

using namespace RevLanguage;

Mntr_File::Mntr_File(void) : FileMonitor() {
    
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Mntr_File* Mntr_File::clone(void) const
{
    
	return new Mntr_File(*this);
}


void Mntr_File::constructInternalObject( void )
{
    // we free the memory first
    delete value;
    
    // now allocate a new sliding move
    const std::string& fn  = valueForRevType<RlString>(filename);
    const std::string& sep = valueForRevType<RlString>(separator);
    const std::string& fmt = valueForRevType<RlString>(format);
    unsigned int g = (int)valueForRevType<IntegerPos>(printgen);
    
    // sort, remove duplicates, the create monitor vector
    vars.erase( unique( vars.begin(), vars.end() ), vars.end() );
    sort( vars.begin(), vars.end(), compareVarNames );
    std::vector<RevBayesCore::DagNode *> n;
    for (std::vector<RevPtr<const RevVariable> >::iterator i = vars.begin(); i != vars.end(); ++i)
    {
        RevBayesCore::DagNode* node = (*i)->getRevObject().getDagNode();
        n.push_back( node );
    }
    bool pp = valueForRevType<RlBoolean>(posterior);
    bool l = valueForRevType<RlBoolean>(likelihood);
    bool pr = valueForRevType<RlBoolean>(prior);
    bool app = valueForRevType<RlBoolean>(append);
    bool wv = valueForRevType<RlBoolean>(version);

    SampleFormat Format = (fmt == "json") ? SampleFormat(JSONFormat()) : SampleFormat(SeparatorFormat(sep));
    value = new RevBayesCore::VariableMonitor(n, (std::uint64_t)g, fn, Format, pp, l, pr, app, wv);
}

/** Get Rev type of object */
const std::string& Mntr_File::getClassType(void)
{
    
    static std::string rev_type = "Mntr_File";
    
	return rev_type; 
}

/** Get class type spec describing type of object */
const TypeSpec& Mntr_File::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Monitor::getClassTypeSpec() ) );
    
	return rev_type_spec; 
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Mntr_File::getMonitorName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "File";
    
    return c_name;
}


/** Return member rules (no members) */
const MemberRules& Mntr_File::getParameterRules(void) const
{
    
    static MemberRules memberRules;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        memberRules.push_back( std::make_shared<const Ellipsis>( "Variables to monitor.", RevObject::getClassTypeSpec() ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("posterior" , RlBoolean::getClassTypeSpec(), "Should we print the posterior probability as well?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("likelihood", RlBoolean::getClassTypeSpec(), "Should we print the likelihood as well?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("prior"     , RlBoolean::getClassTypeSpec(), "Should we print the prior probability as well?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("format"    , RlString::getClassTypeSpec(),  "Output format", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlString>("separator") ) );

        // add the rules from the base class
        const MemberRules &parentRules = FileMonitor::getParameterRules();
        memberRules.insert(memberRules.end(), parentRules.begin(), parentRules.end());

        rules_set = true;
    }
    
    return memberRules;
}

/** Get type spec */
const TypeSpec& Mntr_File::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Get type spec */
void Mntr_File::printValue(std::ostream &o) const {
    
    o << "Mntr_File";
}


/** Set a member variable */
void Mntr_File::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var) {
    
    if ( name == "" )
    {
        vars.push_back( var );
    }
    else if ( name == "prior" )
    {
        prior = var;
    }
    else if ( name == "posterior" )
    {
        posterior = var;
    }
    else if ( name == "likelihood" )
    {
        likelihood = var;
    }
    else if ( name == "format" )
    {
        format = var;
    }
    else
    {
        FileMonitor::setConstParameter(name, var);
    }
}
