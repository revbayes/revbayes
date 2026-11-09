#include <memory>
//
//  Mntr_CharacterHistorySummary.cpp
//  revbayes-proj
//
//  Created by Michael Landis on 12/3/18.
//  Copyright © 2018 Michael Landis. All rights reserved.
//


#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <cstddef>
#include <ostream>
#include <set>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "CharacterHistorySummaryMonitor.h"
#include "Mntr_CharacterHistorySummary.h"
#include "ModelVector.h"
#include "OptionRule.h"
#include "IntegerPos.h"
#include "RevObject.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlString.h"
#include "RlTimeTree.h"
#include "TypeSpec.h"
#include "Monitor.h"
#include "RbBoolean.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlBoolean.h"
#include "StochasticNode.h"
#include "Real.h" // IWYU pragma: keep
#include "StandardState.h" // IWYU pragma: keep

namespace RevBayesCore { class AbstractHomologousDiscreteCharacterData; }
namespace RevBayesCore { class Tree; }
namespace RevBayesCore { template <class valueType> class RbVector; }
namespace RevBayesCore { template <class valueType> class TypedDagNode; }

using namespace RevLanguage;

Mntr_CharacterHistorySummary::Mntr_CharacterHistorySummary(void) : FileMonitor() {
    
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Mntr_CharacterHistorySummary* Mntr_CharacterHistorySummary::clone(void) const {
    
    return new Mntr_CharacterHistorySummary(*this);
}


void Mntr_CharacterHistorySummary::constructInternalObject( void ) {
    // we free the memory first
    delete value;
    
    // now allocate a new sliding move
    const std::string& fn = valueForRevType<RlString>(filename);
    const std::string& sep = valueForRevType<RlString>(separator);
    unsigned int g = (int)valueForRevType<IntegerPos>(printgen);
    
    RevBayesCore::TypedDagNode<RevBayesCore::Tree> *t = dagNodeForRevType<TimeTree>(tree);
    
    RevBayesCore::TypedDagNode<RevBayesCore::AbstractHomologousDiscreteCharacterData>* ctmc_tdn   = dagNodeForRevType<RevLanguage::AbstractHomologousDiscreteCharacterData>(ctmc);
    RevBayesCore::StochasticNode<RevBayesCore::AbstractHomologousDiscreteCharacterData>* ctmc_sn  = cast_to_derived<RevBayesCore::StochasticNode<RevBayesCore::AbstractHomologousDiscreteCharacterData>* >(ctmc_tdn);
    
    bool pp = valueForRevType<RlBoolean>(posterior);
    bool l = valueForRevType<RlBoolean>(likelihood);
    bool pr = valueForRevType<RlBoolean>(prior);
    //    bool sc = static_cast<const RlBoolean &>( counts->getRevObject() ).getValue();
    //    bool se = static_cast<const RlBoolean &>( events->getRevObject() ).getValue();
    bool sm = true; // show metadata disabled for now
    bool ap = false; //static_cast<const RlBoolean &>( append->getRevObject() ).getValue();
    
    
    std::string ms = valueForRevType<RlString>(style);
    bool sc = false;
    if (ms == "counts")
        sc = true;
    bool se = !sc;
    
    std::string mt = valueForRevType<RlString>(type);
//    if (mt == "std")
//        ; // value = XXXXXX
//    else if (mt == "biogeo")
    value = new RevBayesCore::CharacterHistorySummaryMonitor<RevBayesCore::StandardState>(ctmc_sn, t, size_t(g), fn, sep, pp, l, pr, ap, sm, sc, se);
}


/** Get class name of object */
const std::string& Mntr_CharacterHistorySummary::getClassType(void) {
    
    static std::string revClassType = "Mntr_CharacterHistorySummary";
    
    return revClassType;
}

/** Get class type spec describing type of object */
const TypeSpec& Mntr_CharacterHistorySummary::getClassTypeSpec(void)
{
    
    static TypeSpec revClassTypeSpec = TypeSpec( getClassType(), new TypeSpec( Monitor::getClassTypeSpec() ) );
    
    return revClassTypeSpec;
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Mntr_CharacterHistorySummary::getMonitorName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "CharacterHistorySummary";
    
    return c_name;
}


/** Return member rules (no members) */
const MemberRules& Mntr_CharacterHistorySummary::getParameterRules(void) const
{
    
    static MemberRules memberRules;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        
        memberRules.push_back( std::make_shared<const ArgumentRule>("ctmc"      , AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("tree"      , TimeTree::getClassTypeSpec(), "", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("printgen"  , IntegerPos::getClassTypeSpec(), "", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<IntegerPos>(1) ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("posterior" , RlBoolean::getClassTypeSpec(), "", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("likelihood", RlBoolean::getClassTypeSpec(), "", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("prior"     , RlBoolean::getClassTypeSpec(), "", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        
        std::vector<std::string> options_style;
        options_style.push_back( "events" );
        options_style.push_back( "counts" );
        memberRules.push_back( std::make_shared<const OptionRule>( "style", std::make_unique<RlString>("events") , options_style, "" ) );
        
        
        std::vector<std::string> options;
        options.push_back( "biogeo" );
        memberRules.push_back( std::make_shared<const OptionRule>( "type", std::make_unique<RlString>("biogeo") , options, "" ) );
        
        // add the rules from the base class
        const MemberRules &parentRules = FileMonitor::getParameterRules();
        memberRules.insert(memberRules.end(), parentRules.begin(), parentRules.end());
        
        rules_set = true;
    }
    
    return memberRules;
}

/** Get type spec */
const TypeSpec& Mntr_CharacterHistorySummary::getTypeSpec( void ) const {
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Get type spec */
void Mntr_CharacterHistorySummary::printValue(std::ostream &o) const {
    
    o << "Mntr_CharacterHistorySummary";
}


/** Set a member variable */
void Mntr_CharacterHistorySummary::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var) {
    
    if ( name == "tree" )
    {
        tree = var;
    }
    else if ( name == "ctmc" )
    {
        ctmc = var;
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
    else if ( name == "type" )
    {
        type = var;
    }
    else if ( name == "style" )
    {
        style = var;
    }
    else
    {
        FileMonitor::setConstParameter(name, var);
    }
}
