#include <memory>
//
//  Mntr_StochasticCharacterMapping.cpp
//  RevBayes_development_branch
//
//  Created by will freyman on 12/13/16.
//  Copyright (c) 2016 will freyman. All rights reserved.
//

#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include "Mntr_StochasticCharacterMapping.h"

#include <cstddef>
#include <string>

#include "ArgumentRule.h"
#include "IntegerPos.h"
#include "RbException.h"
#include "RevObject.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlTimeTree.h"
#include "RlString.h"
#include "StateDependentSpeciationExtinctionProcess.h"
#include "TypeSpec.h"
#include "ArgumentRules.h"
#include "DiscreteTaxonData.h"
#include "Monitor.h"
#include "RbBoolean.h"
#include "RlBoolean.h"
#include "RlTree.h"
#include "StochasticCharacterMappingMonitor.h"
#include "StochasticNode.h"
#include "TypedDistribution.h"
#include "CharTypeApply.h"

namespace RevBayesCore { class AbstractHomologousDiscreteCharacterData; }
namespace RevBayesCore { class Tree; }
namespace RevBayesCore { template <class valueType> class TypedDagNode; }


using namespace RevLanguage;


Mntr_StochasticCharacterMapping::Mntr_StochasticCharacterMapping(void) : FileMonitor()
{

}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Mntr_StochasticCharacterMapping* Mntr_StochasticCharacterMapping::clone(void) const
{

    return new Mntr_StochasticCharacterMapping(*this);
}


void Mntr_StochasticCharacterMapping::constructInternalObject( void )
{
    namespace Core = RevBayesCore;

    const std::string& file_name      = valueForRevType<RlString>(filename);
    bool               is             = valueForRevType<RlBoolean>(include_simmap);
    bool               sd             = valueForRevType<RlBoolean>(use_simmap_default);
    const std::string& sep            = valueForRevType<RlString>(separator);
    unsigned int       print_gen      = (int)valueForRevType<IntegerPos>(printgen);
    bool               app            = valueForRevType<RlBoolean>(append);
    bool               wv             = valueForRevType<RlBoolean>(version);
    size_t             idx            = (size_t)valueForRevType<Natural>(index);


    Core::TypedDagNode<Core::AbstractHomologousDiscreteCharacterData>* ctmc_tdn = NULL;
    Core::StochasticNode<Core::AbstractHomologousDiscreteCharacterData>* ctmc_sn = NULL;

    Core::TypedDagNode<Core::Tree>* cdbdp_tdn = NULL;
    Core::StochasticNode<Core::Tree>* cdbdp_sn = NULL;

    Core::TypedDagNode<Core::Tree>* glhbdsp_tdn = NULL;
    Core::StochasticNode<Core::Tree>* glhbdsp_sn = NULL;

    if ( ctmc->getRevObject().isModelObject() )
    {
        ctmc_tdn = dagNodeForRevType<RevLanguage::AbstractHomologousDiscreteCharacterData>(ctmc);
        ctmc_sn  = cast_to_derived<Core::StochasticNode<Core::AbstractHomologousDiscreteCharacterData>* >(ctmc_tdn);
    }
    else if ( cdbdp->getRevObject().isModelObject() )
    {
        cdbdp_tdn = dagNodeForRevType<RevLanguage::Tree>(cdbdp);
        cdbdp_sn  = cast_to_derived<Core::StochasticNode<Core::Tree>* >( cdbdp_tdn );

        Core::StateDependentSpeciationExtinctionProcess *sse_process = NULL;
        sse_process = dynamic_cast<Core::StateDependentSpeciationExtinctionProcess*>( &cdbdp_sn->getDistribution() );
        sse_process->setSampleCharacterHistory( true );
    }
    else if ( glhbdsp->getRevObject().isModelObject() )
    {
    	glhbdsp_tdn = dagNodeForRevType<RevLanguage::Tree>(glhbdsp);
    	glhbdsp_sn  = cast_to_derived<Core::StochasticNode<Core::Tree>* >( glhbdsp_tdn );
    }
    else
    {
        throw RbException("mnStochasticCharacterMap requires either a CTMC or a character-dependent birth death process (CDBDP).");
    }


    std::string model_type = "";
    std::string data_type = "";
    if ( ctmc->getRevObject().isModelObject() ) {
        model_type = "ctmc";
        data_type = ctmc_sn->getValue().getDataType();
    }
    else if ( cdbdp->getRevObject().isModelObject() )
    {
        model_type = "cdbdp";
        data_type = "NaturalNumbers";
    }
    else
    {
        model_type = "glhbdsp";
        data_type = "NaturalNumbers";
    }

    auto make_monitor = [&]<typename T>()
    {
        delete value;
        if ( model_type == "ctmc" )
        {
            auto m = new Core::StochasticCharacterMappingMonitor<T>( ctmc_sn, (std::uint64_t)print_gen, file_name, is, sd, sep, idx - 1 );
            m->setAppend( app );
            m->setPrintVersion( wv );

            value = m;
        }
        else if ( model_type == "cdbdp" )
        {
            auto m = new Core::StochasticCharacterMappingMonitor<T>( cdbdp_sn, (std::uint64_t)print_gen, file_name, is, sd, sep );
            m->setAppend( app );
            m->setPrintVersion( wv );
            
            value = m;
        }
        else if ( model_type == "glhbdsp" )
        {
            auto m = new Core::StochasticCharacterMappingMonitor<T>( glhbdsp_sn, (std::uint64_t)print_gen, file_name, is, sd, sep );
            m->setAppend( app );
            m->setPrintVersion( wv );

            value = m;
        }
    };

    apply_to_character_type(make_monitor, data_type);
}


/** Get Rev type of object */
const std::string& Mntr_StochasticCharacterMapping::getClassType(void)
{

    static std::string revType = "Mntr_StochasticCharacterMap";

    return revType;

}


/** Get class type spec describing type of object */
const TypeSpec& Mntr_StochasticCharacterMapping::getClassTypeSpec(void)
{

    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Monitor::getClassTypeSpec() ) );

    return rev_type_spec;

}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Mntr_StochasticCharacterMapping::getMonitorName( void ) const
{

    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "StochasticCharacterMap";

    return c_name;

}


/** Return member rules (no members) */
const MemberRules& Mntr_StochasticCharacterMapping::getParameterRules(void) const
{

    static MemberRules monitor_rules;
    static bool rules_set = false;

    if ( !rules_set )
    {
        monitor_rules.push_back( std::make_shared<const ArgumentRule>("ctmc"           , AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "The continuous-time Markov process to monitor.", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY, nullptr ) );
        monitor_rules.push_back( std::make_shared<const ArgumentRule>("cdbdp"          , TimeTree::getClassTypeSpec(),  "The character dependent birth-death process to monitor.",                      ArgumentRule::BY_REFERENCE, ArgumentRule::ANY, nullptr ) );
        monitor_rules.push_back( std::make_shared<const ArgumentRule>("glhbdsp"        , TimeTree::getClassTypeSpec(),  "The lineage-heterogeneous birth-death process to monitor.",                      ArgumentRule::BY_REFERENCE, ArgumentRule::ANY, nullptr ) );
        monitor_rules.push_back( std::make_shared<const ArgumentRule>("include_simmap" , RlBoolean::getClassTypeSpec(), "Should we log SIMMAP/phytools compatible newick strings? True by default.",    ArgumentRule::BY_VALUE,     ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        monitor_rules.push_back( std::make_shared<const ArgumentRule>("use_simmap_default" , RlBoolean::getClassTypeSpec(), "Should we use the default SIMMAP/phytools event ordering (i.e., young/left -> old/right)? True by default.",    ArgumentRule::BY_VALUE,     ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        monitor_rules.push_back( std::make_shared<const ArgumentRule>("index"          , Natural::getClassTypeSpec(), "The index of the character to be monitored.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(1) ) );

        // add the rules from the base class
        const MemberRules &parentRules = FileMonitor::getParameterRules();
        monitor_rules.insert(monitor_rules.end(), parentRules.begin(), parentRules.end());

        rules_set = true;
    }

    return monitor_rules;

}


/** Get type spec */
const TypeSpec& Mntr_StochasticCharacterMapping::getTypeSpec( void ) const
{

    static TypeSpec type_spec = getClassTypeSpec();

    return type_spec;

}


/** Get type spec */
void Mntr_StochasticCharacterMapping::printValue(std::ostream &o) const
{

    o << "Mntr_StochasticCharacterMap";

}


/** Set a member variable */
void Mntr_StochasticCharacterMapping::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
{

    if ( name == "cdbdp" )
    {
        cdbdp = var;
    }
    else if ( name == "glhbdsp" )
    {
    	glhbdsp = var;
    }
    else if ( name == "ctmc" )
    {
        ctmc = var;
    }
    else if ( name == "include_simmap" )
    {
        include_simmap = var;
    }
    else if ( name == "use_simmap_default" )
    {
        use_simmap_default = var;
    }
    else if ( name == "index" )
    {
        index = var;
    }
    else
    {
        FileMonitor::setConstParameter(name, var);
    }

}
