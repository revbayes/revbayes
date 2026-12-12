#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include "Mntr_JointConditionalAncestralState.h"

#include <cstddef>
#include <string>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "IntegerPos.h"
#include "RbException.h"
#include "RevObject.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlTimeTree.h"
#include "RlString.h"
#include "TypeSpec.h"
#include "NaturalNumbersState.h"
#include "DnaState.h"
#include "StandardState.h"
#include "AminoAcidState.h"
#include "PoMoState.h"
#include "AbstractHomologousDiscreteCharacterData.h"
#include "DiscreteTaxonData.h"
#include "JointConditionalAncestralStateMonitor.h"
#include "Monitor.h"
#include "RbBoolean.h"
#include "RlBoolean.h"
#include "RlTree.h"
#include "StochasticNode.h"
#include "CharTypeApply.h" // for apply_to_character_type( )

namespace RevBayesCore { class Tree; }
namespace RevBayesCore { template <class valueType> class TypedDagNode; }

using namespace RevLanguage;

Mntr_JointConditionalAncestralState::Mntr_JointConditionalAncestralState(void) : FileMonitor()
{
    
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Mntr_JointConditionalAncestralState* Mntr_JointConditionalAncestralState::clone(void) const
{
    
    return new Mntr_JointConditionalAncestralState(*this);
}


void Mntr_JointConditionalAncestralState::constructInternalObject( void )
{
    namespace Core = RevBayesCore;

    const std::string&              fn      = valueForRevType<RlString>(filename);
    const std::string&              sep     = valueForRevType<RlString>(separator);
    unsigned int                    g       = (int)valueForRevType<IntegerPos>(printgen);
    Core::TypedDagNode<Core::Tree>* t = dagNodeForRevType<Tree>(tree);
    
    bool                            ap      = valueForRevType<RlBoolean>(append);
    bool                            wt      = valueForRevType<RlBoolean>(withTips);
    bool                            wss     = valueForRevType<RlBoolean>(withStartStates);
    bool                            wv      = valueForRevType<RlBoolean>(version);
    std::string                     character_type = valueForRevType<RlString>(monitorType);
    

    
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
        
        if ( ctmc_sn->getValue().getDataType() != character_type )
        {
            throw RbException("mnJointConditionalAncestralStateMonitor requires the CTMC to be of same type as the specified character.");
        }
    }
    else if ( cdbdp->getRevObject().isModelObject() )
    {
        cdbdp_tdn = dagNodeForRevType<RevLanguage::Tree>(cdbdp);
        cdbdp_sn  = cast_to_derived<Core::StochasticNode<Core::Tree>* >( cdbdp_tdn );
    }
    else if ( glhbdsp->getRevObject().isModelObject() )
    {
    	glhbdsp_tdn = dagNodeForRevType<RevLanguage::Tree>(glhbdsp);
    	glhbdsp_sn  = cast_to_derived<Core::StochasticNode<Core::Tree>* >( glhbdsp_tdn );
    }
    else
    {
        throw RbException("mnJointConditionalAncestralStateMonitor requires either a CTMC or a character-dependent birth death process (CDBDP).");
    }

    delete value;

    auto make_monitor = [&]<typename T>()
    {
        Core::JointConditionalAncestralStateMonitor<T> *m;
        if ( ctmc->getRevObject().isModelObject() )
        {
            m = new Core::JointConditionalAncestralStateMonitor<T>(t, ctmc_sn, (std::uint64_t)g, fn, sep, wt, wss);
        }
        else if ( cdbdp->getRevObject().isModelObject() )
        {
            m = new Core::JointConditionalAncestralStateMonitor<T>(cdbdp_sn, (std::uint64_t)g, fn, sep, wt, wss);
        }
        else
        {
            m = new Core::JointConditionalAncestralStateMonitor<T>(glhbdsp_sn, (std::uint64_t)g, fn, sep, wt, wss);
        }
        m->setAppend( ap );
        m->setPrintVersion(wv);
        value = m;
    };

    apply_to_character_type(make_monitor, character_type);
}


/** Get Rev type of object */
const std::string& Mntr_JointConditionalAncestralState::getClassType(void)
{
    
    static std::string rev_type = "Mntr_JointConditionalAncestralState";
    
    return rev_type;
}


/** Get class type spec describing type of object */
const TypeSpec& Mntr_JointConditionalAncestralState::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Monitor::getClassTypeSpec() ) );
    
    return rev_type_spec;
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Mntr_JointConditionalAncestralState::getMonitorName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "JointConditionalAncestralState";
    
    return c_name;
}


/** Return member rules (no members) */
const MemberRules& Mntr_JointConditionalAncestralState::getParameterRules(void) const
{
    
    static MemberRules memberRules;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        memberRules.push_back( std::make_shared<const ArgumentRule>("tree"           , Tree::getClassTypeSpec() , "", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("ctmc"           , AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY, nullptr ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("cdbdp"          , TimeTree::getClassTypeSpec(), "", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY, nullptr ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("glhbdsp"        , TimeTree::getClassTypeSpec(), "", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY, nullptr ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("type"           , RlString::getClassTypeSpec() , "", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("withTips"       , RlBoolean::getClassTypeSpec(), "", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("withStartStates", RlBoolean::getClassTypeSpec(), "", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );

        // add the rules from the base class
        const MemberRules &parentRules = FileMonitor::getParameterRules();
        memberRules.insert(memberRules.end(), parentRules.begin(), parentRules.end());

        rules_set = true;
    }
    
    return memberRules;
}

/** Get type spec */
const TypeSpec& Mntr_JointConditionalAncestralState::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Get type spec */
void Mntr_JointConditionalAncestralState::printValue(std::ostream &o) const
{
    
    o << "Mntr_JointConditionalAncestralState";
}


/** Set a member variable */
void Mntr_JointConditionalAncestralState::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
{
    
    if ( name == "tree" )
    {
        tree = var;
    }
    else if ( name == "type" )
    {
        monitorType = var;
    }
    else if ( name == "ctmc" )
    {
        ctmc = var;
    }
    else if ( name == "cdbdp" )
    {
        cdbdp = var;
    }
    else if ( name == "glhbdsp" )
    {
    	glhbdsp = var;
    }
    else if ( name == "withTips" )
    {
        withTips = var;
    }
    else if ( name == "withStartStates" )
    {
        withStartStates = var;
    }
    else
    {
        FileMonitor::setConstParameter(name, var);
    }
    
}
