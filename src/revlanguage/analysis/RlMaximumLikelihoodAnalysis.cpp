#include <utility>
#include <memory>
#include "RevTypeUtilities.h"
#include <cstddef>
#include <ostream>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "MaximumLikelihoodAnalysis.h"
#include "Model.h"
#include "OptionRule.h"
#include "RealPos.h"
#include "RlMaximumLikelihoodAnalysis.h"
#include "RlModel.h"
#include "RlMonitor.h"
#include "RlMove.h"
#include "RlString.h"
#include "TypeSpec.h"
#include "WorkspaceVector.h"
#include "AbstractModelObject.h"
#include "Argument.h"
#include "DagNode.h"
#include "MemberProcedure.h"
#include "MethodTable.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlUtils.h"
#include "Workspace.h"
#include "WorkspaceToCoreWrapperObject.h"


using namespace RevLanguage;

MaximumLikelihoodAnalysis::MaximumLikelihoodAnalysis(void) : WorkspaceToCoreWrapperObject<RevBayesCore::MaximumLikelihoodAnalysis>( )
{
    
    initializeMethods();
    
}

MaximumLikelihoodAnalysis::MaximumLikelihoodAnalysis(RevBayesCore::MaximumLikelihoodAnalysis *m) : WorkspaceToCoreWrapperObject<RevBayesCore::MaximumLikelihoodAnalysis>( m )
{
    
    initializeMethods();
    
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
MaximumLikelihoodAnalysis* MaximumLikelihoodAnalysis::clone(void) const
{
    
    return new MaximumLikelihoodAnalysis(*this);
}


/* Map calls to member methods */
RevPtr<RevVariable> MaximumLikelihoodAnalysis::executeMethod(std::string const &name, const std::vector<Argument> &args, bool &found)
{
    
    if (name == "run")
    {
        found = true;
        
        // get the member with give index
        double e = valueForRevType<RealPos>(args[0].getVariable());
        
        value->run( e );
        
        return NULL;
    }
    else if (name == "variable")
    {
        found = true;
        
        // get the member with give index
        const std::string &n = valueForRevType<RlString>(args[0].getVariable());
        
        RevBayesCore::Model &m = value->getModel();
        
        // get the DAG nodes of the model
        std::vector<RevBayesCore::DagNode *> current_ordered_nodes = m.getOrderedStochasticNodes();
        
        for (size_t j = 0; j < current_ordered_nodes.size(); ++j)
        {
            RevBayesCore::DagNode *the_node = current_ordered_nodes[j];
            
            if ( the_node->getName() == n )
            {
                RevPtr<RevVariable>& tmp = Workspace::userWorkspace().getVariable( n );
                std::unique_ptr<RevObject> c(tmp->getRevObject().clone());
                dynamic_cast<AbstractModelObject*>( c.get() )->setDagNode( the_node );
                c->makeConstantValue();
                return new RevVariable( std::move(c) );
            }
            
        }
        
        return NULL;
    }
    
    return RevObject::executeMethod( name, args, found );
}


/** Get Rev type of object */
const std::string& MaximumLikelihoodAnalysis::getClassType(void)
{
    
    static std::string rev_type = "MaximumLikelihoodAnalysis";
    
    return rev_type;
}

/** Get class type spec describing type of object */
const TypeSpec& MaximumLikelihoodAnalysis::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( WorkspaceToCoreWrapperObject<RevBayesCore::MaximumLikelihoodAnalysis>::getClassTypeSpec() ) );
    
    return rev_type_spec;
}



/** Return member rules (no members) */
const MemberRules& MaximumLikelihoodAnalysis::getParameterRules(void) const
{
    
    static MemberRules memberRules;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        
        memberRules.push_back( std::make_shared<const ArgumentRule>("model"   , Model::getClassTypeSpec()                   , "The model graph.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("monitors", WorkspaceVector<Monitor>::getClassTypeSpec(), "The monitors used for this analysis.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>("moves"   , WorkspaceVector<Move>::getClassTypeSpec()   , "The moves used for this analysis.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        
        std::vector<std::string> options;
        options.push_back( "sequential" );
        options.push_back( "random" );
        options.push_back( "single" );
        
        memberRules.push_back( std::make_shared<const OptionRule>( "moveschedule", std::make_unique<RlString>("random") , options, "The strategy how the moves are used." ) );
        
        rules_set = true;
    }
    
    return memberRules;
}

/** Get type spec */
const TypeSpec& MaximumLikelihoodAnalysis::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


void MaximumLikelihoodAnalysis::initializeMethods()
{
    
    ArgumentRules* runArgRules = new ArgumentRules();
    runArgRules->push_back( std::make_shared<const ArgumentRule>( "epsilon", RealPos::getClassTypeSpec(), "The minimum improvement in the last interval.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RealPos>(0.001) ) );
    methods.addFunction( std::make_unique<MemberProcedure>("run", RlUtils::Void, runArgRules) );

    ArgumentRules* varArgRules = new ArgumentRules();
    varArgRules->push_back( std::make_shared<const ArgumentRule>( "name", RlString::getClassTypeSpec(), "The name of the variable.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("variable", AbstractModelObject::getClassTypeSpec(), varArgRules) );

    
}


/**
 * Print value
 */
void MaximumLikelihoodAnalysis::printValue(std::ostream &o) const
{
    
    o << "MaximumLikelihoodAnalysis";
}


/**
 * Set a member variable
 */
void MaximumLikelihoodAnalysis::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
{
    
    if ( name == "model")
    {
        model = var;
    }
    else if ( name == "moves")
    {
        moves = var;
    }
    else if ( name == "monitors")
    {
        monitors = var;
    }
    else if ( name == "moveschedule")
    {
        moveschedule = var;
    }
    else
    {
        WorkspaceToCoreWrapperObject<RevBayesCore::MaximumLikelihoodAnalysis>::setConstParameter(name, var);
    }
    
}
