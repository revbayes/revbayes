#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "OptionRule.h"
#include "Func_ancestralStateTree.h"
#include "JointAncestralStateTrace.h"
#include "NexusWriter.h"
#include "Probability.h"
#include "RbException.h"
#include "RevNullObject.h"
#include "RlString.h"
#include "RlTraceTree.h"
#include "RlAncestralStateTrace.h"
#include "WorkspaceVector.h"
#include "Argument.h"
#include "ArgumentRules.h"
#include "Clade.h"
#include "Integer.h"
#include "RbBoolean.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlBoolean.h"
#include "RlFunction.h"
#include "RlTree.h"
#include "Taxon.h"
#include "TopologyNode.h"
#include "Trace.h"
#include "TraceTree.h"
#include "Tree.h"
#include "TypeSpec.h"
#include "TypedDagNode.h"
#include "WorkspaceToCoreWrapperObject.h"


using namespace RevLanguage;

/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Func_ancestralStateTree* Func_ancestralStateTree::clone( void ) const
{
    
    return new Func_ancestralStateTree( *this );
}


/** Execute function */
RevPtr<RevVariable> Func_ancestralStateTree::execute( void )
{
    
    // get the input tree
    const RevBayesCore::TypedDagNode<RevBayesCore::Tree> *tree_node = dagNodeForRevType<Tree>(this->args[0].getVariable());
    
    // get vector of ancestral state traces
    const WorkspaceVector<AncestralStateTrace>& ast_vector = objectForRevType<WorkspaceVector<AncestralStateTrace>>(args[1].getVariable());
    std::vector<RevBayesCore::AncestralStateTrace> ancestralstate_traces;
    for (int i = 0; i < ast_vector.size(); ++i)
    {
        ancestralstate_traces.push_back( ast_vector[i].getValue() );
    }
    
    
    
    // make a new tree summary object
    RevBayesCore::TraceTree tree_trace;

    if (args[2].getVariable()->getRevObject() != RevNullObject::getInstance())
    {
        // Read the optional trace only after checking that it was supplied.
        tree_trace = valueForRevType<TraceTree>(args[2].getVariable());
    }
    
    // should we annotate start states?
    bool start_states = valueForRevType<RlBoolean>(args[3].getVariable());
    
    // get the filename
    const std::string& filename = valueForRevType<RlString>(args[4].getVariable());
    
    int burnin = 0;

    RevObject& b = args[5].getVariable()->getRevObject();
    if ( b.isType( Integer::getClassTypeSpec() ) )
    {
        burnin = (int)cast_to_derived<const Integer &>(b).getValue();
    }
    else
    {
        double burninFrac = cast_to_derived<const Probability &>(b).getValue();
        burnin = int( floor( ancestralstate_traces[0].size() * burninFrac ) );
    }

    std::string summary_stat = valueForRevType<RlString>(args[6].getVariable());
    

    std::string reconstruction = valueForRevType<RlString>(args[7].getVariable());
    bool conditional = false;
    if ( reconstruction == "conditional" )
    {
        conditional = true;
    }
    if ( reconstruction == "joint" )
    {
        throw RbException("Joint ancestral state summaries are not yet implemented. Coming soon!");
    }
    
    int site = (int)valueForRevType<Integer>(args[8].getVariable());
    if ( site == 0 )
    {
        throw RbException("In Rev we index using a base '1'. That means, the first site has position '1'. You entered '0' for the site index.");
    }
    --site;
    
    bool verbose = valueForRevType<RlBoolean>(args[9].getVariable());
    
    // get the tree with ancestral states
    RevBayesCore::JointAncestralStateTrace joint_trace(ancestralstate_traces, tree_trace);
    joint_trace.setBurnin(burnin);

    RevBayesCore::Tree* tree;
    if (start_states)
    {
        size_t num_states = 3;
        num_states = valueForRevType<Natural>(args[10].getVariable());
        tree = joint_trace.cladoAncestralStateTree2(tree_node->getValue(), summary_stat, num_states, site, conditional, false, verbose);
    }
    else
    {
        size_t num_states = 3;
        num_states = valueForRevType<Natural>(args[10].getVariable());

        tree = joint_trace.ancestralStateTree(tree_node->getValue(), summary_stat, num_states, site, conditional, false, verbose);
    }
    
    // return the tree
    if ( filename != "" )
    {
        
        RevBayesCore::NexusWriter writer(filename);
        writer.openStream(false);
        
        std::vector<RevBayesCore::Taxon> taxa;
        tree->getRoot().getTaxa(taxa);
        RevBayesCore::Clade c( taxa );
        writer.writeNexusBlock(c);
        
        writer.writeNexusBlock(*tree);
        
        writer.closeStream();
        
    }
    
    return new RevVariable( std::make_unique<Tree>(tree) );
}



/** Get argument rules */
const ArgumentRules& Func_ancestralStateTree::getArgumentRules( void ) const
{
    
    static ArgumentRules argumentRules = ArgumentRules();
    static bool rules_set = false;
    
    if (!rules_set)
    {
        
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "tree", Tree::getClassTypeSpec(), "The input tree to summarize ancestral states over.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "ancestral_state_trace_vector", WorkspaceVector<AncestralStateTrace>::getClassTypeSpec(), "A vector of ancestral state traces.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "tree_trace", TraceTree::getClassTypeSpec(), "A trace of tree samples.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, nullptr ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "include_start_states", RlBoolean::getClassTypeSpec(), "Annotate start states as well as end states for each branch. Only applicable for cladogenetic processes.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "file"     , RlString::getClassTypeSpec() , "The name of the file to store the annotated tree.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        std::vector<TypeSpec> burninTypes;
        burninTypes.push_back( Probability::getClassTypeSpec() );
        burninTypes.push_back( Integer::getClassTypeSpec() );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "burnin"   , burninTypes  , "The fraction/number of samples to discard as burnin.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.25) ) );
        std::vector<std::string> summary_stats;
        summary_stats.push_back( "MAP" );
        summary_stats.push_back( "mean" );
        argumentRules.push_back( std::make_shared<const OptionRule>( "summary_statistic", std::make_unique<RlString>("MAP") , summary_stats, "The statistic used to summarize ancestral states. 'MAP' displays the 3 states with highest posterior probabilities. 'mean' displays the mean value and 95% CI." ) );

        std::vector<std::string> reconstruction;
        reconstruction.push_back( "conditional" );
        reconstruction.push_back( "joint" );
        reconstruction.push_back( "marginal" );
        argumentRules.push_back( std::make_shared<const OptionRule>( "reconstruction", std::make_unique<RlString>("marginal") , reconstruction, "'joint' and 'conditional' should only be used to summarize ancestral states sampled from the joint distribution. 'marginal' can be used for states sampled from the joint or marginal distribution." ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "site"     , Integer::getClassTypeSpec()  , "The character site to be summarized.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Integer>(1) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "verbose"   , RlBoolean::getClassTypeSpec()  , "Printing verbose output", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "nStates"   , Natural::getClassTypeSpec()  , "The number of states for which we compute the posterior probability. By default it will be the best three.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(3) ) );

        rules_set = true;
    }
    
    return argumentRules;
}


/** Get Rev type of object */
const std::string& Func_ancestralStateTree::getClassType(void)
{
    
    static std::string rev_type = "Func_ancestralStateTree";
    
    return rev_type;
}


/** Get class type spec describing type of object */
const TypeSpec& Func_ancestralStateTree::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Function::getClassTypeSpec() ) );
    
    return rev_type_spec;
}


/**
 * Get the primary Rev name for this function.
 */
std::string Func_ancestralStateTree::getFunctionName( void ) const
{
    // create a name variable that is the same for all instance of this class
    std::string f_name = "ancestralStateTree";
    
    return f_name;
}


/** Get type spec */
const TypeSpec& Func_ancestralStateTree::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Get return type */
const TypeSpec& Func_ancestralStateTree::getReturnType( void ) const
{
    
    static TypeSpec return_typeSpec = Tree::getClassTypeSpec();
    return return_typeSpec;
}

