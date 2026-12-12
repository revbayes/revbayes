#include <utility>
#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "Func_mapTree.h"
#include "NexusWriter.h"
#include "Probability.h"
#include "RlBranchLengthTree.h"
#include "RlString.h"
#include "RlTimeTree.h"
#include "RlTraceTree.h"
#include "Argument.h"
#include "ArgumentRules.h"
#include "Clade.h"
#include "RbBoolean.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlBoolean.h"
#include "RlFunction.h"
#include "RlTree.h"
#include "Taxon.h"
#include "TopologyNode.h"
#include "TraceTree.h"
#include "Tree.h"
#include "TreeSummary.h"
#include "TypeSpec.h"
#include "WorkspaceVector.h"


using namespace RevLanguage;


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Func_mapTree* Func_mapTree::clone( void ) const
{
    
    return new Func_mapTree( *this );
}


/** Execute function */
RevPtr<RevVariable> Func_mapTree::execute( void )
{
    size_t arg_index = 0;
    
    RevBayesCore::TreeSummary* summary = NULL;

    RevObject& b = args[arg_index++].getVariable()->getRevObject();
    if ( b.isType( TraceTree::getClassTypeSpec() ) )
    {
        summary = &( cast_to_derived<TraceTree &>(b).getValue() );
    }
    else
    {
        std::vector<TraceTree>& tt = cast_to_derived<const WorkspaceVector<TraceTree> &>(b).getValue();

        std::vector<RevBayesCore::TraceTree* > vec;
        for(size_t i = 0; i < tt.size(); i++)
        {
            vec.push_back(&(tt[i].getValue()));
        }

        summary = new RevBayesCore::TreeSummary( vec, tt.front().getValue().isClock() );
    }

    const std::string& filename = valueForRevType<RlString>(args[arg_index++].getVariable());

    
    RevBayesCore::TreeSummary::AnnotationReport report;

    report.conditional_clade_ages        = valueForRevType<RlBoolean>(this->args[arg_index++].getVariable());
    report.conditional_clade_probs       = valueForRevType<RlBoolean>(this->args[arg_index++].getVariable());
    report.conditional_tree_ages         = valueForRevType<RlBoolean>(this->args[arg_index++].getVariable());
    report.node_ages_HPD                 = valueForRevType<Probability>(args[arg_index++].getVariable());
    report.mean_node_ages                = valueForRevType<RlBoolean>(this->args[arg_index++].getVariable());
    report.sampled_ancestor_probs        = valueForRevType<RlBoolean>(this->args[arg_index++].getVariable());
    report.force_positive_branch_lengths = valueForRevType<RlBoolean>(this->args[arg_index++].getVariable());
    
    bool verbose = true;
    RevBayesCore::Tree* tree = summary->mapTree(report, verbose);
    
    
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
    
    std::unique_ptr<Tree> t;
    if ( summary->isClock() )
    {
        t = std::make_unique<TimeTree>(tree);
    }
    else
    {
        t = std::make_unique<BranchLengthTree>(tree);
    }

    if ( b.isType( TraceTree::getClassTypeSpec() ) == false )
    {
        delete summary;
    }

    return new RevVariable( std::move(t) );
}



/** Get argument rules */
const ArgumentRules& Func_mapTree::getArgumentRules( void ) const
{
    
    static ArgumentRules argumentRules = ArgumentRules();
    static bool rules_set = false;
    
    if (!rules_set)
    {
        std::vector<TypeSpec> traceArgRules;
        traceArgRules.push_back( TraceTree::getClassTypeSpec() );
        traceArgRules.push_back( WorkspaceVector<TraceTree>::getClassTypeSpec() );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "trace", traceArgRules, "The samples of trees from the posterior.", ArgumentRule::BY_REFERENCE, ArgumentRule::ANY ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "file"     , RlString::getClassTypeSpec(), "The name of the file where to store the tree.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlString>("") ) );

        argumentRules.push_back( std::make_shared<const ArgumentRule>( "ccAges" , RlBoolean::getClassTypeSpec() , "Annotate conditional clade ages?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "ccp" , RlBoolean::getClassTypeSpec() , "Annotate conditional clade probabilities?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "conditionalAges" , RlBoolean::getClassTypeSpec() , "Annotate node ages conditional on the topology?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "hpd"   ,    Probability::getClassTypeSpec() , "The probability mass of the highest posterior density node age interval.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.95) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "mean" , RlBoolean::getClassTypeSpec() , "Annotate node ages using the mean age instead of the median?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "sampledAncestors" , RlBoolean::getClassTypeSpec() , "Annotate sampled ancestor probs?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "positiveBranchLengths" , RlBoolean::getClassTypeSpec() , "Force negative branch lengths to be short but positive?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );

        //argumentRules.push_back( new ArgumentRule( "verbose"  , RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, new RlBoolean(true) ) );
        
        rules_set = true;
    }
    
    return argumentRules;
}


/** Get Rev type of object */
const std::string& Func_mapTree::getClassType(void)
{
    
    static std::string rev_type = "Func_mapTree";
    
    return rev_type;
}

/** Get class type spec describing type of object */
const TypeSpec& Func_mapTree::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Function::getClassTypeSpec() ) );
    
    return rev_type_spec;
}


/**
 * Get the primary Rev name for this function.
 */
std::string Func_mapTree::getFunctionName( void ) const
{
    // create a name variable that is the same for all instance of this class
    std::string f_name = "mapTree";
    
    return f_name;
}


/** Get type spec */
const TypeSpec& Func_mapTree::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Get return type */
const TypeSpec& Func_mapTree::getReturnType( void ) const
{
    
    static TypeSpec return_typeSpec = Tree::getClassTypeSpec();
    return return_typeSpec;
}

