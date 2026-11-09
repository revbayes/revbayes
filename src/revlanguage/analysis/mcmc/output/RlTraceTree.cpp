#include <utility>
#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include "ArgumentRules.h"
#include "MemberProcedure.h"
#include "MethodTable.h"
#include "ModelVector.h"
#include "Natural.h"
#include "Probability.h"
#include "RlBoolean.h"
#include "RlBranchLengthTree.h"
#include "RlClade.h"
#include "RlTimeTree.h"
#include "RlTraceTree.h"
#include "RlTree.h"
#include "RlUtils.h"
#include "Argument.h"
#include "ArgumentRule.h"
#include "Clade.h"
#include "ConstantNode.h"
#include "DagNode.h"
#include "DeterministicNode.h"
#include "DynamicNode.h"
#include "IndirectReferenceFunction.h"
#include "Integer.h"
#include "ModelObject.h"
#include "RbBoolean.h"
#include "RbConstants.h"
#include "RbException.h"
#include "RbMathCombinatorialFunctions.h"
#include "RbVector.h"
#include "RbVectorImpl.h"
#include "RealPos.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlConstantNode.h"
#include "RlUserInterface.h"
#include "TraceTree.h"
#include "Tree.h"
#include "TypeSpec.h"
#include "TypedDagNode.h"
#include "TypedFunction.h"
#include "UserFunctionNode.h"
#include "WorkspaceToCoreWrapperObject.h"


TraceTree::TraceTree(void) : WorkspaceToCoreWrapperObject<RevBayesCore::TraceTree>()
{

    // initialize the methods
    initMethods();

}


TraceTree::TraceTree(const RevBayesCore::TraceTree& x) : WorkspaceToCoreWrapperObject<RevBayesCore::TraceTree>( new RevBayesCore::TraceTree(x) )
{
    
    // initialize the methods
    initMethods();
    
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */

TraceTree* TraceTree::clone(void) const
{
    
    return new TraceTree(*this);
}



void TraceTree::constructInternalObject( void )
{
    throw RbException("We do not support a constructor function for TraceTree.");
}


/* Map calls to member methods */

RevPtr<RevVariable> TraceTree::executeMethod(std::string const &name, const std::vector<Argument> &args, bool &found)
{
    
    
    if ( name == "setBurnin" )
    {
        found = true;
        
        int burnin = 0;
        
        RevObject& b = args[0].getVariable()->getRevObject();
        if ( b.isType( Integer::getClassTypeSpec() ) )
        {
            burnin = (int)cast_to_derived<const Integer &>(b).getValue();
        }
        else
        {
            double burninFrac = cast_to_derived<const Probability &>(b).getValue();
            burnin = int( floor( value->size()*burninFrac ) );
        }
        
        this->value->setBurnin( burnin );
        
        return NULL;
    }
    else if ( name == "setOutgroup" )
    {
        found = true;

        const RevBayesCore::Clade &c = valueForRevType<Clade>(args[0].getVariable());

        this->value->setOutgroup(c);

        return NULL;

    }
    else if ( name == "summarize" )
    {
        found = true;
        
        double treeCI       = valueForRevType<Probability>(args[0].getVariable());
        double minCladeProb = valueForRevType<Probability>(args[1].getVariable());
        bool stochastic     = valueForRevType<RlBoolean>(args[2].getVariable());
        bool verbose        = valueForRevType<RlBoolean>(args[3].getVariable());
        
        // no special handling needed here when the credible set is empty
        this->value->printTreeSummary(std::cout, treeCI, stochastic, verbose);
        this->value->printCladeSummary(std::cout, minCladeProb, verbose);
        
        return NULL;
    }
    else if ( name == "cladeProbability" )
    {
        found = true;
        
        const RevBayesCore::Clade &c = valueForRevType<Clade>(args[0].getVariable());
        bool verbose = valueForRevType<RlBoolean>(args[1].getVariable());
        
        double p = this->value->cladeProbability( c, verbose );
        
        return new RevVariable( std::make_unique<Probability>(p) );
        
    }
    else if ( name == "jointCladeProbability" )
    {
        found = true;
        
        const RevBayesCore::RbVector<RevBayesCore::Clade> &c = valueForRevType<ModelVector<Clade>>(args[0].getVariable());
        bool verbose = valueForRevType<RlBoolean>(args[1].getVariable());
        
        double p = this->value->jointCladeProbability( c, verbose );
        
        return new RevVariable( std::make_unique<Probability>(p) );
        
    }
    else if ( name == "computeEntropy" )
    {
        found = true;
        
        double tree_CI  = valueForRevType<Probability>(args[0].getVariable());
        bool stochastic = valueForRevType<RlBoolean>(args[1].getVariable());
        bool verbose    = valueForRevType<RlBoolean>(args[2].getVariable());
        
        double entropy = this->value->computeEntropy(tree_CI, stochastic, verbose);
        
        // Make sure we are not attempting to calculate entropy from an empty credible set, and display a warning if we are.
        // This will be the case if the only contributing term is the logarithm of the number of topologies.
        int num_taxa = (int)this->value->objectAt( 0 ).getTaxa().size();
        double ln_ntopologies = RevBayesCore::RbMath::lnFactorial(2 * num_taxa - 5) - RevBayesCore::RbMath::lnFactorial(num_taxa - 3) - (num_taxa - 3) * RbConstants::LN2;
        
        if (entropy == ln_ntopologies)
        {
            std::stringstream warn;
            warn << "Warning: No trees included in the " << 100 * tree_CI << "% credible set. Try setting probabilistic=FALSE.";
            RBOUT( warn.str() );
        }
        
        return new RevVariable( std::make_unique<RealPos>(entropy) );
    }
    else if ( name == "computePairwiseRFDistances" )
    {
        found = true;
        
        double tree_CI  = valueForRevType<Probability>(args[0].getVariable());
        bool stochastic = valueForRevType<RlBoolean>(args[1].getVariable());
        bool verbose    = valueForRevType<RlBoolean>(args[2].getVariable());
        
        std::vector<double> distances = this->value->computePairwiseRFDistance(tree_CI, stochastic, verbose);
        
        auto rl_dist = std::make_unique<ModelVector<RealPos>>();
        for (size_t i = 0; i < distances.size(); ++i)
        {
            rl_dist->push_back( distances[i] );
        }
        
        if ( rl_dist->size() == 0 )
        {
            throw RbException() << "No trees included in the " << 100 * tree_CI << "% credible set. Try setting probabilistic=FALSE.";
        }
        else
        {
            return new RevVariable( std::move(rl_dist) );
        }
    }
    else if ( name == "computeTreeLengths" )
    {
        found = true;
        
        std::vector<double> tree_lengths = this->value->computeTreeLengths();
        
        auto rl_tree_lengths = std::make_unique<ModelVector<RealPos>>();
        for (size_t i=0; i<tree_lengths.size(); ++i)
        {
            rl_tree_lengths->push_back( tree_lengths[i] );
        }
        
        return new RevVariable( std::move(rl_tree_lengths) );
    }
    else if ( name == "size" || name == "getNumberSamples" )
    {
        found = true;
        
        bool post = valueForRevType<RlBoolean>(args[0].getVariable());
        
        int n = (int)this->value->size(post);
        
        return new RevVariable( std::make_unique<Natural>(n) );
    }
    else if ( name == "getBurnin" )
    {
        found = true;
        
        size_t n = this->value->getBurnin();
        
        return new RevVariable( std::make_unique<Natural>(n) );
    }
    else if ( name == "getTree" )
    {
        found = true;
        
        // get the index which is the only argument for this method
        std::int64_t i = valueForRevType<Natural>(args[0].getVariable()) - 1;
        
        bool post = valueForRevType<RlBoolean>(args[1].getVariable());
        i += post * this->value->getBurnin();

        const RevBayesCore::Tree &current_tree = this->value->objectAt( i );
        
        std::unique_ptr<Tree> rl_tree;
        if ( this->value->isClock() == true )
        {
            rl_tree = std::make_unique<TimeTree>(current_tree);
        }
        else
        {
            rl_tree = std::make_unique<BranchLengthTree>(current_tree);
        }
        return new RevVariable( std::move(rl_tree) );
    }
    else if ( name == "getTopologyFrequency" )
    {
        found = true;
        
        // get the tree which is the only argument for this method
        const RevBayesCore::Tree &current_tree = valueForRevType<Tree>(args[0].getVariable());
        bool verbose = valueForRevType<RlBoolean>(args[1].getVariable());
        double f = this->value->getTopologyFrequency( current_tree, verbose );
        
        return new RevVariable( std::make_unique<RealPos>(f) );
    }
    else if ( name == "getUniqueClades" )
    {
        found = true;
        
        double min_clade_prob = valueForRevType<Probability>(args[0].getVariable());
        bool non_trivial_only = valueForRevType<RlBoolean>(args[1].getVariable());
        bool verbose = valueForRevType<RlBoolean>(args[2].getVariable());
        
        std::vector<RevBayesCore::Clade> clades = this->value->getUniqueClades(min_clade_prob, non_trivial_only, verbose);
        
        auto rl_clades = std::make_unique<ModelVector<Clade>>();
        for (size_t i=0; i<clades.size(); ++i)
        {
            rl_clades->push_back( clades[i] );
        }
        return new RevVariable( std::move(rl_clades) );
        
    }
    else if ( name == "getUniqueTrees" )
    {
        found = true;
        
        double tree_CI  = valueForRevType<Probability>(args[0].getVariable());
        bool stochastic = valueForRevType<RlBoolean>(args[1].getVariable());
        bool verbose    = valueForRevType<RlBoolean>(args[2].getVariable());
        
        std::vector<RevBayesCore::Tree> trees = this->value->getUniqueTrees(tree_CI, stochastic, verbose);
        
        if ( trees.size() == 0 )
        {
            throw RbException() << "No trees included in the " << 100 * tree_CI << "% credible set. Try setting probabilistic=FALSE.";
        }
        
        if ( this->value->isClock() == true )
        {
            auto rl_trees = std::make_unique<ModelVector<TimeTree>>();
            for (size_t i=0; i<trees.size(); ++i)
            {
                rl_trees->push_back( trees[i] );
            }
            return new RevVariable( std::move(rl_trees) );
        }
        else
        {
            auto rl_trees = std::make_unique<ModelVector<BranchLengthTree>>();
            for (size_t i=0; i<trees.size(); ++i)
            {
                rl_trees->push_back( trees[i] );
            }
            return new RevVariable( std::move(rl_trees) );
        }
        
    }
    else if ( name == "isTreeCovered" )
    {
        found = true;
        
        const RevBayesCore::Tree &current_tree = valueForRevType<Tree>(args[0].getVariable());
        double ci_size    = valueForRevType<Probability>(args[1].getVariable());
        bool stochastic   = valueForRevType<RlBoolean>(args[2].getVariable());
        bool verbose      = valueForRevType<RlBoolean>(args[3].getVariable());
        int coverage_code = this->value->isCoveredInInterval(current_tree.getPlainNewickRepresentation(), ci_size, verbose, stochastic);
        
        /* TraceTree::isCoveredInInterval() actually returns 0 for TRUE and -1 for FALSE, which is a hacky solution that
         * makes it play nice with validation analyses. The ultimate reason for this is that when we are dealing with
         * scalars rather than trees, we can use the integer to indicate not just whether a given value is excluded
         * from the credible interval, but also whether it is excluded because it is too large, or too small. For trees,
         * this doesn't work, but ValidationAnalysis has to be able to treat a TraceTree and a scalar Trace the same way.
         */
        
        bool covered = coverage_code == 0 ? true : false;
        
        // no special handling needed here when the credible set is empty
        return new RevVariable( std::make_unique<RlBoolean>(covered) );
    }
    else if ( name == "getTMRCA" )
    {
        found = true;
        
        RevBayesCore::Clade this_clade = valueForRevType<Clade>(args[0].getVariable());
        bool strict = valueForRevType<RlBoolean>(args[1].getVariable());
        bool stem   = valueForRevType<RlBoolean>(args[2].getVariable());

        const std::vector<RevBayesCore::Tree>& trees = this->value->getValues();

        RevBayesCore::RbVector<double> ages;

        RevBayesCore::RbBitSet bits = RevBayesCore::RbBitSet( this->value->getValues()[0].getNumberOfTips() );
        const std::map<std::string, size_t>& taxon_map = this->value->getValues()[0].getTaxonBitSetMap();
        for ( size_t i=0; i<this_clade.size(); ++i )
        {
            RevBayesCore::Taxon t = this_clade.getTaxon(i);
            const std::string& name = t.getName();
            std::map<std::string,size_t>::const_iterator pos = taxon_map.find(name);
            size_t index = pos->second;
            bits.set( index );
        }
        this_clade.setBitRepresentation( bits );
        
        for (size_t i=this->value->getBurnin(); i<trees.size(); ++i)
        {
            const RevBayesCore::TopologyNode* mrca = trees[i].getRoot().getMrca( this_clade, strict );
            if ( mrca != NULL )
            {
                if ( stem == false )
                {
                    ages.push_back( mrca->getAge() );
                }
                else if ( mrca->isRoot() == false )
                {
                    ages.push_back( mrca->getParent().getAge() );
                }
            }
        }
        
        return new RevVariable( std::make_unique<ModelVector<Real>>(ages) );
    }
    else if ( name == "getTrees" )
    {
        found = true;
        
        std::vector<RevBayesCore::Tree> trees = this->value->getValues();
        size_t start_index = this->value->getBurnin();
        
        if ( this->value->isClock() == true )
        {
            auto rl_trees = std::make_unique<ModelVector<TimeTree>>();
            for (size_t i=start_index; i<trees.size(); ++i)
            {
                rl_trees->push_back( trees[i] );
            }
            return new RevVariable( std::move(rl_trees) );
        }
        else
        {
            auto rl_trees = std::make_unique<ModelVector<BranchLengthTree>>();
            for (size_t i=start_index; i<trees.size(); ++i)
            {
                rl_trees->push_back( trees[i] );
            }
            return new RevVariable( std::move(rl_trees) );
        }
        
    }
    
    return RevObject::executeMethod( name, args, found );
}


/** Get Rev type of object */

const std::string& TraceTree::getClassType(void)
{
    
    static std::string rev_type = "TraceTree";
    
    return rev_type;
}


/** Get class type spec describing type of object */

const TypeSpec& TraceTree::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( WorkspaceToCoreWrapperObject<RevBayesCore::TraceTree>::getClassTypeSpec() ) );
    
    return rev_type_spec;
}


/** Return member rules (no members) */

const MemberRules& TraceTree::getParameterRules(void) const
{
    
    static MemberRules modelMemberRules;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        
        rules_set = true;
    }
    
    return modelMemberRules;
}


/** Get type spec */

const TypeSpec& TraceTree::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}



void TraceTree::initMethods( void )
{
    
    ArgumentRules* burninArgRules = new ArgumentRules();
    std::vector<TypeSpec> burninTypes;
    burninTypes.push_back( Probability::getClassTypeSpec() );
    burninTypes.push_back( Integer::getClassTypeSpec() );
    burninArgRules->push_back( std::make_shared<const ArgumentRule>("burnin", burninTypes, "The fraction/number of samples to disregard as burnin.", ArgumentRule::BY_VALUE, ArgumentRule::ANY) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("setBurnin", RlUtils::Void, burninArgRules) );
    
    ArgumentRules* outgroupArgRules = new ArgumentRules();
    outgroupArgRules->push_back( std::make_shared<const ArgumentRule>("clade", Clade::getClassTypeSpec(), "The (monophyletic) outgroup.", ArgumentRule::BY_VALUE, ArgumentRule::ANY) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("setOutgroup", RlUtils::Void, outgroupArgRules) );

    ArgumentRules* summarizeArgRules = new ArgumentRules();
    summarizeArgRules->push_back( std::make_shared<const ArgumentRule>("credibleTreeSetSize", Probability::getClassTypeSpec(), "The cumulative probability of trees to be included in the credible set.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.95) ) );
    summarizeArgRules->push_back( std::make_shared<const ArgumentRule>("minCladeProbability", Probability::getClassTypeSpec(), "Print only clades with a probability above this threshold.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.05) ) );
    summarizeArgRules->push_back( std::make_shared<const ArgumentRule>("probabilistic", RlBoolean::getClassTypeSpec(), "Should we construct the credible set probabilistically if we cannot obtain a cumulative probability precisely equal to credibleTreeSetSize?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    summarizeArgRules->push_back( std::make_shared<const ArgumentRule>("verbose", RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("summarize", RlUtils::Void, summarizeArgRules) );
    
    ArgumentRules* cladeProbArgRules = new ArgumentRules();
    cladeProbArgRules->push_back( std::make_shared<const ArgumentRule>("clade", Clade::getClassTypeSpec(), "The clade whose probability is to be computed.", ArgumentRule::BY_VALUE, ArgumentRule::ANY) );
    cladeProbArgRules->push_back( std::make_shared<const ArgumentRule>("verbose", RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("cladeProbability", Probability::getClassTypeSpec(), cladeProbArgRules) );
    
    ArgumentRules* jointCladeProbArgRules = new ArgumentRules();
    jointCladeProbArgRules->push_back( std::make_shared<const ArgumentRule>("clades", ModelVector<Clade>::getClassTypeSpec(), "The set of clades whose joint probability is to be computed.", ArgumentRule::BY_VALUE, ArgumentRule::ANY) );
    jointCladeProbArgRules->push_back( std::make_shared<const ArgumentRule>("verbose", RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("jointCladeProbability", Probability::getClassTypeSpec(), jointCladeProbArgRules) );
    
    ArgumentRules* computeEntropyArgRules = new ArgumentRules();
    computeEntropyArgRules->push_back( std::make_shared<const ArgumentRule>("credibleTreeSetSize", Probability::getClassTypeSpec(), "The cumulative probability of trees to be included in the credible set.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.95) ) );
    computeEntropyArgRules->push_back( std::make_shared<const ArgumentRule>("probabilistic", RlBoolean::getClassTypeSpec(), "Should we construct the credible set probabilistically if we cannot obtain a cumulative probability precisely equal to credibleTreeSetSize?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    computeEntropyArgRules->push_back( std::make_shared<const ArgumentRule>("verbose", RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("computeEntropy", RealPos::getClassTypeSpec(), computeEntropyArgRules) );
    
    ArgumentRules* computePairwiseRFDistanceArgRules = new ArgumentRules();
    computePairwiseRFDistanceArgRules->push_back( std::make_shared<const ArgumentRule>("credibleTreeSetSize", Probability::getClassTypeSpec(), "The cumulative probability of trees to be included in the credible set.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.95) ) );
    computePairwiseRFDistanceArgRules->push_back( std::make_shared<const ArgumentRule>("probabilistic", RlBoolean::getClassTypeSpec(), "Should we construct the credible set probabilistically if we cannot obtain a cumulative probability precisely equal to credibleTreeSetSize?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    computePairwiseRFDistanceArgRules->push_back( std::make_shared<const ArgumentRule>("verbose", RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("computePairwiseRFDistances", ModelVector<RealPos>::getClassTypeSpec(), computePairwiseRFDistanceArgRules) );
    
    ArgumentRules* computeTreeLengthsArgRules = new ArgumentRules();
    this->methods.addFunction( std::make_unique<MemberProcedure>("computeTreeLengths", ModelVector<RealPos>::getClassTypeSpec(), computeTreeLengthsArgRules) );
    
    ArgumentRules* getSizeArgRules = new ArgumentRules();
    getSizeArgRules->push_back( std::make_shared<const ArgumentRule>("post", RlBoolean::getClassTypeSpec(), "Get the post-burnin number of samples?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("size", Natural::getClassTypeSpec(), getSizeArgRules) );
   
    ArgumentRules* getNumberSamplesArgRules = new ArgumentRules();
    getNumberSamplesArgRules->push_back( std::make_shared<const ArgumentRule>("post", RlBoolean::getClassTypeSpec(), "Get the post-burnin number of samples?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("getNumberSamples", Natural::getClassTypeSpec(), getNumberSamplesArgRules) );
    
    ArgumentRules* getBurninArgRules = new ArgumentRules();
    this->methods.addFunction( std::make_unique<MemberProcedure>("getBurnin", Natural::getClassTypeSpec(), getBurninArgRules) );
    
    ArgumentRules* getTreeArgRules = new ArgumentRules();
    getTreeArgRules->push_back( std::make_shared<const ArgumentRule>("index", Natural::getClassTypeSpec(), "The index of the tree.", ArgumentRule::BY_VALUE, ArgumentRule::ANY) );
    getTreeArgRules->push_back( std::make_shared<const ArgumentRule>("post", RlBoolean::getClassTypeSpec(), "Use post-burnin indices?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("getTree", Tree::getClassTypeSpec(), getTreeArgRules) );
    
    ArgumentRules* getTopologyFrequencyArgRules = new ArgumentRules();
    getTopologyFrequencyArgRules->push_back( std::make_shared<const ArgumentRule>("tree", Tree::getClassTypeSpec(), "The tree.", ArgumentRule::BY_VALUE, ArgumentRule::ANY) );
    getTopologyFrequencyArgRules->push_back( std::make_shared<const ArgumentRule>("verbose", RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("getTopologyFrequency", RealPos::getClassTypeSpec(), getTopologyFrequencyArgRules) );
    
    ArgumentRules* getUniqueCladesArgRules = new ArgumentRules();
    getUniqueCladesArgRules->push_back( std::make_shared<const ArgumentRule>("minCladeProbability", Probability::getClassTypeSpec(), "List only clades with a probability above this threshold.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.05) ) );
    getUniqueCladesArgRules->push_back( std::make_shared<const ArgumentRule>("nonTrivial", RlBoolean::getClassTypeSpec(), "Retrieve only the non-trivial clades.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    getUniqueCladesArgRules->push_back( std::make_shared<const ArgumentRule>("verbose", RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("getUniqueClades", ModelVector<Clade>::getClassTypeSpec(), getUniqueCladesArgRules) );
    
    ArgumentRules* getUniqueTreesArgRules = new ArgumentRules();
    getUniqueTreesArgRules->push_back( std::make_shared<const ArgumentRule>("credibleTreeSetSize", Probability::getClassTypeSpec(), "The cumulative probability of trees to be included in the credible set.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.95) ) );
    getUniqueTreesArgRules->push_back( std::make_shared<const ArgumentRule>("probabilistic", RlBoolean::getClassTypeSpec(), "Should we construct the credible set probabilistically if we cannot obtain a cumulative probability precisely equal to credibleTreeSetSize?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    getUniqueTreesArgRules->push_back( std::make_shared<const ArgumentRule>("verbose", RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("getUniqueTrees", ModelVector<Tree>::getClassTypeSpec(), getUniqueTreesArgRules) );
    
    ArgumentRules* isCoveredArgRules = new ArgumentRules();
    isCoveredArgRules->push_back( std::make_shared<const ArgumentRule>("tree", Tree::getClassTypeSpec(), "The tree.", ArgumentRule::BY_VALUE, ArgumentRule::ANY) );
    isCoveredArgRules->push_back( std::make_shared<const ArgumentRule>("credibleTreeSetSize", Probability::getClassTypeSpec(), "The size of the credible set.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.95) ) );
    isCoveredArgRules->push_back( std::make_shared<const ArgumentRule>("probabilistic", RlBoolean::getClassTypeSpec(), "Should we construct the credible set probabilistically if we cannot obtain a cumulative probability precisely equal to credibleTreeSetSize?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    isCoveredArgRules->push_back( std::make_shared<const ArgumentRule>("verbose", RlBoolean::getClassTypeSpec(), "Printing verbose output.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("isTreeCovered", RlBoolean::getClassTypeSpec(), isCoveredArgRules) );
    
    ArgumentRules* getTmrcaArgRules = new ArgumentRules();
    getTmrcaArgRules->push_back( std::make_shared<const ArgumentRule>("clade",  Clade::getClassTypeSpec(), "A clade object containing the taxa whose TMRCA (time to the most recent common ancestor) is to be computed.", ArgumentRule::BY_VALUE, ArgumentRule::ANY) );
    getTmrcaArgRules->push_back( std::make_shared<const ArgumentRule>("strict", RlBoolean::getClassTypeSpec(), "Do not report the TMRCA of given taxa for those trees in which the taxa do not form an exclusive clade.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    getTmrcaArgRules->push_back( std::make_shared<const ArgumentRule>("stem",   RlBoolean::getClassTypeSpec(), "Do we want the age of the stem or crown of this clade?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("getTMRCA", ModelVector<Real>::getClassTypeSpec(), getTmrcaArgRules) );
    
    ArgumentRules* getTreesArgRules = new ArgumentRules();
    this->methods.addFunction( std::make_unique<MemberProcedure>("getTrees", ModelVector<Tree>::getClassTypeSpec(), getTreesArgRules) );
    
}


/** Get type spec */

void TraceTree::printValue(std::ostream &o, bool user) const
{
    
    o << "TreeTrace (" << getValue().getFileName() << ")";
}
