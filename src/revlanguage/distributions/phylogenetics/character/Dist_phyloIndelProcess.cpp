#include "Dist_phyloIndelProcess.h"

#include <memory>
#include <ostream>
#include <vector>

#include "AminoAcidState.h"
#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "DiscreteTaxonData.h"
#include "DnaState.h"
#include "HomologousDiscreteCharacterData.h"
#include "ModelVector.h"
#include "NaturalNumbersState.h"
#include "OptionRule.h"
#include "AbstractPhyloIndelProcess.h"
#include "RateGenerator.h"
#include "RbException.h"
#include "RbVector.h"
#include "RealPos.h"
#include "RevNullObject.h"
#include "RevTypeUtilities.h"
#include "RlRateGenerator.h"
#include "RlString.h"
#include "RlTree.h"
#include "RnaState.h"
#include "StandardState.h"
#include "Taxon.h"
#include "Tree.h"
#include "TypeSpec.h"

using namespace RevLanguage;


namespace {

    /** A row of a data type with one character, a copy of c. */
    template <class charType>
    RevBayesCore::AbstractDiscreteTaxonData* makeRow(const charType& c)
    {

        RevBayesCore::DiscreteTaxonData<charType>* row = new RevBayesCore::DiscreteTaxonData<charType>( RevBayesCore::Taxon("") );
        row->addCharacter(c);

        return row;
    }

}


Dist_phyloIndelProcess::Dist_phyloIndelProcess(void) : TypedDistribution< AbstractHomologousDiscreteCharacterData >()
{

}


Dist_phyloIndelProcess::~Dist_phyloIndelProcess(void)
{

}


/**
 * Create the internal distribution object from the arguments.
 */
RevBayesCore::TypedDistribution< RevBayesCore::AbstractHomologousDiscreteCharacterData >* Dist_phyloIndelProcess::createDistribution(void) const
{

    // get the parameters
    RevBayesCore::TypedDagNode<RevBayesCore::Tree>*          tau    = dagNodeForRevType<Tree>(tree);
    RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm     = dagNodeForRevType<RateGenerator>(q);
    RevBayesCore::TypedDagNode<double>*                      lambda = dagNodeForRevType<RealPos>(insertion_rate);
    RevBayesCore::TypedDagNode<double>*                      mu     = dagNodeForRevType<RealPos>(deletion_rate);

    // An empty alignment of the right data type, to hold the value, and a row of
    // that type with one character, of which the alignments that are drawn are made.
    const std::string& dt = valueForRevType<RlString>(type);
    const size_t num_states = rm->getValue().getNumberOfStates();
    RevBayesCore::AbstractHomologousDiscreteCharacterData* empty = NULL;
    RevBayesCore::AbstractDiscreteTaxonData* row = NULL;
    if ( dt == "NaturalNumbers" )
    {
        empty = new RevBayesCore::HomologousDiscreteCharacterData<RevBayesCore::NaturalNumbersState>();
        row   = makeRow( RevBayesCore::NaturalNumbersState(0, (int)num_states) );
    }
    else if ( dt == "Standard" )
    {
        if ( num_states > 32 )
        {
            throw RbException() << "dn" << getDistributionFunctionName() << ": the Standard data type has at most 32 states, and the rate matrix has " << num_states << ". Use type=\"NaturalNumbers\".";
        }
        empty = new RevBayesCore::HomologousDiscreteCharacterData<RevBayesCore::StandardState>();
        row   = makeRow( RevBayesCore::StandardState(num_states) );
    }
    else if ( dt == "DNA" )
    {
        empty = new RevBayesCore::HomologousDiscreteCharacterData<RevBayesCore::DnaState>();
        row   = makeRow( RevBayesCore::DnaState() );
    }
    else if ( dt == "RNA" )
    {
        empty = new RevBayesCore::HomologousDiscreteCharacterData<RevBayesCore::RnaState>();
        row   = makeRow( RevBayesCore::RnaState() );
    }
    else if ( dt == "AA" || dt == "Protein" )
    {
        empty = new RevBayesCore::HomologousDiscreteCharacterData<RevBayesCore::AminoAcidState>();
        row   = makeRow( RevBayesCore::AminoAcidState() );
    }
    else
    {
        throw RbException() << "dn" << getDistributionFunctionName() << ": unknown data type '" << dt << "'.";
    }

    RevBayesCore::AbstractPhyloIndelProcess* dist = makeDistribution(tau, rm, lambda, mu, empty, row);

    // set the clock rates
    if ( rate->getRevObject().isType( ModelVector<RealPos>::getClassTypeSpec() ) )
    {
        RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* clock_rates = dagNodeForRevType<ModelVector<RealPos>>(rate);

        // sanity check
        if ( (tau->getValue().getNumberOfNodes() - 1) != clock_rates->getValue().size() )
        {
            delete dist;
            throw RbException( "The number of clock rates does not match the number of branches" );
        }

        dist->setClockRate( clock_rates );
    }
    else
    {
        RevBayesCore::TypedDagNode<double>* clock_rate = dagNodeForRevType<RealPos>(rate);
        dist->setClockRate( clock_rate );
    }

    // set the rates of the rate categories
    if ( site_rates != NULL && site_rates->getRevObject() != RevNullObject::getInstance() )
    {
        RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* site_rates_node = dagNodeForRevType<ModelVector<RealPos>>(site_rates);
        if ( site_rates_node->getValue().size() > 0 )
        {
            dist->setSiteRates( site_rates_node );
        }
    }

    return dist;
}


/**
 * Add the rules of the arguments, which the models share but for the
 * description of the insertion rate.
 */
void Dist_phyloIndelProcess::addParameterRules(MemberRules& dist_member_rules, const std::string& insertion_rate_description) const
{

    dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "tree", Tree::getClassTypeSpec(), "The tree along which the sequences evolve. It may be rooted or unrooted.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "Q", RateGenerator::getClassTypeSpec(), "The rate matrix of the substitution process. It must be time reversible.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "insertionRate", RealPos::getClassTypeSpec(), insertion_rate_description, ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "deletionRate", RealPos::getClassTypeSpec(), "The rate at which a residue is deleted.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );

    std::vector<TypeSpec> branch_rate_types;
    branch_rate_types.push_back( RealPos::getClassTypeSpec() );
    branch_rate_types.push_back( ModelVector<RealPos>::getClassTypeSpec() );
    dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "branchRates", branch_rate_types, "The global or branch-specific rate multipliers. They apply to insertion, deletion and substitution.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, std::make_unique<RealPos>(1.0) ) );

    dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "siteRates", ModelVector<RealPos>::getClassTypeSpec(), "The rate categories for the columns, with equal probabilities. They apply to substitution only.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );

    std::vector<std::string> options;
    options.push_back( "NaturalNumbers" );
    options.push_back( "Standard" );
    options.push_back( "DNA" );
    options.push_back( "RNA" );
    options.push_back( "AA" );
    options.push_back( "Protein" );
    dist_member_rules.push_back( std::make_shared<const OptionRule>( "type", std::make_unique<RlString>("NaturalNumbers"), options, "The data type of the alignment." ) );
}


/** Print value for user */
void Dist_phyloIndelProcess::printValue(std::ostream& o) const
{

    o << getModelName() << "-Process-Along-Tree(tree=";
    if ( tree != NULL )
    {
        o << tree->getName();
    }
    else
    {
        o << "?";
    }
    o << ", Q=";
    if ( q != NULL )
    {
        o << q->getName();
    }
    else
    {
        o << "?";
    }
    o << ", insertionRate=";
    if ( insertion_rate != NULL )
    {
        o << insertion_rate->getName();
    }
    else
    {
        o << "?";
    }
    o << ", deletionRate=";
    if ( deletion_rate != NULL )
    {
        o << deletion_rate->getName();
    }
    else
    {
        o << "?";
    }
    o << ", branchRates=";
    if ( rate != NULL )
    {
        o << rate->getName();
    }
    else
    {
        o << "?";
    }
    o << ", siteRates=";
    if ( site_rates != NULL )
    {
        o << site_rates->getName();
    }
    else
    {
        o << "?";
    }
    o << ")";
}


/** Set a member variable */
void Dist_phyloIndelProcess::setConstParameter(const std::string& name, const RevPtr<const RevVariable>& var)
{

    if ( name == "tree" )
    {
        tree = var;
    }
    else if ( name == "Q" )
    {
        q = var;
    }
    else if ( name == "insertionRate" )
    {
        insertion_rate = var;
    }
    else if ( name == "deletionRate" )
    {
        deletion_rate = var;
    }
    else if ( name == "branchRates" )
    {
        rate = var;
    }
    else if ( name == "siteRates" )
    {
        site_rates = var;
    }
    else if ( name == "type" )
    {
        type = var;
    }
    else
    {
        Distribution::setConstParameter(name, var);
    }
}
