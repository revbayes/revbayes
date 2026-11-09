#include <utility>
#include <memory>
#include "RevTypeUtilities.h"
#include "Dist_phyloCTMCDASiteIID.h"

#include <cstddef>
#include <ostream>

#include "GeneralTreeHistoryCtmcSiteIID.h"
#include "OptionRule.h"
#include "Probability.h"
#include "Simplex.h"
#include "RevNullObject.h"
#include "RlBoolean.h"
#include "RlDistributionMemberFunction.h"
#include "RlRateGenerator.h"
#include "RlString.h"
#include "RlTree.h"
#include "StandardState.h"
#include "RlSimplex.h"
#include "PoMoState.h"
#include "NaturalNumbersState.h"
#include "AminoAcidState.h"
#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "ConstantNode.h"
#include "DagNode.h"
#include "DiscreteTaxonData.h"
#include "DistributionMemberFunction.h"
#include "DnaState.h"
#include "HomologousDiscreteCharacterData.h"
#include "IndirectReferenceFunction.h"
#include "ModelObject.h"
#include "ModelVector.h"
#include "Natural.h"
#include "PathRejectionSampleProposal.h"
#include "RateGenerator.h"
#include "RbException.h"
#include "RbVector.h"
#include "RbVectorImpl.h"
#include "RealPos.h"
#include "RlConstantNode.h"
#include "RlCharacterHistory.h"
#include "RlDistribution.h"
#include "RnaState.h"
#include "StringUtilities.h"
#include "Tree.h"
#include "TreeHistoryCtmc.h"
#include "TypeSpec.h"
#include "UserFunctionNode.h"

using namespace RevLanguage;

Dist_phyloCTMCDASiteIID::Dist_phyloCTMCDASiteIID() : TypedDistribution< AbstractHomologousDiscreteCharacterData >()
{

}


Dist_phyloCTMCDASiteIID::~Dist_phyloCTMCDASiteIID()
{

}



Dist_phyloCTMCDASiteIID* Dist_phyloCTMCDASiteIID::clone( void ) const
{

    return new Dist_phyloCTMCDASiteIID(*this);
}


RevBayesCore::TypedDistribution< RevBayesCore::AbstractHomologousDiscreteCharacterData >* Dist_phyloCTMCDASiteIID::createDistribution( void ) const
{

    // get the parameters
    RevBayesCore::TypedDagNode<RevBayesCore::Tree>* tau = dagNodeForRevType<Tree>(tree);
    size_t n = size_t( valueForRevType<Natural>(nSites) );
    const std::string& dt = valueForRevType<RlString>(type);
    bool ambig = dagNodeForRevType<RlBoolean>(treatAmbiguousAsGap);
    size_t nNodes = tau->getValue().getNumberOfNodes();

    RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* siteRatesNode = NULL;
    if ( siteRates != NULL && siteRates->getRevObject() != RevNullObject::getInstance() )
    {
        siteRatesNode = dagNodeForRevType<ModelVector<RealPos>>(siteRates);
    }
    RevBayesCore::TypedDagNode< double >* pInvNode = NULL;
    if ( pInv != NULL && pInv->getRevObject() != RevNullObject::getInstance() )
    {
        pInvNode = dagNodeForRevType<Probability>(pInv);
    }

    RevBayesCore::TypedDistribution< RevBayesCore::AbstractHomologousDiscreteCharacterData > *d = NULL;
    const RevBayesCore::TypedDagNode< RevBayesCore::Simplex > *rf = NULL;
    if ( rootFrequencies->getRevObject() != RevNullObject::getInstance() )
    {
        rf = dagNodeForRevType<Simplex>(rootFrequencies);
    }

    if ( dt == "DNA" )
    {
        RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::DnaState> *dist =
        new RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::DnaState>(tau, 4, n, ambig);

        // set the root frequencies (by default these are NULL so this is OK)
        dist->setRootFrequencies( rf );

        // set the probability for invariant site (by default this pInv=0.0)
        dist->setPInv( pInvNode );

        // set the clock rates
        if ( rate->getRevObject().isType( ModelVector<RealPos>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* clockRates = dagNodeForRevType<ModelVector<RealPos>>(rate);

            // sanity check
            size_t nRates = clockRates->getValue().size();
            if ( (nNodes-1) != nRates )
            {
                throw RbException( "The number of clock rates does not match the number of branches" );
            }

            dist->setClockRate( clockRates );
        }
        else
        {
            RevBayesCore::TypedDagNode<double>* clockRate = dagNodeForRevType<RealPos>(rate);
            dist->setClockRate( clockRate );
        }

        // set the rate matrix
        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);

            // sanity check
            if ( (nNodes-1) != rm->getValue().size() )
            {
                throw RbException( "The number of substitution matrices does not match the number of branches" );
            }

            // sanity check
            if ( rootFrequencies == NULL || rootFrequencies->getRevObject() == RevNullObject::getInstance() )
            {
                throw RbException( "If you provide branch-heterogeneous substitution matrices, then you also need to provide root frequencies." );
            }

            dist->setRateGenerator( rm );
        }
        else
        {
            RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
            dist->setRateGenerator( rm );
        }

        if ( siteRatesNode != NULL && siteRatesNode->getValue().size() > 0 )
        {
            dist->setSiteRates( siteRatesNode );
        }

        d = dist;
    }
    else if ( dt == "RNA" )
    {
        RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::RnaState> *dist = new RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::RnaState>(tau, 4, n, ambig);

        // set the root frequencies (by default these are NULL so this is OK)
        dist->setRootFrequencies( rf );

        // set the probability for invariant site (by default this pInv=0.0)
        dist->setPInv( pInvNode );

        if ( rate->getRevObject().isType( ModelVector<RealPos>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* clockRates = dagNodeForRevType<ModelVector<RealPos>>(rate);

            // sanity check
            if ( (nNodes-1) != clockRates->getValue().size() )
            {
                throw RbException( "The number of clock rates does not match the number of branches" );
            }

            dist->setClockRate( clockRates );
        }
        else
        {
            RevBayesCore::TypedDagNode<double>* clockRate = dagNodeForRevType<RealPos>(rate);
            dist->setClockRate( clockRate );
        }

        // set the rate matrix
        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);

            // sanity check
            if ( (nNodes-1) != rm->getValue().size() )
            {
                throw RbException( "The number of substitution matrices does not match the number of branches" );
            }
            // sanity check
            if ( rootFrequencies == NULL || rootFrequencies->getRevObject() == RevNullObject::getInstance() )
            {
                throw RbException( "If you provide branch-heterogeneous substitution matrices, then you also need to provide root frequencies." );
            }


            dist->setRateGenerator( rm );
        }
        else
        {
            RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
            dist->setRateGenerator( rm );
        }

        if ( siteRatesNode != NULL && siteRatesNode->getValue().size() > 0 )
        {
            dist->setSiteRates( siteRatesNode );
        }

        d = dist;
    }
    else if ( dt == "AA" || dt == "Protein" )
    {
        RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::AminoAcidState> *dist = new RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::AminoAcidState>(tau, 20, n, ambig);
        // set the root frequencies (by default these are NULL so this is OK)
        dist->setRootFrequencies( rf );

        // set the probability for invariant site (by default this pInv=0.0)
        dist->setPInv( pInvNode );

        if ( rate->getRevObject().isType( ModelVector<RealPos>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* clockRates = dagNodeForRevType<ModelVector<RealPos>>(rate);

            // sanity check
            if ( (nNodes-1) != clockRates->getValue().size() )
            {
                throw RbException( "The number of clock rates does not match the number of branches" );
            }

            dist->setClockRate( clockRates );
        }
        else
        {
            RevBayesCore::TypedDagNode<double>* clockRate = dagNodeForRevType<RealPos>(rate);
            dist->setClockRate( clockRate );
        }

        // set the rate matrix
        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);

            // sanity check
            if ( (nNodes-1) != rm->getValue().size() )
            {
                throw RbException( "The number of substitution matrices does not match the number of branches" );
            }
            // sanity check
            if ( rootFrequencies == NULL || rootFrequencies->getRevObject() == RevNullObject::getInstance() )
            {
                throw RbException( "If you provide branch-heterogeneous substitution matrices, then you also need to provide root frequencies." );
            }


            dist->setRateGenerator( rm );
        }
        else
        {
            RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
            dist->setRateGenerator( rm );
        }

        if ( siteRatesNode != NULL && siteRatesNode->getValue().size() > 0 )
        {
            dist->setSiteRates( siteRatesNode );
        }

        d = dist;
    }
    else if ( dt == "PoMo" )
    {

        // we get the number of states from the rate matrix (we don't know, because PoMo is flexible about its rates)
        // set the rate matrix
        size_t nChars = 1;
        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);
            nChars = rm->getValue()[0].getNumberOfStates();
        }
        else
        {
            RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
            nChars = rm->getValue().getNumberOfStates();
        }

        RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::PoMoState> *dist = new RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::PoMoState>(tau, nChars, n, ambig);

        // set the root frequencies (by default these are NULL so this is OK)
        dist->setRootFrequencies( rf );

        // set the probability for invariant site (by default this pInv=0.0)
        dist->setPInv( pInvNode );

        if ( rate->getRevObject().isType( ModelVector<RealPos>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* clockRates = dagNodeForRevType<ModelVector<RealPos>>(rate);

            // sanity check
            if ( (nNodes-1) != clockRates->getValue().size() )
            {
                throw RbException( "The number of clock rates does not match the number of branches" );
            }

            dist->setClockRate( clockRates );
        }
        else
        {
            RevBayesCore::TypedDagNode<double>* clockRate = dagNodeForRevType<RealPos>(rate);
            dist->setClockRate( clockRate );
        }

        // set the rate matrix
        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);

            // sanity check
            if ( (nNodes-1) != rm->getValue().size() )
            {
                throw RbException( "The number of substitution matrices does not match the number of branches" );
            }
            // sanity check
            if ( rootFrequencies == NULL || rootFrequencies->getRevObject() == RevNullObject::getInstance() )
            {
                throw RbException( "If you provide branch-heterogeneous substitution matrices, then you also need to provide root frequencies." );
            }


            dist->setRateGenerator( rm );
        }
        else
        {
            RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
            dist->setRateGenerator( rm );
        }

        if ( siteRatesNode != NULL && siteRatesNode->getValue().size() > 0 )
        {
            dist->setSiteRates( siteRatesNode );
        }

        d = dist;
    }
    else if ( dt == "Standard" )
    {
        // we get the number of states from the rates matrix
        // set the rate matrix
        size_t nChars = 1;
        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);
            nChars = rm->getValue()[0].getNumberOfStates();
        }
        else
        {
            RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
            nChars = rm->getValue().getNumberOfStates();
        }

        RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::StandardState> *dist = new RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::StandardState>(tau, nChars, n, ambig);

        // set the root frequencies (by default these are NULL so this is OK)
        dist->setRootFrequencies( rf );

        // set the probability for invariant site (by default this pInv=0.0)
        dist->setPInv( pInvNode );

        if ( rate->getRevObject().isType( ModelVector<RealPos>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* clockRates = dagNodeForRevType<ModelVector<RealPos>>(rate);

            // sanity check
            if ( (nNodes-1) != clockRates->getValue().size() )
            {
                throw RbException( "The number of clock rates does not match the number of branches" );
            }

            dist->setClockRate( clockRates );
        }
        else
        {
            RevBayesCore::TypedDagNode<double>* clockRate = dagNodeForRevType<RealPos>(rate);
            dist->setClockRate( clockRate );
        }

        // set the rate matrix
        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);

            // sanity check
            if ( (nNodes-1) != rm->getValue().size() )
            {
                throw RbException( "The number of substitution matrices does not match the number of branches" );
            }
            // sanity check
            if ( rootFrequencies == NULL || rootFrequencies->getRevObject() == RevNullObject::getInstance() )
            {
                throw RbException( "If you provide branch-heterogeneous substitution matrices, then you also need to provide root frequencies." );
            }


            dist->setRateGenerator( rm );
        }
        else
        {
            RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
            dist->setRateGenerator( rm );
        }

        if ( siteRatesNode != NULL && siteRatesNode->getValue().size() > 0 )
        {
            dist->setSiteRates( siteRatesNode );
        }

        d = dist;
    }
    else if ( dt == "NaturalNumbers" )
    {
        // we get the number of states from the rates matrix
        size_t nChars = 1;
        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);
            nChars = rm->getValue()[0].getNumberOfStates();
            // RevBayesCore::g_MAX_NAT_NUM_STATES = nChars;
        }
        else
        {
            RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
            nChars = rm->getValue().getNumberOfStates();
            // RevBayesCore::g_MAX_NAT_NUM_STATES = nChars;
        }

        RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::NaturalNumbersState> *dist = new RevBayesCore::GeneralTreeHistoryCtmcSiteIID<RevBayesCore::NaturalNumbersState>(tau, nChars, n, ambig);

        // set the root frequencies (by default these are NULL so this is OK)
        dist->setRootFrequencies( rf );

        // set the probability for invariant site (by default this pInv=0.0)
        dist->setPInv( pInvNode );

        if ( rate->getRevObject().isType( ModelVector<RealPos>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* clockRates = dagNodeForRevType<ModelVector<RealPos>>(rate);

            // sanity check
            if ( (nNodes-1) != clockRates->getValue().size() )
            {
                throw RbException( "The number of clock rates does not match the number of branches" );
            }

            dist->setClockRate( clockRates );
        }
        else
        {
            RevBayesCore::TypedDagNode<double>* clockRate = dagNodeForRevType<RealPos>(rate);
            dist->setClockRate( clockRate );
        }

        // set the rate matrix
        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);

            // sanity check
            if ( (nNodes-1) != rm->getValue().size() )
            {
                throw RbException( "The number of substitution matrices does not match the number of branches" );
            }
            // sanity check
            if ( rootFrequencies == NULL || rootFrequencies->getRevObject() == RevNullObject::getInstance() )
            {
                throw RbException( "If you provide branch-heterogeneous substitution matrices, then you also need to provide root frequencies." );
            }


            dist->setRateGenerator( rm );
        }
        else
        {
            RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
            dist->setRateGenerator( rm );
        }

        if ( siteRatesNode != NULL && siteRatesNode->getValue().size() > 0 )
        {
            dist->setSiteRates( siteRatesNode );
        }

        d = dist;
    }



    return d;
}



/* Get Rev type of object */
const std::string& Dist_phyloCTMCDASiteIID::getClassType(void)
{

    static std::string revType = "Dist_phyloCTMCDASiteIID";

    return revType;
}

/* Get class type spec describing type of object */
const TypeSpec& Dist_phyloCTMCDASiteIID::getClassTypeSpec(void)
{

    static TypeSpec revTypeSpec = TypeSpec( getClassType(), new TypeSpec( Distribution::getClassTypeSpec() ) );

    return revTypeSpec;
}


/**
 * Get the Rev name for the distribution.
 * This name is used for the constructor and the distribution functions,
 * such as the density and random value function
 *
 * \return Rev name of constructor function.
 */
std::string Dist_phyloCTMCDASiteIID::getDistributionFunctionName( void ) const
{
    // create a distribution name variable that is the same for all instance of this class
    std::string d_name = "PhyloCTMCDASiteIID";

    return d_name;
}


MethodTable Dist_phyloCTMCDASiteIID::getDistributionMethods( void ) const
{

    MethodTable methods = TypedDistribution<AbstractHomologousDiscreteCharacterData>::getDistributionMethods();

    // member functions
    ArgumentRules* character_history_arg_rules = new ArgumentRules();
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_phyloCTMCDASiteIID, CharacterHistory >>("characterHistories", variable, character_history_arg_rules) );

    ArgumentRules* node_state_frequencies_arg_rules = new ArgumentRules();
    node_state_frequencies_arg_rules->push_back( std::make_shared<const ArgumentRule>( "node", Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_phyloCTMCDASiteIID, Simplex >>("stateFrequencies", variable, node_state_frequencies_arg_rules) );

    ArgumentRules* node_character_changes_arg_rules = new ArgumentRules();
    node_character_changes_arg_rules->push_back( std::make_shared<const ArgumentRule>( "node", Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_phyloCTMCDASiteIID, ModelVector<Natural> >>("numCharacterChanges", variable, node_character_changes_arg_rules) );

    ArgumentRules* relative_time_arg_rules = new ArgumentRules();
    relative_time_arg_rules->push_back( std::make_shared<const ArgumentRule>( "node", Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    relative_time_arg_rules->push_back( std::make_shared<const ArgumentRule>( "site", Natural::getClassTypeSpec(), "The index of the site.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_phyloCTMCDASiteIID, Simplex >>("relativeTimeInStates", variable, relative_time_arg_rules) );

//    ArgumentRules* avgExtinctionArgRules = new ArgumentRules();
//    methods.addFunction( new DistributionMemberFunction<Dist_heterogeneousRateBirthDeath, ModelVector<RealPos> >( "averageExtinctionRate", variable, avgExtinctionArgRules   ) );

    return methods;
}


/** Return member rules (no members) */
const MemberRules& Dist_phyloCTMCDASiteIID::getParameterRules(void) const
{

    static MemberRules distMemberRules;
    static bool rulesSet = false;

    if ( !rulesSet )
    {
        distMemberRules.push_back( std::make_shared<const ArgumentRule>( "tree", Tree::getClassTypeSpec(), "The tree along which the process evolves.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );

        std::vector<TypeSpec> rateMatrixTypes;
        rateMatrixTypes.push_back( RateGenerator::getClassTypeSpec() );
        rateMatrixTypes.push_back( ModelVector<RateGenerator>::getClassTypeSpec() );
        distMemberRules.push_back( std::make_shared<const ArgumentRule>( "Q", rateMatrixTypes, "The global or branch-specific rate matrices.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );

        // optional argument for the root frequencies
        distMemberRules.push_back( std::make_shared<const ArgumentRule>( "rootFrequencies", Simplex::getClassTypeSpec(), "The root specific frequencies of the characters, if applicable.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );

        std::vector<TypeSpec> branchRateTypes;
        branchRateTypes.push_back( RealPos::getClassTypeSpec() );
        branchRateTypes.push_back( ModelVector<RealPos>::getClassTypeSpec() );
        distMemberRules.push_back( std::make_shared<const ArgumentRule>( "branchRates", branchRateTypes, "The global or branch-specific rate multipliers.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, std::make_unique<RealPos>(1.0) ) );

        auto defaultSiteRates = std::make_unique<ModelVector<RealPos>>();
        distMemberRules.push_back( std::make_shared<const ArgumentRule>( "siteRates", ModelVector<RealPos>::getClassTypeSpec(), "The rate categories for the sites.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, std::move(defaultSiteRates) ) );
        distMemberRules.push_back( std::make_shared<const ArgumentRule>( "pInv", Probability::getClassTypeSpec(), "The probability of a site being invariant.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, std::make_unique<Probability>(0.0) ) );

        distMemberRules.push_back( std::make_shared<const ArgumentRule>( "nSites", Natural::getClassTypeSpec(), "The number of sites, used for simulation.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(10) ) );

        std::vector<std::string> options;
        options.push_back( "DNA" );
        options.push_back( "RNA" );
        options.push_back( "AA" );
        options.push_back( "PoMo" );
        options.push_back( "Protein" );
        options.push_back( "Standard" );
        options.push_back( "NaturalNumbers" );
        options.push_back( "Restriction" );
        distMemberRules.push_back( std::make_shared<const OptionRule>( "type", std::make_unique<RlString>("DNA") , options, "The data type, used for simulation and initialization." ) );
        
        distMemberRules.push_back( std::make_shared<const ArgumentRule>( "treatAmbiguousAsGap", RlBoolean::getClassTypeSpec(), "Should we treat ambiguous characters as gaps/missing?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );

        distMemberRules.push_back( std::make_shared<const ArgumentRule>("coding", RlString::getClassTypeSpec(), "", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlString>("all") ) );

        rulesSet = true;
    }

    return distMemberRules;
}


const TypeSpec& Dist_phyloCTMCDASiteIID::getTypeSpec( void ) const
{

    static TypeSpec ts = getClassTypeSpec();

    return ts;
}


/** Print value for user */
void Dist_phyloCTMCDASiteIID::printValue(std::ostream& o) const
{

    o << "Character-State-Evolution-Along-Tree Process(tree=";
    if ( tree != NULL ) {
        o << tree->getName();
    } else {
        o << "?";
    }
    o << ", Q=";
    if ( q != NULL ) {
        o << q->getName();
    } else {
        o << "?";
    }
    o << ", branchRates=";
    if ( rate != NULL ) {
        o << rate->getName();
    } else {
        o << "?";
    }
    o << ", siteRates=";
    if ( siteRates != NULL ) {
        o << siteRates->getName();
    } else {
        o << "?";
    }
    o << ", pInv=";
    if ( pInv != NULL ) {
        o << pInv->getName();
    } else {
        o << "?";
    }
    o << ", nSites=";
    if ( nSites != NULL ) {
        o << nSites->getName();
    } else {
        o << "?";
    }
    o << ")";
}


/** Set a member variable */
void Dist_phyloCTMCDASiteIID::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
{

    if ( name == "tree" )
    {
        tree = var;
    }
    else if ( name == "Q" )
    {
        q = var;
    }
    else if ( name == "rootFrequencies" )
    {
        rootFrequencies = var;
    }
    else if ( name == "branchRates" )
    {
        rate = var;
    }
    else if ( name == "siteRates" )
    {
        siteRates = var;
    }
    else if ( name == "pInv" )
    {
        pInv = var;
    }
    else if ( name == "nSites" )
    {
        nSites = var;
    }
    else if ( name == "type" )
    {
        type = var;
    }
    else if ( name == "treatAmbiguousAsGap" )
    {
        treatAmbiguousAsGap = var;
    }
    else if ( name == "coding" )
    {
        coding = var;
    }
    else
    {
        Distribution::setConstParameter(name, var);
    }

}
