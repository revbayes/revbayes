#include <utility>
#include <memory>
#include "RevTypeUtilities.h"
#include "Dist_phyloCTMC.h"

#include <cstddef>
#include <ostream>

#include "RlDistributionMemberFunction.h"
#include "PhyloCTMCSiteHomogeneous.h"
#include "PhyloCTMCSiteHomogeneousBinary.h"
#include "PhyloCTMCSiteHomogeneousNucleotide.h"
#include "MultiOptionRule.h"
#include "OptionRule.h"
#include "Probability.h"
#include "RevNullObject.h"
#include "RlBoolean.h"
#include "RlMatrixReal.h"
#include "RlRateGenerator.h"
#include "RlSiteMixtureModel.h"
#include "RlString.h"
#include "RlTree.h"
#include "StandardState.h"
#include "RlSimplex.h"
#include "PoMoState.h"
#include "NaturalNumbersState.h"
#include "AbstractPhyloCTMCSiteHomogeneous.h"
#include "AminoAcidState.h"
#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "CodonState.h"
#include "DoubletState.h"
#include "ConstantNode.h"
#include "DagNode.h"
#include "DiscreteTaxonData.h"
#include "DistributionMemberFunction.h"
#include "DnaState.h"
#include "HomologousDiscreteCharacterData.h"
#include "IndirectReferenceFunction.h"
#include "MatrixReal.h"
#include "ModelObject.h"
#include "ModelVector.h"
#include "Natural.h"
#include "PhyloCTMCSiteHomogeneousConditional.h"
#include "RateGenerator.h"
#include "RbBoolean.h"
#include "RbException.h"
#include "RbVector.h"
#include "RbVectorImpl.h"
#include "Real.h"
#include "RealPos.h"
#include "RlConstantNode.h"
#include "RlDistribution.h"
#include "RnaState.h"
#include "Simplex.h"
#include "StringUtilities.h"
#include "Tree.h"
#include "TypeSpec.h"
#include "UserFunctionNode.h"

using namespace RevLanguage;

Dist_phyloCTMC::Dist_phyloCTMC() : TypedDistribution< AbstractHomologousDiscreteCharacterData >()
{

}


Dist_phyloCTMC::~Dist_phyloCTMC()
{

}



Dist_phyloCTMC* Dist_phyloCTMC::clone( void ) const
{

    return new Dist_phyloCTMC(*this);
}

int Dist_phyloCTMC::computeNumberOfStates() const
{
    // we get the number of states from the rate matrix (we don't know, because PoMo is flexible about its rates)
    if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
    {
        RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);
        return rm->getValue()[0].getNumberOfStates();
    }
    else if (q->getRevObject().isType( SiteMixtureModel::getClassTypeSpec() ) )
    {
        RevBayesCore::TypedDagNode< RevBayesCore::SiteMixtureModel >* mm = dagNodeForRevType<SiteMixtureModel>(q);
        return mm->getValue().getNumberOfStates();
    }
    else
    {
        RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
        return rm->getValue().getNumberOfStates();
    }

    return 1;
}

template <typename Dist>
RevBayesCore::TypedDistribution< RevBayesCore::AbstractHomologousDiscreteCharacterData >* Dist_phyloCTMC::setDistParameters(Dist* dist) const
{
    const std::string& dt = valueForRevType<RlString>(type);

    // get the parameters
    RevBayesCore::TypedDagNode<RevBayesCore::Tree>* tau = dagNodeForRevType<Tree>(tree);
    size_t nNodes = tau->getValue().getNumberOfNodes();

    RevBayesCore::TypedDagNode< RevBayesCore::RbVector<double> >* site_ratesNode = NULL;
    if ( site_rates != NULL && site_rates->getRevObject() != RevNullObject::getInstance() )
    {
        site_ratesNode = dagNodeForRevType<ModelVector<RealPos>>(site_rates);
    }
    
    const RevBayesCore::TypedDagNode< RevBayesCore::Simplex > *site_rates_probsNode = NULL;
    if ( site_rates_probs->getRevObject() != RevNullObject::getInstance() )
    {
        site_rates_probsNode = dagNodeForRevType<Simplex>(site_rates_probs);
    }
    if (site_rates_probsNode != NULL)
    {
        if (site_ratesNode == NULL)
        {
            throw RbException( "Provided site rates probs but not using site rates." );
        }
        else if (site_rates_probsNode->getValue().size() != site_ratesNode->getValue().size())
        {
            throw RbException( "The number of site rates probs does not match the number of site rates." );
        }
    }
    
    RevBayesCore::TypedDagNode< double >* p_invNode = NULL;
    if ( p_inv != NULL && p_inv->getRevObject() != RevNullObject::getInstance() )
    {
        p_invNode = dagNodeForRevType<Probability>(p_inv);
    }

    RevBayesCore::TypedDistribution< RevBayesCore::AbstractHomologousDiscreteCharacterData > *d = NULL;
    const RevBayesCore::TypedDagNode< RevBayesCore::Simplex > *rf = NULL;
    if ( root_frequencies->getRevObject() != RevNullObject::getInstance() )
    {
        rf = dagNodeForRevType<Simplex>(root_frequencies);
    }

    const RevBayesCore::TypedDagNode< RevBayesCore::Simplex > *sp = NULL;

    bool use_site_matrices = false;

    if ( site_matrices->getRevObject().isType( Simplex::getClassTypeSpec() ) )
    {
        use_site_matrices = true;

        sp = dagNodeForRevType<Simplex>(site_matrices);

        if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
        {
            RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);
            // sanity check
            if ( sp->getValue().size() != rm->getValue().size())
            {
                throw RbException( "The number of substitution matrices does not match the number of matrix probabilities" );
            }
        }
        else
        {
            throw RbException( "The number of substitution matrices does not match the number of matrix mixture probabilities" );
        }
    }
    else if ( site_matrices->getRevObject().isType( RlBoolean::getClassTypeSpec() ) )
    {
        use_site_matrices = dagNodeForRevType<RlBoolean>(site_matrices)->getValue();
    }

    // set the root frequencies (by default these are NULL so this is OK)
    dist->setRootFrequencies( rf );

    // set the probability for invariant site (by default this p_inv=0.0)
    dist->setPInv( p_invNode );

    // set the clock rates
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
    dist->setUseSiteMatrices(use_site_matrices, sp);

    // set the rate matrix
    if ( q->getRevObject().isType( ModelVector<RateGenerator>::getClassTypeSpec() ) )
    {
	RevBayesCore::TypedDagNode< RevBayesCore::RbVector<RevBayesCore::RateGenerator> >* rm = dagNodeForRevType<ModelVector<RateGenerator>>(q);
	if (use_site_matrices == false)
	{
	    // sanity check
	    if ( (nNodes-1) != rm->getValue().size())
	    {
		throw RbException( "The number of substitution matrices does not match the number of branches" );
	    }

	    // sanity check
	    if ( root_frequencies == NULL || root_frequencies->getRevObject() == RevNullObject::getInstance() )
	    {
		throw RbException( "If you provide branch-heterogeneous substitution matrices, then you also need to provide root frequencies." );
	    }
	}
	dist->setRateMatrix( rm );
    }
    else if (q->getRevObject().isType( SiteMixtureModel::getClassTypeSpec() ) )
    {
	RevBayesCore::TypedDagNode< RevBayesCore::SiteMixtureModel >* mm = dagNodeForRevType<SiteMixtureModel>(q);
	dist->setMixtureModel( mm );

	if ( root_frequencies and root_frequencies->getRevObject() != RevNullObject::getInstance() )
	    throw RbException()<<"dnPhyloCTMC: can't specify 'rootFrequencies' if Q if a SiteMixtureModel";

	if ( site_rates and site_rates->getRevObject() != RevNullObject::getInstance() )
	    throw RbException()<<"dnPhyloCTMC: can't specify 'siteRates' if Q if a SiteMixtureModel";

	if ( p_inv and p_inv->getRevObject() != RevNullObject::getInstance() )
	    throw RbException()<<"dnPhyloCTMC: can't specify 'pInv' if Q if a SiteMixtureModel";

	if ( site_matrices and site_matrices->getRevObject() != RevNullObject::getInstance() )
	    throw RbException()<<"dnPhyloCTMC: can't specify 'siteMatrices' if Q is a SiteMixtureModel";
    }
    else
    {
	RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm = dagNodeForRevType<RateGenerator>(q);
	dist->setRateMatrix( rm );
    }

    if ( site_ratesNode != NULL && site_ratesNode->getValue().size() > 0 )
    {
	dist->setSiteRates( site_ratesNode );
    }
        
    if ( site_rates_probsNode != NULL && site_rates_probsNode->getValue().size() > 0 )
    {
	dist->setSiteRatesProbs( site_rates_probsNode );
    }

    bool observation_error_prob_received = false;
    if (observation_error_probability->getRevObject() != RevNullObject::getInstance())
    {
      RevBayesCore::TypedDagNode<double> *obs_error = dagNodeForRevType<Probability>(observation_error_probability);

      dist->setObservationErrorProbability(obs_error);

      observation_error_prob_received = true;
    }
    if (observation_error_frequencies->getRevObject() != RevNullObject::getInstance())
    {
      if (observation_error_prob_received == false)
      {
        throw RbException("If you specify the observation error frequencies, then you also must specify the observation error probability!");
      }

      RevBayesCore::TypedDagNode<RevBayesCore::Simplex> *obs_error = dagNodeForRevType<Simplex>(observation_error_frequencies);
      dist->setObservationErrorFrequencies(obs_error);
    }

    return dist;
}

RevBayesCore::TypedDistribution< RevBayesCore::AbstractHomologousDiscreteCharacterData >* Dist_phyloCTMC::createDistribution( void ) const
{
    const std::string& dt = valueForRevType<RlString>(type);

    // get the parameters
    RevBayesCore::TypedDagNode<RevBayesCore::Tree>* tau = dagNodeForRevType<Tree>(tree);
    size_t n = size_t( valueForRevType<Natural>(nSites) );
    bool ambig = valueForRevType<RlBoolean>(treatAmbiguousAsGap);
    const RevBayesCore::RbVector<std::string>& codings = valueForRevType<ModelVector<RlString>>(coding);
    bool internal = valueForRevType<RlBoolean>(storeInternalNodes);
    bool gapmatch = valueForRevType<RlBoolean>(gapMatchClamped);

    if ( codings.size() > 1 && !(dt == "Binary" || dt == "Restriction") )
    {
        throw RbException( "Codings can only be combined for Binary/Restriction datatypes" );
    }

    if ( !(dt == "Binary" || dt == "Restriction" || dt == "Standard") && codings[0] != "all")
    {
        throw RbException( "Ascertainment bias correction only supported with Standard and Binary/Restriction datatypes" );
    }

    if ( dt == "DNA" )
    {
        RevBayesCore::PhyloCTMCSiteHomogeneousNucleotide<RevBayesCore::DnaState> *dist = new RevBayesCore::PhyloCTMCSiteHomogeneousNucleotide<RevBayesCore::DnaState>(tau, true, n, ambig, internal, gapmatch);

	return setDistParameters(dist);
    }
    else if ( dt == "RNA" )
    {
        RevBayesCore::PhyloCTMCSiteHomogeneousNucleotide<RevBayesCore::RnaState> *dist = new RevBayesCore::PhyloCTMCSiteHomogeneousNucleotide<RevBayesCore::RnaState>(tau, true, n, ambig, internal, gapmatch);

        return setDistParameters(dist);
    }
    else if ( dt == "AA" || dt == "Protein" )
    {
        RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::AminoAcidState> *dist = new RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::AminoAcidState>(tau, 20, true, n, ambig, internal, gapmatch);

        return setDistParameters(dist);
    }
    else if ( dt == "Codon" )
    {
        RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::CodonState> *dist = new RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::CodonState>(tau, 61, true, n, ambig, internal, gapmatch);
        
        return setDistParameters(dist);
    }
    else if ( dt == "Doublet" )
    {
        auto dist = new RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::DoubletState>(tau, 16, true, n, ambig, internal, gapmatch);

        return setDistParameters(dist);
    }
    else if ( dt == "PoMo" )
    {
        // we get the number of states from the rate matrix (we don't know, because PoMo is flexible about its rates)
	int nChars = computeNumberOfStates();

        RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::PoMoState> *dist = new RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::PoMoState>(tau, nChars, !true, n, ambig, internal, gapmatch);

        return setDistParameters(dist);
    }
    else if ( dt == "Standard" )
    {
        // we get the number of states from the rates matrix
	int nChars = computeNumberOfStates();

        int cd = RevBayesCore::AscertainmentBias::ALL;
        // split the coding option on "|"
        if (codings[0] == "informative")
        {
            cd = RevBayesCore::AscertainmentBias::INFORMATIVE;
        }
        else if (codings[0] == "variable")
        {
            cd = RevBayesCore::AscertainmentBias::VARIABLE;
        }
        else if (codings[0] != "all")
        {
            std::stringstream ss;
            ss << "Invalid coding option \"" << codings[0] << "\"\n";
            ss << "\tAvailable Standard state codings: all, informative, variable\n";
            ss << "\tDefault: all.\n";
            throw RbException(ss.str());
        }

        RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::StandardState> *dist;
        if (cd == RevBayesCore::AscertainmentBias::ALL)
        {
            dist = new RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::StandardState>(tau, nChars, true, n, ambig, internal, gapmatch);
        }
        else
        {
            dist = new RevBayesCore::PhyloCTMCSiteHomogeneousConditional<RevBayesCore::StandardState>(tau, nChars, true, n, ambig, RevBayesCore::AscertainmentBias::Coding(cd), internal, gapmatch);
        }

        return setDistParameters(dist);
    }
    else if ( dt == "NaturalNumbers" )
    {
        // we get the number of states from the rates matrix
	int nChars = computeNumberOfStates();

        RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::NaturalNumbersState> *dist = new RevBayesCore::PhyloCTMCSiteHomogeneous<RevBayesCore::NaturalNumbersState>(tau, nChars, true, n, ambig, internal, gapmatch);

	return setDistParameters(dist);
    }
    else if ( dt == "Binary" || dt == "Restriction" )
    {
        // we get the number of states from the rates matrix
	int nChars = computeNumberOfStates();

        // sanity check
        if ( nChars != 2 )
        {
            throw RbException( "Only binary characters allowed for type=Binary/Restriction" );
        }

        // set the flags for each coding
        int cd = RevBayesCore::AscertainmentBias::ALL;
        for (size_t i = 0; i < codings.size(); i++)
        {
            if (codings[i] == "noabsencesites")
            {
                cd |= RevBayesCore::BinaryAscertainmentBias::NOABSENCESITES;
            }
            else if (codings[i] == "nopresencesites")
            {
                cd |= RevBayesCore::BinaryAscertainmentBias::NOPRESENCESITES;
            }
            else if (codings[i] == "informative")
            {
                cd |= RevBayesCore::AscertainmentBias::INFORMATIVE;
            }
            else if (codings[i] == "variable")
            {
                cd |= RevBayesCore::AscertainmentBias::VARIABLE;
            }
            else if (codings[i] == "nosingletonpresence")
            {
                cd |= RevBayesCore::BinaryAscertainmentBias::NOSINGLETONPRESENCE;
            }
            else if (codings[i] == "nosingletonabsence")
            {
                cd |= RevBayesCore::BinaryAscertainmentBias::NOSINGLETONABSENCE;
            }
            else if (codings[i] == "nosingletons")
            {
                cd |= RevBayesCore::BinaryAscertainmentBias::NOSINGLETONS;
            }
            else if (codings[i] != "all")
            {
                std::stringstream ss;
                ss << "Invalid coding option \"" << codings[i] << "\"\n";
                ss << "\tAvailable Binary state codings: all, noabsencesites, nopresencesites, informative, variable, nosingletonpresence, nosingletonabsence, nosingletons\n";
                ss << "\tDefault: all. Codings are combined using the vertical bar \'|\'\n";
                throw RbException(ss.str());
            }
        }

        // Excluding both constant patterns is exactly variable coding for two Standard states.
        if (cd == RevBayesCore::BinaryAscertainmentBias::VARIABLE)
        {
            auto* dist = new RevBayesCore::PhyloCTMCSiteHomogeneousConditional<RevBayesCore::StandardState>(
                tau, nChars, true, n, ambig, RevBayesCore::AscertainmentBias::VARIABLE, internal, gapmatch);
            return setDistParameters(dist);
        }

        RevBayesCore::PhyloCTMCSiteHomogeneousBinary *dist = new RevBayesCore::PhyloCTMCSiteHomogeneousBinary(tau, true, (size_t)n, ambig, RevBayesCore::BinaryAscertainmentBias::Coding(cd), internal, gapmatch);

        return setDistParameters(dist);
    }

    return nullptr;
}



/* Get Rev type of object */
const std::string& Dist_phyloCTMC::getClassType(void)
{

    static std::string rev_type = "Dist_phyloCTMC";

    return rev_type;
}

/* Get class type spec describing type of object */
const TypeSpec& Dist_phyloCTMC::getClassTypeSpec(void)
{

    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( TypedDistribution<AbstractHomologousDiscreteCharacterData>::getClassTypeSpec() ) );

    return rev_type_spec;
}


/**
 * Get the Rev name for the distribution.
 * This name is used for the constructor and the distribution functions,
 * such as the density and random value function
 *
 * \return Rev name of constructor function.
 */
std::string Dist_phyloCTMC::getDistributionFunctionName( void ) const
{
    // create a distribution name variable that is the same for all instance of this class
    std::string d_name = "PhyloCTMC";
    
    return d_name;
}


MethodTable Dist_phyloCTMC::getDistributionMethods( void ) const
{
    
    MethodTable methods = TypedDistribution<AbstractHomologousDiscreteCharacterData>::getDistributionMethods();
    
    // member functions
    ArgumentRules siteLikelihoodsArgRules;
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_phyloCTMC, ModelVector<Real> >>("siteLikelihoods", variable, std::move(siteLikelihoodsArgRules), true) );
    
    // f(Xh,rk|theta); returning a matrixreal where each row corresponds a site and each column corresponds an array (length = (num_site_rates + pInv != 0)) of rate categories [site_rate_index + pInv != 0] with the first element under inv if pInv > 0
    ArgumentRules siteRateLikelihoodsArgRules;
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_phyloCTMC, MatrixReal >>("siteRateLikelihoods", variable, std::move(siteRateLikelihoodsArgRules), true) );
    
    // f(Xh,mk|theta); returning a matrixreal where each row corresponds a site and each column corresponds an array (length = ((num_site_rates + pInv != 0) * num_site_matrices)) of mixture categories [(site_rate_index + pInv != 0) * num_site_matrices + site_matrix_index] with the first num_site_matrices elements under inv if pInv > 0
    ArgumentRules siteMixtureLikelihoodsArgRules;
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_phyloCTMC, MatrixReal >>("siteMixtureLikelihoods", variable, std::move(siteMixtureLikelihoodsArgRules), true) );
    
    ArgumentRules siteRatesArgRules;
    
    std::vector<std::string> optionsMethod;
    optionsMethod.push_back( "sampling" );
    optionsMethod.push_back( "weightedAverage" );
    siteRatesArgRules.push_back( std::make_shared<const OptionRule>( "estimateMethod", std::make_unique<RlString>("sampling") , optionsMethod, "The method used to estimate the site specific rate." ) );
    
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_phyloCTMC, ModelVector<RealPos> >>("siteRates", variable, std::move(siteRatesArgRules), true) );
    
    return methods;
}


/** Return member rules (no members) */
const MemberRules& Dist_phyloCTMC::getParameterRules(void) const
{

    static MemberRules dist_member_rules;
    static bool rules_set = false;

    if ( !rules_set )
    {
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "tree", Tree::getClassTypeSpec(), "The tree along which the process evolves.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );

        std::vector<TypeSpec> rateMatrixTypes;
        rateMatrixTypes.push_back( RateGenerator::getClassTypeSpec() );
        rateMatrixTypes.push_back( ModelVector<RateGenerator>::getClassTypeSpec() );
        rateMatrixTypes.push_back( SiteMixtureModel::getClassTypeSpec() );
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "Q", rateMatrixTypes, "The global, branch-specific or site-mixture rate matrices.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );

        // optional argument for the root frequencies
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "rootFrequencies", Simplex::getClassTypeSpec(), "The root specific frequencies of the characters, if applicable.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );

        std::vector<TypeSpec> branchRateTypes;
        branchRateTypes.push_back( RealPos::getClassTypeSpec() );
        branchRateTypes.push_back( ModelVector<RealPos>::getClassTypeSpec() );
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "branchRates", branchRateTypes, "The global or branch-specific rate multipliers.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, std::make_unique<RealPos>(1.0) ) );

        //dist_member_rules.push_back( new ArgumentRule( "siteMatrices", RlBoolean::getClassTypeSpec(), "Treat Q as vector of site mixture categories instead of branch-specific matrices?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, new RlBoolean( false ) ) );
        std::vector<TypeSpec> matrix_probs_types;
        matrix_probs_types.push_back(Simplex::getClassTypeSpec());
        matrix_probs_types.push_back(RlBoolean::getClassTypeSpec());

        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "siteMatrices", matrix_probs_types, "Simplex of site matrix mixture probabilities. Treats Q as vector of site mixture categories instead of branch-specific matrices.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "siteRates", ModelVector<RealPos>::getClassTypeSpec(), "The rate categories for the sites.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "siteRatesProbs", Simplex::getClassTypeSpec(), "The probability weights of rate categories for the sites.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "pInv", Probability::getClassTypeSpec(), "The probability of a site being invariant.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "observationErrorProbability", Probability::getClassTypeSpec(), "The observational error probability.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "observationErrorFrequencies", Simplex::getClassTypeSpec(), "The observational error frequencies of the states once there was an observation error.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "nSites", Natural::getClassTypeSpec(), "The number of sites, used for simulation.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>() ) );

        std::vector<std::string> options;
        options.push_back( "DNA" );
        options.push_back( "RNA" );
        options.push_back( "AA" );
        options.push_back( "Codon" );
        options.push_back( "Doublet" );
        options.push_back( "PoMo" );
        options.push_back( "Protein" );
        options.push_back( "Standard" );
        options.push_back( "NaturalNumbers" );
        options.push_back( "Binary" );
        options.push_back( "Restriction" );
        dist_member_rules.push_back( std::make_shared<const OptionRule>( "type", std::make_unique<RlString>("DNA") , options, "The data type, used for simulation and initialization." ) );

        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "treatAmbiguousAsGap", RlBoolean::getClassTypeSpec(), "Should we treat ambiguous characters as gaps/missing?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );

        std::vector<std::string> codingOptions = {"all", "noabsencesites", "nopresencesites", "informative", "variable", "nosingletonpresence", "nosingletonabsence", "nosingletons"};
        dist_member_rules.push_back(std::make_shared<const MultiOptionRule>(
            "coding", std::make_unique<RlString>("all"), codingOptions, "|", "What character patterns have been sampled?"));

        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "storeInternalNodes", RlBoolean::getClassTypeSpec(), "Should we store internal node states in the character matrix?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
        
        dist_member_rules.push_back( std::make_shared<const ArgumentRule>( "gapMatchClamped", RlBoolean::getClassTypeSpec(), "Should we set the simulated character to be gap or missing if the corresponding character in the clamped matrix is gap or missing?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );

        rules_set = true;
    }

    return dist_member_rules;
}


const TypeSpec& Dist_phyloCTMC::getTypeSpec( void ) const
{

    static TypeSpec ts = getClassTypeSpec();

    return ts;
}


/** Print value for user */
void Dist_phyloCTMC::printValue(std::ostream& o) const
{

    o << "Character-State-Evolution-Along-Tree Process(tree=";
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
    o << ", branchRates=";
    if ( rate != NULL )
    {
        o << rate->getName();
    }
    else
    {
        o << "?";
    }
    o << ", site_rates=";
    if ( site_rates != NULL )
    {
        o << site_rates->getName();
    }
    else
    {
        o << "?";
    }
    o << ", site_rates_probs=";
    if ( site_rates_probs != NULL )
    {
        o << site_rates_probs->getName();
    }
    else
    {
        o << "?";
    }
    o << ", site_matrices=";
    if ( site_matrices != NULL )
    {
        o << site_matrices->getName();
    }
    else
    {
        o << "?";
    }
    o << ", p_inv=";
    if ( p_inv != NULL )
    {
        o << p_inv->getName();
    }
    else
    {
        o << "?";
    }
    o << ", observationErrorProbability=";
    if ( observation_error_probability != NULL )
    {
        o << observation_error_probability->getName();
    }
    else
    {
        o << "?";
    }
    o << ", observationErrorFrequencies=";
    if ( observation_error_frequencies != NULL )
    {
        o << observation_error_frequencies->getName();
    }
    else
    {
        o << "?";
    }
    o << ", nSites=";
    if ( nSites != NULL )
    {
        o << nSites->getName();
    }
    else
    {
        o << "?";
    }
    o << ")";

}


/** Set a member variable */
void Dist_phyloCTMC::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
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
        root_frequencies = var;
    }
    else if ( name == "branchRates" )
    {
        rate = var;
    }
    else if ( name == "siteRates" )
    {
        site_rates = var;
    }
    else if ( name == "siteRatesProbs" )
    {
        site_rates_probs = var;
    }
    else if ( name == "siteMatrices" )
    {
        site_matrices = var;
    }
    else if ( name == "pInv" )
    {
        p_inv = var;
    }
    else if ( name == "observationErrorProbability" )
    {
        observation_error_probability = var;
    }
    else if ( name == "observationErrorFrequencies" )
    {
        observation_error_frequencies = var;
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
    else if ( name == "storeInternalNodes" )
    {
        storeInternalNodes = var;
    }
    else if ( name == "gapMatchClamped" )
    {
        gapMatchClamped = var;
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
