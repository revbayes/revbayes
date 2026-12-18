#include "Dist_phyloPIP.h"

#include "ArgumentRules.h"
#include "PhyloPIP.h"
#include "TypeSpec.h"

using namespace RevLanguage;


Dist_phyloPIP::Dist_phyloPIP(void) : Dist_phyloIndelProcess()
{

}


Dist_phyloPIP::~Dist_phyloPIP(void)
{

}


/**
 * Create an independent clone of the object.
 */
Dist_phyloPIP* Dist_phyloPIP::clone(void) const
{

    return new Dist_phyloPIP(*this);
}


/* Get Rev type of object */
const std::string& Dist_phyloPIP::getClassType(void)
{

    static std::string rev_type = "Dist_phyloPIP";

    return rev_type;
}


/* Get class type spec describing type of object */
const TypeSpec& Dist_phyloPIP::getClassTypeSpec(void)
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
std::string Dist_phyloPIP::getDistributionFunctionName(void) const
{

    // create a distribution name variable that is the same for all instance of this class
    std::string d_name = "PhyloPIP";

    return d_name;
}


/** Return member rules */
const MemberRules& Dist_phyloPIP::getParameterRules(void) const
{

    static MemberRules dist_member_rules;
    static bool rules_set = false;

    if ( !rules_set )
    {
        addParameterRules( dist_member_rules, "The rate at which a new residue is inserted into the sequence, whatever its length. It need not be less than the deletion rate." );
        rules_set = true;
    }

    return dist_member_rules;
}


/**
 * Get the type spec of the instance.
 */
const TypeSpec& Dist_phyloPIP::getTypeSpec(void) const
{

    static TypeSpec ts = getClassTypeSpec();

    return ts;
}


/**
 * Make the core distribution: the Poisson Indel Process.
 */
RevBayesCore::AbstractPhyloIndelProcess* Dist_phyloPIP::makeDistribution(RevBayesCore::TypedDagNode<RevBayesCore::Tree>* tau, RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm,
                                                                         RevBayesCore::TypedDagNode<double>* lambda, RevBayesCore::TypedDagNode<double>* mu,
                                                                         RevBayesCore::AbstractHomologousDiscreteCharacterData* empty, RevBayesCore::AbstractDiscreteTaxonData* row) const
{

    return new RevBayesCore::PhyloPIP(tau, rm, lambda, mu, empty, row);
}
