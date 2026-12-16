#include "Dist_phyloTKF91.h"

#include "ArgumentRules.h"
#include "PhyloTKF91.h"
#include "TypeSpec.h"

using namespace RevLanguage;


Dist_phyloTKF91::Dist_phyloTKF91(void) : Dist_phyloIndelProcess()
{

}


Dist_phyloTKF91::~Dist_phyloTKF91(void)
{

}


/**
 * Create an independent clone of the object.
 */
Dist_phyloTKF91* Dist_phyloTKF91::clone(void) const
{

    return new Dist_phyloTKF91(*this);
}


/* Get Rev type of object */
const std::string& Dist_phyloTKF91::getClassType(void)
{

    static std::string rev_type = "Dist_phyloTKF91";

    return rev_type;
}


/* Get class type spec describing type of object */
const TypeSpec& Dist_phyloTKF91::getClassTypeSpec(void)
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
std::string Dist_phyloTKF91::getDistributionFunctionName(void) const
{

    // create a distribution name variable that is the same for all instance of this class
    std::string d_name = "PhyloTKF91";

    return d_name;
}


/** Return member rules */
const MemberRules& Dist_phyloTKF91::getParameterRules(void) const
{

    static MemberRules dist_member_rules;
    static bool rules_set = false;

    if ( !rules_set )
    {
        addParameterRules( dist_member_rules, "The rate at which a new residue is inserted next to a residue. It must be less than the deletion rate." );
        rules_set = true;
    }

    return dist_member_rules;
}


/**
 * Get the type spec of the instance.
 */
const TypeSpec& Dist_phyloTKF91::getTypeSpec(void) const
{

    static TypeSpec ts = getClassTypeSpec();

    return ts;
}


/**
 * Make the core distribution: the TKF91 model.
 */
RevBayesCore::AbstractPhyloIndelProcess* Dist_phyloTKF91::makeDistribution(RevBayesCore::TypedDagNode<RevBayesCore::Tree>* tau, RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm,
                                                                           RevBayesCore::TypedDagNode<double>* lambda, RevBayesCore::TypedDagNode<double>* mu,
                                                                           RevBayesCore::AbstractHomologousDiscreteCharacterData* empty, RevBayesCore::AbstractDiscreteTaxonData* row) const
{

    return new RevBayesCore::PhyloTKF91(tau, rm, lambda, mu, empty, row);
}
