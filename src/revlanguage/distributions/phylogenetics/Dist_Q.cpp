#include <memory>
#include "RevTypeUtilities.h"
#include <math.h>
#include <cstddef>
#include <ostream>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "BetaDistribution.h"
#include "Dist_Q.h"
#include "RbException.h"
#include "Real.h"
#include "RlString.h"
#include "RlSimplex.h"
#include "Probability.h"
#include "RlContinuousStochasticNode.h"
#include "DagMemberFunction.h"
#include "DeterministicNode.h"
#include "DynamicNode.h"
#include "RbHelpReference.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlDagMemberFunction.h"
#include "RlDeterministicNode.h"
#include "RlDistributionMemberFunction.h"
#include "RlStochasticNode.h"
#include "RlTypedDistribution.h"
#include "RlTypedFunction.h"
#include "StochasticNode.h"
#include "TypeSpec.h"
#include "TypedDagNode.h"
#include "TypedDistribution.h"
#include "TypedFunction.h"

namespace RevBayesCore { class ContinuousDistribution; }

using namespace RevLanguage;

Dist_Q::Dist_Q(void) : TypedDistribution<RateGenerator>() {
    
    setGuiDistributionName("Nucleotide Rate Matrix Mixture");
    setGuiDistributionToolTip("Mixture of time-reversible and non-reversible nucleotide rate matrices");
}

Dist_Q::~Dist_Q(void) {
    
}

Dist_Q* Dist_Q::clone(void) const {
    
    return new Dist_Q(*this);
}

RevBayesCore::QDistribution* Dist_Q::createDistribution(void) const {
    
    // get the parameters
    RevBayesCore::TypedDagNode<RevBayesCore::RbVector<double> >* a = dagNodeForRevType<ModelVector<RealPos>>(alpha);
        
    /* The prior odds on the two models, given as log(rho_R / rho_N). The two
       log weights are recovered from it in a form that stays accurate at any
       magnitude: writing them as log(1/(1+e^-d)) and log(e^-d/(1+e^-d)) and
       using log1p avoids the underflow that would occur if the log of one
       weight were recovered from the other by log1p(-exp(.)), which fails once
       the prior bias passes about 36 log units. That matters because the tuning of
       the model prior during burn-in can drive the odds far from even. */
    double delta = valueForRevType<Real>(lnPriorOdds);

    double logRhoReversible, logRhoNonReversible;
    if (delta > 0.0)
        {
        logRhoReversible    = -log1p( exp(-delta) );
        logRhoNonReversible = -delta - log1p( exp(-delta) );
        }
    else
        {
        logRhoReversible    = delta - log1p( exp(delta) );
        logRhoNonReversible = -log1p( exp(delta) );
        }

    /* Confining the chain to one model is how the two are measured separately, which
       is the only way to compare their likelihoods with none of the reversible-jump
       machinery involved. It also switches the jump moves off, because
       MPQRateMatrixProposal asks the distribution rather than keeping its own flag. */
    const std::string& fm = valueForRevType<RlString>(fixedModel);
    RevBayesCore::QDistribution::FIXED_MODEL fixed = RevBayesCore::QDistribution::FREE;
    if ( fm == "reversible" )
        fixed = RevBayesCore::QDistribution::REVERSIBLE_ONLY;
    else if ( fm == "nonreversible" )
        fixed = RevBayesCore::QDistribution::NON_REVERSIBLE_ONLY;
    else if ( fm != "free" )
        throw RbException("The 'fixedModel' argument of dnNucleotideRateMatrixMixture must be \"free\", \"reversible\" or \"nonreversible\".");

    RevBayesCore::QDistribution* d = new RevBayesCore::QDistribution(a, logRhoReversible, logRhoNonReversible, fixed);
    return d;
}

RateMatrix* Dist_Q::createRandomVariable(void) const {
    
    // as in TypedDistribution<rlType>::createRandomVariable, but returning a RateMatrix
    RevBayesCore::TypedDistribution<RevBayesCore::RateGenerator>* d = createDistribution();
    Dist_Q* rl_dist_copy = this->clone();
    RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rv  = new StochasticNode<RevBayesCore::RateGenerator>("", d, rl_dist_copy );

    RateMatrix* rl_rv = new RateMatrix(rv);
    rl_dist_copy->setVariable( rl_rv );
    rl_rv->addMethods( rl_dist_copy->getDistributionMethods() );

    return rl_rv;
}

/* Get Rev type of object */
const std::string& Dist_Q::getClassType(void) {
    
    static std::string rev_type = "Dist_Q";
    return rev_type;
}

/* Get class type spec describing type of object */
const TypeSpec& Dist_Q::getClassTypeSpec(void) {
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( TypedDistribution<RateGenerator>::getClassTypeSpec() ) );
    return rev_type_spec;
}

/**
 * Get the Rev name for the distribution.
 * This name is used for the constructor and the distribution functions,
 * such as the density and random value function
 *
 * \return Rev name of constructor function.
 */
std::string Dist_Q::getDistributionFunctionName(void) const {

    // create a distribution name variable that is the same for all instance of this class
    std::string d_name = "NucleotideRateMatrixMixture";
    return d_name;
}

MethodTable Dist_Q::getDistributionMethods(void) const {
    
    MethodTable methods = TypedDistribution< RateGenerator >::getDistributionMethods();
    
    // member functions
    ArgumentRules* get_reversibility_arg_rules = new ArgumentRules();
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_Q, RlBoolean >>("isReversible", this->variable, get_reversibility_arg_rules, true) );

    ArgumentRules* get_pi_arg_rules = new ArgumentRules();
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_Q, Simplex >>("getPi", this->variable, get_pi_arg_rules, true) );

    ArgumentRules* get_rates_arg_rules = new ArgumentRules();
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_Q, ModelVector<RealPos> >>("getRates", this->variable, get_rates_arg_rules, true) );

    ArgumentRules* get_u_arg_rules = new ArgumentRules();
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_Q, ModelVector<Probability> >>("getU", this->variable, get_u_arg_rules, true) );

    /* The prior on the model indicator. These matter when the prior is being
       tuned by mvMPQRateMatrix(tuneModelPrior=TRUE), because the sampled model
       frequencies can only be turned back into a Bayes factor if the prior odds
       that produced them are known:

           BF_NR = (p_N / p_R) * exp(lnPriorOdds)

       Monitor lnPriorOdds alongside isReversible and the tuned value is on record
       with the samples it produced. */
    ArgumentRules* get_ln_prior_odds_arg_rules = new ArgumentRules();
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_Q, Real >>("lnPriorOdds", this->variable, get_ln_prior_odds_arg_rules, true) );

    ArgumentRules* get_ln_rho_rev_arg_rules = new ArgumentRules();
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_Q, Real >>("lnRhoReversible", this->variable, get_ln_rho_rev_arg_rules, true) );

    ArgumentRules* get_ln_rho_nonrev_arg_rules = new ArgumentRules();
    methods.addFunction( std::make_unique<DistributionMemberFunction<Dist_Q, Real >>("lnRhoNonReversible", this->variable, get_ln_rho_nonrev_arg_rules, true) );

    return methods;
}

/** Return member rules (no members) */
const MemberRules& Dist_Q::getParameterRules(void) const {
    
    static MemberRules distQMemberRules;
    static bool rulesSet = false;
    
    if (!rulesSet)
        {
        distQMemberRules.push_back( std::make_shared<const ArgumentRule>( "alpha",  ModelVector<RealPos>::getClassTypeSpec(), "The alpha shape parameter.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
        distQMemberRules.push_back( std::make_shared<const ArgumentRule>( "fixedModel" , RlString::getClassTypeSpec(), "Confine the chain to one model: \"free\" (the default) lets the reversible jump operate, while \"reversible\" or \"nonreversible\" starts the chain in that model and suppresses the jump moves entirely. Use this to measure the two models separately.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlString>("free") ) );
        distQMemberRules.push_back( std::make_shared<const ArgumentRule>( "lnPriorOdds" , Real::getClassTypeSpec(), "The prior odds on the model indicator, as log(rho_R/rho_N), where rho_R and rho_N are the prior probabilities of the time-reversible and non-reversible models. The default of zero gives the two models equal prior probability. A positive value favours the time-reversible model. The odds are held fixed unless the move is given tuneModelPrior=TRUE, in which case they are adapted during burn-in and then frozen.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Real>(0.0) ) );
        rulesSet = true;
        }
    
    return distQMemberRules;
}

const TypeSpec& Dist_Q::getTypeSpec(void) const {
    
    static TypeSpec ts = getClassTypeSpec();
    return ts;
}

/** Print value for user */
void Dist_Q::printValue(std::ostream& o) const {
    
    o << "NucleotideRateMatrixMixture(alpha=";
    if ( alpha != NULL )
        {
        o << alpha->getName();
        }
    else
        {
        o << "?";
        }
    o << ", lnPriorOdds=";
    if ( lnPriorOdds != NULL )
        {
        o << lnPriorOdds->getName();
        }
    else
        {
        o << "?";
        }
    o << ")";
}

/** Set a member variable */
void Dist_Q::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var) {
        
    if (name == "alpha")
        {
        alpha = var;
        }
    else if (name == "lnPriorOdds")
        {
        lnPriorOdds = var;
        }
    else if (name == "fixedModel")
        {
        fixedModel = var;
        }
    else
        {
        TypedDistribution<RateGenerator>::setConstParameter(name, var);
        }
}
