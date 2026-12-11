#include <utility>
#include <memory>
#include "RevTypeUtilities.h"
#include <cstddef>
#include <ostream>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "DistributionBeta.h"
#include "Mcmc.h"
#include "ModelVector.h"
#include "Natural.h"
#include "PowerPosteriorAnalysis.h"
#include "Probability.h"
#include "RevObject.h"
#include "RealPos.h"
#include "RevNullObject.h"
#include "RlModel.h"
#include "RlMonitor.h"
#include "RlMove.h"
#include "RlPowerPosteriorAnalysis.h"
#include "RlString.h"
#include "TypeSpec.h"
#include "WorkspaceVector.h"
#include "Argument.h"
#include "MemberProcedure.h"
#include "MethodTable.h"
#include "ModelObject.h"
#include "Monitor.h"
#include "Move.h"
#include "RbVector.h"
#include "RbVectorImpl.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlUtils.h"
#include "TypedDagNode.h"
#include "WorkspaceToCoreWrapperObject.h"

namespace RevBayesCore { class Model; }


using namespace RevLanguage;

PowerPosteriorAnalysis::PowerPosteriorAnalysis() : WorkspaceToCoreWrapperObject<RevBayesCore::PowerPosteriorAnalysis>()
{

    ArgumentRules run_arg_rules;
    run_arg_rules.push_back( std::make_shared<const ArgumentRule>("generations", Natural::getClassTypeSpec(), "The number of generations to run.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    run_arg_rules.push_back( std::make_shared<const ArgumentRule>("burninFraction", Probability::getClassTypeSpec(), "The fraction of samples to discard.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.25) ) );
    run_arg_rules.push_back( std::make_shared<const ArgumentRule>("preburninGenerations", Natural::getClassTypeSpec(), "The number of generations to run as pre-burnin when parameter tuning is done.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, nullptr ) );
    run_arg_rules.push_back( std::make_shared<const ArgumentRule>("tuningInterval", Natural::getClassTypeSpec(), "The number of generations to run.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(100) ) );
    run_arg_rules.push_back( std::make_shared<const ArgumentRule>("checkpointFile", RlString::getClassTypeSpec(), "The filename for the checkpoint file.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlString>("") ) );
    run_arg_rules.push_back( std::make_shared<const ArgumentRule>("checkpointInterval", Natural::getClassTypeSpec(), "The interval when to write parameters values to a file for checkpointing.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(0) ) );
    // Retain the local sequence so runOneStone can inherit these same immutable rules.
    methods.addFunction( std::make_unique<MemberProcedure>("run", RlUtils::Void, run_arg_rules) );
    
    ArgumentRules run_one_stone_arg_rules;
    run_one_stone_arg_rules.push_back( std::make_shared<const ArgumentRule>("index", Natural::getClassTypeSpec(), "Index of the stone/power to run.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    run_one_stone_arg_rules.insert( run_one_stone_arg_rules.end(), run_arg_rules.begin(), run_arg_rules.end() );
    methods.addFunction( std::make_unique<MemberProcedure>("runOneStone", RlUtils::Void, std::move(run_one_stone_arg_rules)) );
    
    ArgumentRules summarize_arg_rules;
    methods.addFunction( std::make_unique<MemberProcedure>("summarize", RlUtils::Void, std::move(summarize_arg_rules)) );

    ArgumentRules burnin_arg_rules;
    burnin_arg_rules.push_back( std::make_shared<const ArgumentRule>("generations"   , Natural::getClassTypeSpec(), "The number of generations to run. Can be omitted when resuming from a checkpoint to complete the originally planned length.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, nullptr ) );
    burnin_arg_rules.push_back( std::make_shared<const ArgumentRule>("tuningInterval", Natural::getClassTypeSpec(), "The frequency at which the moves are tuned (usually between 50 and 1000).", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    burnin_arg_rules.push_back( std::make_shared<const ArgumentRule>("checkpointFile", RlString::getClassTypeSpec(), "The filename for the checkpoint file.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlString>("") ) );
    burnin_arg_rules.push_back( std::make_shared<const ArgumentRule>("checkpointInterval", Natural::getClassTypeSpec(), "The interval when to write parameters values to a file for checkpointing.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(0) ) );
    methods.addFunction( std::make_unique<MemberProcedure>("burnin", RlUtils::Void, std::move(burnin_arg_rules)) );

    ArgumentRules init_from_ckp_rules;
    std::vector<TypeSpec> index_types;
    index_types.push_back( Natural::getClassTypeSpec() );
    index_types.push_back( ModelVector<Natural>::getClassTypeSpec() );
    index_types.push_back( ModelVector< ModelVector<Natural> >::getClassTypeSpec() );
    init_from_ckp_rules.push_back( std::make_shared<const ArgumentRule>("checkpointFile", RlString::getClassTypeSpec(), "The checkpoint file base name.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    init_from_ckp_rules.push_back( std::make_shared<const ArgumentRule>("stones", index_types, "1-based index, vector, or nested vector; for nested layouts only the first index in each inner vector requires a checkpoint file. Not required when resuming the pre-burnin.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, nullptr ) );
    methods.addFunction( std::make_unique<MemberProcedure>("initializeFromCheckpoint", RlUtils::Void, std::move(init_from_ckp_rules)) );

}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
PowerPosteriorAnalysis* PowerPosteriorAnalysis::clone(void) const
{

	return new PowerPosteriorAnalysis(*this);
}


void PowerPosteriorAnalysis::constructInternalObject( void )
{
    // we free the memory first
    delete value;

    // now allocate a new sliding move
    const RevBayesCore::Model&                      mdl     = valueForRevType<Model>(model);
    const WorkspaceVector<Move>&                    rlmvs   = objectForRevType<WorkspaceVector<Move>>(moves);
    const WorkspaceVector<Monitor>&                 rlmntr  = objectForRevType<WorkspaceVector<Monitor>>(monitors);
    RevBayesCore::RbVector<RevBayesCore::Monitor>   mntr;
    for ( size_t i = 0; i < rlmntr.size(); ++i )
    {
        mntr.push_back( rlmntr[i].getValue() );
    }
    RevBayesCore::RbVector<RevBayesCore::Move>      mvs;
    for ( size_t i = 0; i < rlmvs.size(); ++i )
    {
        mvs.push_back( rlmvs[i].getValue() );
    }
    const std::string&                              fn      = valueForRevType<RlString>(filename);
    const double                                    alpha   = valueForRevType<RealPos>(alphaVal);
    const int                                       sf      = (int)valueForRevType<Natural>(sampFreq);
    const int                                       k       = (int)valueForRevType<Natural>(proc_per_lik);

    RevBayesCore::Mcmc *m = new RevBayesCore::Mcmc(mdl, mvs, mntr);
    m->setScheduleType( "random" );

    value = new RevBayesCore::PowerPosteriorAnalysis( m, fn, size_t(k) );

    std::vector<double> beta;
    if ( powers->getRevObject() != RevNullObject::getInstance() )
    {
        beta = valueForRevType<ModelVector<RealPos>>(powers);
    }
    else
    {
        int k = (int)valueForRevType<Natural>(cats);
        for (int i = k - 1; i >= 0; --i) // subtract 1 to account for the difference between 1-based and 0-based indexing
        {
            double b = RevBayesCore::RbStatistics::Beta::quantile(alpha, 1.0, i / double(k - 1));
            beta.push_back( b );
        }
    }

    value->setPowers( beta );
    value->setSampleFreq( sf );
}


/* Map calls to member methods */
RevPtr<RevVariable> PowerPosteriorAnalysis::executeMethod(std::string const &name, const std::vector<Argument> &args, bool &found)
{

    if (name == "run")
    {
        found = true;

        // get the member with a given index
        std::int64_t gen = valueForRevType<Natural>(args[0].getVariable());
        double burn_frac = valueForRevType<Probability>(args[1].getVariable());
        size_t preburn_gen = gen;
        if ( args[2].getVariable()->getRevObject() != RevNullObject::getInstance() )
        {
            preburn_gen = valueForRevType<Natural>(args[2].getVariable());
        }
        size_t tune_int = valueForRevType<Natural>(args[3].getVariable());
        const std::string ckp_file = valueForRevType<RlString>(args[4].getVariable());
        size_t ckp_int = valueForRevType<Natural>(args[5].getVariable());
        
        value->runAll( size_t(gen), burn_frac, preburn_gen, tune_int, ckp_file, ckp_int );

        return NULL;
    }
    else if (name == "runOneStone")
    {
        found = true;
        
        // subtract 1 to account for the difference between (user-facing / Rev) 1-based indexing and (internal / C++) 0-based indexing
        size_t ind = valueForRevType<Natural>(args[0].getVariable()) - 1;
        if (ind < 0 or ind > value->getPowers().size() - 1)
        {
            throw RbException() << "Index cannot be smaller than 1 or larger than " << value->getPowers().size() << ".";
        }
        std::int64_t gen = valueForRevType<Natural>(args[1].getVariable());
        double burn_frac = valueForRevType<Probability>(args[2].getVariable());
        size_t preburn_gen = gen;
        if ( args[3].getVariable()->getRevObject() != RevNullObject::getInstance() )
        {
            preburn_gen = valueForRevType<Natural>(args[3].getVariable());
        }
        size_t tune_int = valueForRevType<Natural>(args[4].getVariable());
        const std::string ckp_file = valueForRevType<RlString>(args[5].getVariable());
        size_t ckp_int = valueForRevType<Natural>(args[6].getVariable());
        
        value->runStone( ind, size_t(gen), burn_frac, preburn_gen, tune_int, true, ckp_file, ckp_int );
        value->setResumeFromCheckpoint( false );
        
        return NULL;
    }
    else if (name == "summarize")
    {
        found = true;
        
        value->summarizeStones();
        
        return NULL;
    }
    else if (name == "burnin")
    {
        found = true;

        // 'generations' is optional: when omitted (RevNullObject) while resuming from a checkpoint, the core layer runs the
        // global pre-burnin only until it reaches its originally planned length ("resume to target").
        bool gen_specified = ( args[0].getVariable()->getRevObject() != RevNullObject::getInstance() );
        size_t gen = 0;
        if ( gen_specified )
        {
            gen = (size_t)valueForRevType<Natural>(args[0].getVariable());
        }
        int tuningInterval = (size_t)valueForRevType<Natural>(args[1].getVariable());
        const std::string ckp_file = valueForRevType<RlString>(args[2].getVariable());
        size_t ckp_int = valueForRevType<Natural>(args[3].getVariable());
        
        value->burnin( gen, gen_specified, tuningInterval, ckp_file, ckp_int );

        return NULL;
    }
    else if ( name == "initializeFromCheckpoint")
    {
        found = true;
        
        const std::string &checkpoint_filename = valueForRevType<RlString>(args[0].getVariable());
        
        if ( args[1].getVariable()->getRevObject() == RevNullObject::getInstance() )
        {
            value->initializeFromCheckpoint( checkpoint_filename ); // first overloaad
        }
        else if ( args[1].getVariable()->getRevObject().isType( ModelVector< ModelVector<Natural> >::getClassTypeSpec() ) )
        {
            RevBayesCore::RbVector<RevBayesCore::RbVector<std::int64_t>> nmv;
            nmv = valueForRevType<ModelVector< ModelVector<Natural> >>(args[1].getVariable());

            std::vector<std::vector<size_t>> stone_sequences;
            for (size_t i = 0; i < nmv.size(); ++i)
            {
                std::vector<size_t> inner( nmv[i].size() );
                std::transform(nmv[i].begin(), nmv[i].end(), inner.begin(), [](std::int64_t x) { return (size_t)(x - 1); });
                
                for (size_t j = 0; j < inner.size(); ++j)
                {
                    if ( inner[j] < 0 or inner[j] > value->getPowers().size() - 1 )
                    {
                        throw RbException() << "Index cannot be smaller than 1 or larger than " << value->getPowers().size() << ".";
                    }
                }
                
                stone_sequences.push_back( inner );
            }
                
            value->initializeFromCheckpoint( checkpoint_filename, stone_sequences ); // second overload
        }
        else
        {
            std::vector<std::int64_t> mv;
            if ( args[1].getVariable()->getRevObject().isType( ModelVector<Natural>::getClassTypeSpec() ) )
            {
                mv = valueForRevType<ModelVector<Natural>>(args[1].getVariable());
            }
            else
            {
                std::int64_t index = valueForRevType<Natural>(args[1].getVariable());
                mv.push_back( index );
            }
            
            // subtract 1 to account for the difference between (user-facing / Rev) 1-based indexing and (internal / C++) 0-based indexing
            std::vector<size_t> stone_indices( mv.size() );
            std::transform(mv.begin(), mv.end(), stone_indices.begin(), [](std::int64_t x) { return (size_t)(x - 1); });
            
            for (size_t i = 0; i < stone_indices.size(); ++i)
            {
                if ( stone_indices[i] < 0 or stone_indices[i] > value->getPowers().size() - 1 )
                {
                    throw RbException() << "Index cannot be smaller than 1 or larger than " << value->getPowers().size() << ".";
                }
            }
            
            value->initializeFromCheckpoint( checkpoint_filename, stone_indices ); // third overload
        }
        
        return NULL;
    }

    return RevObject::executeMethod( name, args, found );
}


/** Get Rev type of object */
const std::string& PowerPosteriorAnalysis::getClassType(void)
{

    static std::string rev_type = "PowerPosteriorAnalysis";

	return rev_type;
}

/** Get class type spec describing type of object */
const TypeSpec& PowerPosteriorAnalysis::getClassTypeSpec(void)
{

    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( WorkspaceToCoreWrapperObject<RevBayesCore::PowerPosteriorAnalysis>::getClassTypeSpec() ) );

	return rev_type_spec;
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string PowerPosteriorAnalysis::getConstructorFunctionName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "powerPosterior";
    
    return c_name;
}


/** Return member rules (no members) */
const MemberRules& PowerPosteriorAnalysis::getParameterRules(void) const
{

    static MemberRules member_rules;
    static bool rules_set = false;

    if ( rules_set == false )
    {

        member_rules.push_back( std::make_shared<const ArgumentRule>("model"      , Model::getClassTypeSpec()                   , "The model graph.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>("moves"      , WorkspaceVector<Move>::getClassTypeSpec()   , "The vector moves to use.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>("monitors"   , WorkspaceVector<Monitor>::getClassTypeSpec(), "The monitors to call. Do not provide a screen monitor.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>("filename"   , RlString::getClassTypeSpec()                , "The name of the file for the likelihood samples.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>("powers"     , ModelVector<RealPos>::getClassTypeSpec()    , "A vector of powers.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, nullptr ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>("cats"       , Natural::getClassTypeSpec()                 , "Number of power posteriors (categories) to run if no powers are specified.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(100) ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>("alpha"      , RealPos::getClassTypeSpec()                 , "The alpha parameter of the beta distribution if no powers are specified.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RealPos>(0.2) ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>("sampleFreq" , Natural::getClassTypeSpec()                 , "The sampling frequency of the likelihood values.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(100) ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>("procPerLikelihood" , Natural::getClassTypeSpec()          , "Number of processors used to compute the likelihood.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(1) ) );

        rules_set = true;
    }

    return member_rules;
}


/** Get type spec */
const TypeSpec& PowerPosteriorAnalysis::getTypeSpec( void ) const
{

    static TypeSpec type_spec = getClassTypeSpec();

    return type_spec;
}


/** Get type spec */
void PowerPosteriorAnalysis::printValue(std::ostream &o) const
{

    o << "PowerPosterior";
}


/** Set a member variable */
void PowerPosteriorAnalysis::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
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
    else if ( name == "filename")
    {
        filename = var;
    }
    else if ( name == "cats")
    {
        cats = var;
    }
    else if ( name == "powers")
    {
        powers = var;
    }
    else if ( name == "alpha")
    {
        alphaVal = var;
    }
    else if ( name == "sampleFreq")
    {
        sampFreq = var;
    }
    else if ( name == "procPerLikelihood" )
    {
        proc_per_lik = var;
    }
    else
    {
        RevObject::setConstParameter(name, var);
    }
    
}
