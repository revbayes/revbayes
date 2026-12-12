#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <cstddef>
#include <ostream>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "MetropolisHastingsMove.h"
#include "Move_NodeRateTimeSlideUniform.h"
#include "ModelVector.h"
#include "NodeRateTimeSlideUniformProposal.h"
#include "RbException.h"
#include "RealPos.h"
#include "RevObject.h"
#include "RlTimeTree.h"
#include "TypedDagNode.h"
#include "TypeSpec.h"
#include "DagNode.h"
#include "ModelObject.h"
#include "Move.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlMove.h"
#include "StochasticNode.h"

namespace RevBayesCore { class Proposal; }
namespace RevBayesCore { class Tree; }
namespace RevBayesCore { template <class valueType> class RbVector; }


using namespace RevLanguage;

Move_NodeRateTimeSlideUniform::Move_NodeRateTimeSlideUniform() : Move()
{
    
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Move_NodeRateTimeSlideUniform* Move_NodeRateTimeSlideUniform::clone(void) const
{
    
	return new Move_NodeRateTimeSlideUniform(*this);
}


void Move_NodeRateTimeSlideUniform::constructInternalObject( void )
{
    // we free the memory first
    delete value;
    
    // now allocate a new move
    RevBayesCore::TypedDagNode<RevBayesCore::Tree> *tmp = dagNodeForRevType<TimeTree>(tree);
    RevBayesCore::StochasticNode<RevBayesCore::Tree> *t = cast_to_derived<RevBayesCore::StochasticNode<RevBayesCore::Tree> *>( tmp );
    
    double w = valueForRevType<RealPos>(weight);
    
    RevBayesCore::Proposal *p;

    RevBayesCore::TypedDagNode<RevBayesCore::RbVector<double> >* r = dagNodeForRevType<ModelVector<RealPos>>(rates);
    if( r->isStochastic() == true )
    {
        RevBayesCore::StochasticNode<RevBayesCore::RbVector<double> >* stoch = dynamic_cast<RevBayesCore::StochasticNode<RevBayesCore::RbVector<double> >* >( r );

        p = new RevBayesCore::NodeRateTimeSlideUniformProposal(t, stoch);
    }
    else
    {

        std::vector<const RevBayesCore::DagNode*> parents = r->getParents();
        std::vector< RevBayesCore::StochasticNode<double> *> n;
        for (std::vector<const RevBayesCore::DagNode*>::const_iterator it = parents.begin(); it != parents.end(); ++it)
        {
            const RevBayesCore::StochasticNode<double> *the_node = dynamic_cast< const RevBayesCore::StochasticNode<double>* >( *it );
            if ( the_node != NULL )
            {
                n.push_back( const_cast< RevBayesCore::StochasticNode<double>* >( the_node ) );
            }
            else
            {
                throw RbException("Substitution rates vector isn't stochastic or a vector of stochastic nodes.");
            }
        }

        p = new RevBayesCore::NodeRateTimeSlideUniformProposal(t, n);
    }

    value = new RevBayesCore::MetropolisHastingsMove(p,w,false);
}


/** Get Rev type of object */
const std::string& Move_NodeRateTimeSlideUniform::getClassType(void)
{
    
    static std::string rev_type = "Move_NodeRateTimeSlideUniform";
    
	return rev_type; 
}

/** Get class type spec describing type of object */
const TypeSpec& Move_NodeRateTimeSlideUniform::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Move::getClassTypeSpec() ) );
    
	return rev_type_spec; 
}


/**
 * Get the Rev name for the constructor function.
 *
 * \return Rev name of constructor function.
 */
std::string Move_NodeRateTimeSlideUniform::getMoveName( void ) const
{
    // create a constructor function name variable that is the same for all instance of this class
    std::string c_name = "NodeRateTimeSlideUniform";
    
    return c_name;
}


/** Return member rules (no members) */
const MemberRules& Move_NodeRateTimeSlideUniform::getParameterRules(void) const
{
    
    static MemberRules memberRules;
    static bool rules_set = false;
    
    if ( !rules_set )
    {
        
        memberRules.push_back( std::make_shared<const ArgumentRule>( "tree", TimeTree::getClassTypeSpec(), "The tree on which this move operates.", ArgumentRule::BY_REFERENCE, ArgumentRule::STOCHASTIC ) );
        memberRules.push_back( std::make_shared<const ArgumentRule>( "rates", ModelVector<RealPos>::getClassTypeSpec(), "The vector of branch-specific substitution rates.",  ArgumentRule::BY_REFERENCE, ArgumentRule::ANY ) );

        /* Inherit weight (but not tuneTarget!) from Move and put it after the arguments created above */
        const MemberRules& inheritedRules = Move::getParameterRules();
        for (const auto& rule : inheritedRules)
        {
            if ( rule->getArgumentLabel() == "weight" )
            {
                memberRules.push_back( rule );
            }
        }
        
        rules_set = true;
    }
    
    return memberRules;
}

/** Get type spec */
const TypeSpec& Move_NodeRateTimeSlideUniform::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}



/** Get type spec */
void Move_NodeRateTimeSlideUniform::printValue(std::ostream &o) const
{
    
    o << "Move_NodeRateTimeSlideUniform(";
    if (tree != NULL)
    {
        o << tree->getName();
    }
    else
    {
        o << "?";
    }
    o << ")";
}


/** Set a NearestNeighborInterchange variable */
void Move_NodeRateTimeSlideUniform::setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var)
{
    
    if ( name == "tree" )
    {
        tree = var;
    }
    else if( name == "rates" )
    {
        rates = var;
    }
    else
    {
        Move::setConstParameter(name, var);
    }
}
