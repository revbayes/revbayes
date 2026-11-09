#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <math.h>
#include <cstddef>
#include <iosfwd>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "Clade.h"
#include "Dist_ConstrainedTopologySSE.h"
#include "ModelVector.h"
#include "RlBoolean.h"
#include "RlClade.h"
#include "RlTimeTree.h"
#include "ConstantNode.h"
#include "DagMemberFunction.h"
#include "DagNode.h"
#include "DeterministicNode.h"
#include "DynamicNode.h"
#include "IndirectReferenceFunction.h"
#include "ModelObject.h"
#include "RbVector.h"
#include "RbVectorImpl.h"
#include "RevNullObject.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlConstantNode.h"
#include "RlDagMemberFunction.h"
#include "RlDeterministicNode.h"
#include "RlDiscretizedContinuousCharacterData.h"
#include "RlDistribution.h"
#include "RlStochasticNode.h"
#include "RlTypedDistribution.h"
#include "RlTypedFunction.h"
#include "StochasticNode.h"
#include "TopologyConstrainedSSEDistribution.h"
#include "Tree.h"
#include "TypeSpec.h"
#include "TypedDagNode.h"
#include "TypedDistribution.h"
#include "TypedFunction.h"
#include "UserFunctionNode.h"

using namespace RevLanguage;

/**
 * Default constructor.
 *
 * The default constructor does nothing except allocating the object.
 */
Dist_ConstrainedTopologySSE::Dist_ConstrainedTopologySSE() : TypedDistribution<TimeTree>()
{
    
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Dist_ConstrainedTopologySSE* Dist_ConstrainedTopologySSE::clone( void ) const
{

    return new Dist_ConstrainedTopologySSE(*this);
}


/**
 * Create a new internal distribution object.
 *
 * This function simply dynamically allocates a new internal distribution object that can be
 * associated with the variable. The internal distribution object is created by calling its
 * constructor and passing the distribution-parameters (other DAG nodes) as arguments of the
 * constructor. The distribution constructor takes care of the proper hook-ups.
 *
 * \return A new internal distribution object.
 */
RevBayesCore::TopologyConstrainedSSEDistribution* Dist_ConstrainedTopologySSE::createDistribution( void ) const
{

    // get the parameters
    const RevBayesCore::RbVector<RevBayesCore::Clade>& c      = valueForRevType<ModelVector<Clade>>(constraints);
    const Distribution& rlDistribution                        = objectForRevType<Distribution>(base_distribution);
    RevBayesCore::TypedDistribution<RevBayesCore::Tree>* base = cast_to_derived<RevBayesCore::TypedDistribution<RevBayesCore::Tree>* >( rlDistribution.createDistribution() );
    
    // tree for initialization
    RevBayesCore::Tree* init = NULL;
    if ( initial_tree->getRevObject() != RevNullObject::getInstance() )
    {
        init = dagNodeForRevType<TimeTree>(initial_tree)->getValue().clone();
    }

    // number of decimal places to use when checking the initial tree against taxon ages
    long pr = 0; // unset
    if ( age_check_precision != NULL )
    {
        pr = valueForRevType<Natural>(age_check_precision);
    }

    // create the internal distribution object
    RevBayesCore::TopologyConstrainedSSEDistribution* dist = new RevBayesCore::TopologyConstrainedSSEDistribution(base, c, init, pr); // , bb);
    
    if ( backbone == NULL || backbone->getRevObject() == RevNullObject::getInstance() )
    {
        ; // do nothing
    }
    else if ( backbone->getRevObject().isType( ModelVector<TimeTree>::getClassTypeSpec() ) )
    {
        RevBayesCore::TypedDagNode<RevBayesCore::RbVector<RevBayesCore::Tree> >* bb = NULL;
        bb = dagNodeForRevType<ModelVector<TimeTree>>(backbone);
        
        dist->setBackbone( NULL, bb );
    }
    else if ( backbone->getRevObject().isType( TimeTree::getClassTypeSpec() ) )
    {
        RevBayesCore::TypedDagNode<RevBayesCore::Tree>* bb = NULL;
        bb = dagNodeForRevType<TimeTree>(backbone);

        dist->setBackbone( bb, NULL );
    }
    
    return dist;
}


/**
 * Get Rev type of object
 *
 * \return The class' name.
 */
const std::string& Dist_ConstrainedTopologySSE::getClassType( void ) {
    
    static std::string rev_type = "Dist_ConstrainedTopologySSE";

    return rev_type;
}


/**
 * Get class type spec describing type of an object from this class (static).
 *
 * \return TypeSpec of this class.
 */
const TypeSpec& Dist_ConstrainedTopologySSE::getClassTypeSpec( void ) {
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( TypedDistribution<TimeTree>::getClassTypeSpec() ) );
    return rev_type_spec;
}


/**
 * Get the alternative Rev names (aliases) for the constructor function.
 *
 * \return Rev aliases of constructor function.
 */
std::vector<std::string> Dist_ConstrainedTopologySSE::getDistributionFunctionAliases( void ) const {

    // create alternative constructor function names variable that is the same for all instance of this class
    std::vector<std::string> a_names;
    return a_names;
}


/**
 * Get the Rev name for the distribution.
 * This name is used for the constructor and the distribution functions,
 * such as the density and random value function
 *
 * \return Rev name of constructor function.
 */
std::string Dist_ConstrainedTopologySSE::getDistributionFunctionName( void ) const {

    // create a distribution name variable that is the same for all instance of this class
    std::string d_name = "ConstrainedTopologySSE";
    return d_name;
}


MethodTable Dist_ConstrainedTopologySSE::getDistributionMethods( void ) const
{
    MethodTable methods = TypedDistribution<TimeTree>::getDistributionMethods();

    ArgumentRules* clampCharDataArgRules = new ArgumentRules();
    std::vector<TypeSpec> data_types;
    data_types.push_back( AbstractHomologousDiscreteCharacterData::getClassTypeSpec() );
    data_types.push_back( DiscretizedContinuousCharacterData::getClassTypeSpec() );
    clampCharDataArgRules->push_back( std::make_shared<const ArgumentRule>( "value", data_types, "The observed value.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("clampCharData", RlUtils::Void, clampCharDataArgRules) );

    ArgumentRules* getCharDataArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("getCharData", AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), getCharDataArgRules) );

    return methods;
}

/**
 * Get the member rules used to create the constructor of this object.
 *
 * The member rules of the constant-rate birth-death process are:
 * (1) the speciation rate lambda which must be a positive real.
 * (2) the extinction rate mu that must be a positive real.
 * (3) all member rules specified by BirthDeathProcess.
 *
 * \return The member rules.
 */
const MemberRules& Dist_ConstrainedTopologySSE::getParameterRules(void) const
{
    
    static MemberRules member_rules;
    static bool rules_set = false;

    if ( rules_set == false )
    {
        member_rules.push_back( std::make_shared<const ArgumentRule>( "treeDistribution", TypedDistribution<TimeTree>::getClassTypeSpec(), "The base distribution for the tree.",   ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>( "constraints",      ModelVector<Clade>::getClassTypeSpec(),          "The topological constraints.",          ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<ModelVector<Clade>>() ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>( "initialTree" ,     TimeTree::getClassTypeSpec() , "Instead of drawing a tree from the distribution, initialize distribution with this tree.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, nullptr ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>( "ageCheckPrecision", Natural::getClassTypeSpec(), "Decimal places used to check initial or clamped tree tip ages against taxon ranges; accepted discrepancies are repaired to the exact bounds.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(4) ) );

        std::vector<TypeSpec> backboneTypes;
        backboneTypes.push_back( TimeTree::getClassTypeSpec() );
        backboneTypes.push_back( ModelVector<TimeTree>::getClassTypeSpec() );
        member_rules.push_back( std::make_shared<const ArgumentRule>( "backbone", backboneTypes, "The backbone topological constraints.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY, nullptr ) );
        member_rules.push_back( std::make_shared<const ArgumentRule>( "inverse",          RlBoolean::getClassTypeSpec(),                   "Should the constraint be inverted?",    ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
        rules_set = true;
    }
    return member_rules;
}


/**
 * Get type-specification on this object (non-static).
 *
 * \return The type spec of this object.
 */
const TypeSpec& Dist_ConstrainedTopologySSE::getTypeSpec( void ) const
{
    
    static TypeSpec ts = getClassTypeSpec();
    return ts;
}


/**
 * Set a member variable.
 *
 * Sets a member variable with the given name and store the pointer to the variable.
 * The value of the variable might still change but this function needs to be called again if the pointer to
 * the variable changes. The current values will be used to create the distribution object.
 *
 * \param[in]    name     Name of the member variable.
 * \param[in]    var      Pointer to the variable.
 */
void Dist_ConstrainedTopologySSE::setConstParameter(const std::string& name, const RevPtr<const RevVariable>& var)
{
    
    if ( name == "constraints" )
    {
        constraints = var;
    }
    else if ( name == "treeDistribution" )
    {
        base_distribution = var;
    }
    else if ( name == "backbone" )
    {
        backbone = var;
    }
    else if ( name == "inverse" )
    {
        invert_constraint = var;
    }
    else if ( name == "initialTree" )
    {
        initial_tree = var;
    }
    else if ( name == "ageCheckPrecision" )
    {
        age_check_precision = var;
    }
    else
    {
        TypedDistribution<TimeTree>::setConstParameter(name, var);
    }
}
