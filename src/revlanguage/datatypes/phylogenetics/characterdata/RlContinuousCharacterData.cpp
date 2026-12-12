#include <utility>
#include <memory>
#include "RevTypeUtilities.h"
#include "RlContinuousCharacterData.h"

#include <cstddef>

#include "ConstantNode.h"
#include "RlMemberFunction.h"
#include "Natural.h"
#include "Real.h"
#include "RealPos.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlContinuousTaxonData.h"
#include "RlDistanceMatrix.h"
#include "RlString.h"
#include "TypeSpec.h"
#include "Argument.h"
#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "ContinuousTaxonData.h"
#include "DistanceMatrix.h"
#include "MemberFunction.h"
#include "MemberProcedure.h"
#include "MethodTable.h"
#include "RbException.h"
#include "RevMemberObject.h"
#include "RevVariable.h"
#include "RlDeterministicNode.h"
#include "RlDiscretizedContinuousCharacterData.h"
#include "RlTypedFunction.h"
#include "StringUtilities.h"

using namespace RevLanguage;

/** Default constructor */
ContinuousCharacterData::ContinuousCharacterData(void) : ModelObject<RevBayesCore::ContinuousCharacterData>(),
    HomologousCharacterData( )
{
    
    initMethods();

}

/** Construct from core data type */
ContinuousCharacterData::ContinuousCharacterData(const RevBayesCore::ContinuousCharacterData &d) : ModelObject<RevBayesCore::ContinuousCharacterData>( d.clone() ),
    HomologousCharacterData( )
{
    
    
    initMethods();
    
}

/** Construct from core data type */
ContinuousCharacterData::ContinuousCharacterData(RevBayesCore::ContinuousCharacterData *d) : ModelObject<RevBayesCore::ContinuousCharacterData>( d ),
    HomologousCharacterData( )
{
    
    initMethods();
}


ContinuousCharacterData::ContinuousCharacterData( RevBayesCore::TypedDagNode<RevBayesCore::ContinuousCharacterData> *d) : ModelObject<RevBayesCore::ContinuousCharacterData>( d ),
    HomologousCharacterData( )
{
    
    initMethods();

}



ContinuousCharacterData::~ContinuousCharacterData()
{
}


void ContinuousCharacterData::concatenate(const RevObject &d, std::string type) const
{
    const ContinuousCharacterData* tmp = dynamic_cast<const ContinuousCharacterData*>( &d );
    if ( tmp != NULL )
    {
        concatenate( *tmp, type );
    }
    else
    {
        throw RbException() << "Cannot add an object of type '" << d.getType() << "' to a ContinuousCharacterData object.";
    }
}



void ContinuousCharacterData::concatenate(const ContinuousCharacterData &d, std::string type) const
{
    
    // we need to make this a constant DAG node so that we can actually modify the value
    // otherwise the value might be overwritten again, e.g., if this is a deterministic node.
    //    clone_obj->makeConstantValue();
    
    // now concatenate
    getDagNode()->getValue().concatenate( d.getValue(), type );
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
ContinuousCharacterData* ContinuousCharacterData::clone(void) const
{
    
	return new ContinuousCharacterData(*this);
}


/* Map calls to member methods */
RevPtr<RevVariable> ContinuousCharacterData::executeMethod(std::string const &name, const std::vector<Argument> &args, bool &found)
{
    
    RevPtr<RevVariable> retVal = dynamic_cast<RevMemberObject *>( dag_node )->executeMethod(name, args, found);
    
    if ( found == true )
    {
        return retVal;
    }
    
    retVal = executeCharacterDataMethod(name, args, found, &this->getValue());
    
    if ( found == true )
    {
        return retVal;
    }
    else if (name == "[]" || name == "getTaxon")
    {
        found = true;
        
        if ( args[0].getVariable()->getRevObject().isType( Natural::getClassTypeSpec() ) )
        {
            // get the member with give index
            const Natural& index = objectForRevType<Natural>(args[0].getVariable());
        
            if (this->dag_node->getValue().getNumberOfTaxa() < (size_t)(index.getValue()) )
            {
                throw RbException("Index out of bounds in []");
            }
        
            const RevBayesCore::ContinuousTaxonData& element = this->dag_node->getValue().getTaxonData(size_t(index.getValue()) - 1);
        
            return new RevVariable( std::make_unique<ContinuousTaxonData>(new RevBayesCore::ContinuousTaxonData( element )) );
        }
        else
        {
            // get the argument for the index
            const std::string &index = valueForRevType<RlString>(args[0].getVariable());
            
            const RevBayesCore::ContinuousTaxonData& element = this->dag_node->getValue().getTaxonData(index);            
            return new RevVariable( std::make_unique<ContinuousTaxonData>(new RevBayesCore::ContinuousTaxonData( element )) );
        }
    }
    else if ( name == "maxDifference" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double max = this->dag_node->getValue().getMaxDifference( index );
        
        return new RevVariable( std::make_unique<Real>(max) );
    }
    else if ( name == "maxSpeciesDifference" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double max = this->dag_node->getValue().getMaxSpeciesDifference( index );
        
        return new RevVariable( std::make_unique<Real>(max) );
    }
    else if ( name == "meanDifference" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double mean = this->dag_node->getValue().getMeanDifference( index );
        
        return new RevVariable( std::make_unique<Real>(mean) );
    }
    else if ( name == "meanSpeciesDifference" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double mean = this->dag_node->getValue().getMeanSpeciesDifference( index );
        
        return new RevVariable( std::make_unique<Real>(mean) );
    }
    else if ( name == "meanValue" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double mean = this->dag_node->getValue().getMeanValue( index );
        
        return new RevVariable( std::make_unique<Real>(mean) );
    }
    else if ( name == "minDifference" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double min = this->dag_node->getValue().getMinSpeciesDifference( index );
        
        return new RevVariable( std::make_unique<Real>(min) );
    }
    else if ( name == "minSpeciesDifference" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double min = this->dag_node->getValue().getMinDifference( index );
        
        return new RevVariable( std::make_unique<Real>(min) );
    }
    else if ( name == "getPairwiseSpeciesDifference" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        RevBayesCore::DistanceMatrix pd = this->dag_node->getValue().getPairwiseSpeciesDifference( index );
        
        return new RevVariable( std::make_unique<DistanceMatrix>(pd) );
    }
    else if ( name == "varDifference" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double var = this->dag_node->getValue().getVarSpeciesDifference( index );
        
        return new RevVariable( std::make_unique<Real>(var) );
    }
    else if ( name == "varSpeciesDifference" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double var = this->dag_node->getValue().getVarDifference( index );
        
        return new RevVariable( std::make_unique<Real>(var) );
    }
    else if ( name == "var" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        double var = this->dag_node->getValue().getVarValue( index );
        
        return new RevVariable( std::make_unique<RealPos>(var) );
    }
    else if ( name == "withinSpeciesVar" )
    {
        found = true;
        
        // get the argument for the index
        std::int64_t index_species  = valueForRevType<Natural>(args[0].getVariable()) - 1;
        std::int64_t index_site     = valueForRevType<Natural>(args[1].getVariable()) - 1;
        double var = this->dag_node->getValue().getWithinSpeciesVariance( index_species, index_site );
        
        return new RevVariable( std::make_unique<RealPos>(var) );
    }
    else if ( name == "discretizeCharacter" )
    {
    	found = true;

    	// get the arguments
        double error    = valueForRevType<RealPos>(args[0].getVariable());
        std::int64_t num_bins   = valueForRevType<Natural>(args[1].getVariable());
        double cushion  = valueForRevType<RealPos>(args[2].getVariable());

        // make the discretized data
        RevBayesCore::DiscretizedContinuousCharacterData *disc_data = this->dag_node->getValue().discretizeCharacter(error, num_bins, cushion);

    	return new RevVariable( std::make_unique<DiscretizedContinuousCharacterData>(disc_data) );
    }
    
    
    return ModelObject<RevBayesCore::ContinuousCharacterData>::executeMethod( name, args, found );
    
}


/** Get Rev type of object */
const std::string& ContinuousCharacterData::getClassType(void)
{
    
    static std::string rev_type = "ContinuousCharacterData";
    
	return rev_type;
}


/** Get class type spec describing type of object */
const TypeSpec& ContinuousCharacterData::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( ModelObject<RevBayesCore::ContinuousCharacterData>::getClassTypeSpec() ) );
    
	return rev_type_spec;
}



/** Get type spec */
const TypeSpec& ContinuousCharacterData::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    return type_spec;
}


void ContinuousCharacterData::initMethods( void )
{
    
    // add the DAG node member methods
    // note that this is a safe case because all DAG nodes are member objects
    if ( dag_node != NULL )
    {
        const MethodTable &dagMethods = dynamic_cast<RevMemberObject*>( dag_node )->getMethods();
        methods.insertInheritedMethods( dagMethods );
    }
    
    // insert the character data specific methods
    MethodTable charDataMethods = getCharacterDataMethods();
    methods.insertInheritedMethods( charDataMethods );
    
    // Add method for call "x[]" as a function
    ArgumentRules squareBracketArgRules;
    squareBracketArgRules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the taxon.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("[]", ContinuousTaxonData::getClassTypeSpec(), std::move(squareBracketArgRules)) );
    
    ArgumentRules squareBracketArgRules2;
    squareBracketArgRules2.push_back( std::make_shared<const ArgumentRule>( "name" , RlString::getClassTypeSpec(), "The name of the taxon.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("getTaxon", ContinuousTaxonData::getClassTypeSpec(), std::move(squareBracketArgRules2)) );
    
    ArgumentRules pairwise_difference_arg_rules;
    pairwise_difference_arg_rules.push_back( std::make_shared<const ArgumentRule>( "charIndex" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("getPairwiseSpeciesDifference", DistanceMatrix::getClassTypeSpec(), std::move(pairwise_difference_arg_rules)) );

    ArgumentRules max_diff_arg_rules;
    max_diff_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("maxDifference", Real::getClassTypeSpec(), std::move(max_diff_arg_rules)) );

    ArgumentRules max_species_diff_arg_rules;
    max_species_diff_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("maxSpeciesDifference", Real::getClassTypeSpec(), std::move(max_species_diff_arg_rules)) );

    ArgumentRules mean_value_arg_rules;
    mean_value_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("meanValue", Real::getClassTypeSpec(), std::move(mean_value_arg_rules)) );

    ArgumentRules mean_diff_arg_rules;
    mean_diff_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("meanDifference", Real::getClassTypeSpec(), std::move(mean_diff_arg_rules)) );
    
    ArgumentRules mean_species_diff_arg_rules;
    mean_species_diff_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("meanSpeciesDifference", Real::getClassTypeSpec(), std::move(mean_species_diff_arg_rules)) );

    ArgumentRules min_diff_arg_rules;
    min_diff_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("minDifference", Real::getClassTypeSpec(), std::move(min_diff_arg_rules)) );

    ArgumentRules min_species_diff_arg_rules;
    min_species_diff_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("minSpeciesDifference", Real::getClassTypeSpec(), std::move(min_species_diff_arg_rules)) );

    ArgumentRules var_diff_arg_rules;
    var_diff_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("varDifference", Real::getClassTypeSpec(), std::move(var_diff_arg_rules)) );

    ArgumentRules var_species_diff_arg_rules;
    var_species_diff_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("varSpeciesDifference", Real::getClassTypeSpec(), std::move(var_species_diff_arg_rules)) );
    
    ArgumentRules var_arg_rules;
    var_arg_rules.push_back( std::make_shared<const ArgumentRule>( "index" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("var", RealPos::getClassTypeSpec(), std::move(var_arg_rules)) );
    
    ArgumentRules within_species_var_arg_rules;
    within_species_var_arg_rules.push_back( std::make_shared<const ArgumentRule>( "species" , Natural::getClassTypeSpec(), "The index of the species.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    within_species_var_arg_rules.push_back( std::make_shared<const ArgumentRule>( "site" , Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("withinSpeciesVar", RealPos::getClassTypeSpec(), std::move(within_species_var_arg_rules)) );

    ArgumentRules discretize_arg_rules;
    discretize_arg_rules.push_back(std::make_shared<const ArgumentRule>( "error", RealPos::getClassTypeSpec(), "The amount of error in the measured tip states (currently a global value). NULL means all the probability will be placed in the bin closes to the observed value.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RealPos>(0.0) ) );
    discretize_arg_rules.push_back(std::make_shared<const ArgumentRule>( "nBins", Natural::getClassTypeSpec(), "The number of discrete bins.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    discretize_arg_rules.push_back(std::make_shared<const ArgumentRule>( "cushionWidth", RealPos::getClassTypeSpec(), "The amount of padding around the range of observed values.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RealPos>(5.0) ) );
    methods.addFunction( std::make_unique<MemberProcedure>("discretizeCharacter", AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), std::move(discretize_arg_rules)) );

    
    // member functions
    ArgumentRules get_element_arg_rules;
    get_element_arg_rules.push_back( std::make_shared<const ArgumentRule>( "i", Natural::getClassTypeSpec(), "The index of the taxon.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    get_element_arg_rules.push_back( std::make_shared<const ArgumentRule>( "j", Natural::getClassTypeSpec(), "The index of the character.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberFunction<ContinuousCharacterData, Real>>("get", this, std::move(get_element_arg_rules)) );

}



