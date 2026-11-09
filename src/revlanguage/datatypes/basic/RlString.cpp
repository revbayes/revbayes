#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <cstddef>
#include <iosfwd>
#include <string>
#include <vector>

#include "ConstantNode.h"
#include "Natural.h"
#include "RlString.h"
#include "TypeSpec.h"
#include "Argument.h"
#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "DagNode.h"
#include "DeterministicNode.h"
#include "DynamicNode.h"
#include "IndirectReferenceFunction.h"
#include "MemberProcedure.h"
#include "MethodTable.h"
#include "ModelObject.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlConstantNode.h"
#include "StringUtilities.h"
#include "TypedDagNode.h"
#include "TypedFunction.h"
#include "UserFunctionNode.h"

using namespace RevLanguage;

/** Constructor from empty RlString */
RlString::RlString( void ) : ModelObject<std::string>()
{
    
    initMethods();
}


/** Constructor from RlString */
RlString::RlString(const std::string& v, bool parse) : ModelObject<std::string>( new std::string(v) )
{
    
    if ( parse == true )
    {
        parseValue();
    }
    initMethods();
}


/* Construct from DAG node */
RlString::RlString( RevBayesCore::TypedDagNode<std::string> *v, bool parse ) : ModelObject<std::string>( v )
{
    
    if ( parse == true )
    {
        parseValue();
    }
    initMethods();
}


/**
 * Generic addition operator.
 * We test if the rhs is of a type that we use for a specialized addition operation.
 *
 * \param[in]   rhs     The right hand side operand of the addition operation.
 *
 * \return              A new object holding the sum.
 */
RevObject* RlString::add( const RevObject& rhs ) const 
{
    
    if ( rhs.getTypeSpec() == RlString::getClassTypeSpec() )
    {
        return add( cast_to_derived<const RlString&>( rhs ) );
    }
    
    return ModelObject<std::string>::add( rhs );
}


/**
 * Specialized addition operation between two string values.
 * The return value is also of type string.
 *
 * \param[in]   rhs     The right hand side operand of the addition operation.
 *
 * \return              A new object holding the concatenation.
 */
RlString* RlString::add(const RevLanguage::RlString &rhs) const
{
    
    RlString *n = new RlString( dag_node->getValue() + rhs.getValue() );
    
    return n;
}


/** Clone function */
RlString* RevLanguage::RlString::clone() const
{

	return new RlString(*this);
}


/**
 * Map calls to member methods.
 */
RevPtr<RevVariable> RlString::executeMethod( std::string const &name, const std::vector<Argument> &args, bool &found )
{
    
    if ( name == "size" )
    {
        found = true;
        
        // return a new RevVariable with the size of this container
        return RevPtr<RevVariable>( new RevVariable( std::make_unique<Natural>(getValue().size()) , "" ) );
    }
    else if ( name == "charAt" )
    {
        found = true;
        
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        const std::string &str = getValue();
        std::string letter(1,str[index]);
        return RevPtr<RevVariable>( new RevVariable( std::make_unique<RlString>(letter) ) );
    }
    else if ( name == "substr" )
    {
        found = true;
        
        size_t arg_idx = 0;
        std::int64_t begin = valueForRevType<Natural>(args[arg_idx++].getVariable()) - 1;
        std::int64_t end = valueForRevType<Natural>(args[arg_idx++].getVariable()) - 1;
        const std::string &str = getValue();
        std::string substr = str.substr(begin,end-begin+1);
        return RevPtr<RevVariable>( new RevVariable( std::make_unique<RlString>(substr) ) );
    }
    else if ( name == "indexOf" || name == "find" )
    {
        found = true;
        
        size_t arg_idx = 0;
        const std::string substr = valueForRevType<RlString>(args[arg_idx++].getVariable());

        std::string val = getValue();
        size_t index = val.find( substr ) + 1;
        return RevPtr<RevVariable>( new RevVariable( std::make_unique<Natural>(index) ) );
    }
    else if ( name == "[]" )
    {
        found = true;
        
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        const std::string &str = getValue();
        std::string letter(1,str[index]);
        return RevPtr<RevVariable>( new RevVariable( std::make_unique<RlString>(letter) ) );
    }
    
    return ModelObject<std::string>::executeMethod( name, args, found );
}



/** Get Rev type of object */
const std::string& RlString::getClassType(void)
{
    
    static std::string rev_type = "String";
    
	return rev_type; 
}

/** Get class type spec describing type of object */
const TypeSpec& RlString::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( RevObject::getClassTypeSpec() ) );
    
	return rev_type_spec; 
}


/** Get type spec */
const TypeSpec& RlString::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/**
  * Initialize the methods.
  */
void RlString::initMethods( void )
{
    
    ArgumentRules* size_arg_rules = new ArgumentRules();
    this->methods.addFunction( std::make_unique<MemberProcedure>("size", Natural::getClassTypeSpec(), size_arg_rules) );

    ArgumentRules* char_at_arg_rules = new ArgumentRules();
    char_at_arg_rules->push_back( std::make_shared<const ArgumentRule>( "index", Natural::getClassTypeSpec(), "The index of the element.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("charAt", RlString::getClassTypeSpec(), char_at_arg_rules) );

    ArgumentRules* substr_arg_rules = new ArgumentRules();
    substr_arg_rules->push_back( std::make_shared<const ArgumentRule>( "begin", Natural::getClassTypeSpec(), "The index of the first character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    substr_arg_rules->push_back( std::make_shared<const ArgumentRule>( "end",   Natural::getClassTypeSpec(), "The index of the last character.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("substr", RlString::getClassTypeSpec(), substr_arg_rules) );

    ArgumentRules* index_of_arg_rules = new ArgumentRules();
    index_of_arg_rules->push_back( std::make_shared<const ArgumentRule>( "substr", RlString::getClassTypeSpec(), "The substring for which we want to find the position.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("indexOf", Natural::getClassTypeSpec(), index_of_arg_rules) );

    ArgumentRules* find_arg_rules = new ArgumentRules();
    find_arg_rules->push_back( std::make_shared<const ArgumentRule>( "substr", RlString::getClassTypeSpec(), "The substring for which we want to find the position.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("find", Natural::getClassTypeSpec(), find_arg_rules) );

    ArgumentRules* element_arg_rules = new ArgumentRules();
    element_arg_rules->push_back( std::make_shared<const ArgumentRule>( "index", Natural::getClassTypeSpec(), "The index of the element.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    this->methods.addFunction( std::make_unique<MemberProcedure>("[]", RlString::getClassTypeSpec(), element_arg_rules) );
    
}



/** Print value */
void RlString::parseValue(void)
{
    
    const std::string &v = dag_node->getValue();
    
    std::string res;
    std::string::const_iterator it = v.begin();
    while (it != v.end())
    {
        char c = *it++;
        if (c == '\\' && it != v.end())
        {
            switch (*it++)
            {
                case '\\': c = '\\'; break;
                case 'n': c = '\n'; break;
                case 't': c = '\t'; break;
                case '"': c = '"'; break;
                    // all other escapes
                default:
                    // invalid escape sequence - skip it. alternatively you can copy it as is, throw an exception...
                    continue;
            }
        }
        res += c;
    }
    
    this->setValue( new std::string(res) );
}

