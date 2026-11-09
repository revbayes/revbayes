#include <utility>
#include <memory>
#include "TypeUtilities.h"
#include <iostream>
#include <list>
#include <cstddef>
#include <set>
#include <string>
#include <vector>

#include "Environment.h"
#include "RbException.h"
#include "SyntaxVariableDecl.h"
#include "Workspace.h"
#include "Natural.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "SyntaxElement.h"

using namespace RevLanguage;

/** Basic constructor. Construct from type name, lengths specification, and variable identifier. */
SyntaxVariableDecl::SyntaxVariableDecl( const std::string& elemType, std::list<std::unique_ptr<SyntaxElement>> lengths, const std::string& varName) :
    SyntaxElement(),
    elementTypeName( elemType ),
    lengthExpr( std::move(lengths) ),
    variableName( varName )
{
}


/** Deep copy constructor */
SyntaxVariableDecl::SyntaxVariableDecl( const SyntaxVariableDecl& x ) :
    SyntaxElement( x ),
    elementTypeName( x.elementTypeName ),
    variableName( x.variableName )
{
    for (const auto& element : x.lengthExpr)
        lengthExpr.push_back(std::unique_ptr<SyntaxElement>(element ? element->clone() : nullptr));
}


/** Destructor deletes operands */
SyntaxVariableDecl::~SyntaxVariableDecl( void ) = default;


/** Assignment operator */
SyntaxVariableDecl& SyntaxVariableDecl::operator=(const SyntaxVariableDecl& x)
{
    if (&x != this)
    {
        SyntaxVariableDecl replacement(x);
        SyntaxElement::operator=(x);
        std::swap(elementTypeName, replacement.elementTypeName);
        std::swap(variableName, replacement.variableName);
        lengthExpr = std::move(replacement.lengthExpr);
    }
    return *this;
}



/** Type-safe clone of syntax element */
SyntaxVariableDecl* SyntaxVariableDecl::clone() const
{
    return new SyntaxVariableDecl( *this );
}


/**
 * @brief Get semantic value
 * 
 * Here we evaluate the length specification (statically) and create the
 * requested variable.
 *
 */
RevPtr<RevVariable> SyntaxVariableDecl::evaluateContent( const std::shared_ptr<Environment>& env, bool dynamic )
{
    
    // Check if variable exists
    if ( env->existsVariable( variableName ) )
        throw RbException() << "Illegal attempt to redefine variable " << variableName ; 
    
    // Check if type exists
    if ( !Workspace::userWorkspace().existsType( elementTypeName ) )
        throw RbException() << "Type '" << elementTypeName << "' does not exist" ; 

    // Evaluate length specification
    std::vector<size_t> lengths;
    for (const auto& length : lengthExpr)
    {
        if ( length == NULL )
        {
            lengths.push_back( 1 );
        }
        else
        {
            RevPtr<RevVariable> temp    = length->evaluateContent( env, dynamic );
            const RevObject& value   = temp->getRevObject();
            
            size_t theLength;
            if ( value.isType( Natural::getClassTypeSpec() ) )
                theLength = size_t( cast_to_derived<const Natural&>( value ).getValue() );
            else if ( value.isConvertibleTo( Natural::getClassTypeSpec(), true ) )
            {
                RevObject* convObj = value.convertTo( Natural::getClassTypeSpec() );
                theLength = size_t( cast_to_derived<Natural*>( convObj )->getValue() );
                delete convObj;
            }
            else
                throw RbException( "Length specification does not evaluate to an object of type 'Natural'" );
            
            if ( theLength == 0 )
                throw RbException( "Invalid length specification (0)" );
            
            lengths.push_back( theLength );
        }
    }
    
    // We ask the user workspace for the new objects
    std::unique_ptr<RevObject> newObject;
    if ( lengths.size() == 0 )
        newObject.reset(Workspace::userWorkspace().makeNewDefaultObject( elementTypeName ));
    else
    {
        throw RbException("This needs replacements!!!");
//        newObject = Workspace::userWorkspace().makeNewEmptyContainer( elementTypeName, lengths.size() );
//        static_cast<Container*>( newObject )->resize( lengths );
    }

    // Add the new RevVariable
    env->addVariable( variableName, new RevVariable( std::move(newObject) ) );
    
    return NULL;
}


/**
 * Is the syntax element safe for use in a function (as
 * opposed to a procedure)? The element is safe but we
 * need to add the variable to the local variables
 */
bool SyntaxVariableDecl::isFunctionSafe( const Environment& env, std::set<std::string>& localVars ) const
{
    localVars.insert( variableName );
    return true;
}


