#include <utility>
#include <memory>
#include <cstddef>

#include "RevObject.h"
#include "SyntaxConstant.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "SyntaxElement.h"

namespace RevLanguage { class Environment; }

using namespace RevLanguage;


/** Construct from value */
SyntaxConstant::SyntaxConstant( std::unique_ptr<RevObject> val ) :
    SyntaxElement(),
    value( std::move(val) )
{
}


/** Deep copy constructor */
SyntaxConstant::SyntaxConstant( const SyntaxConstant& x ) :
    SyntaxElement( x ),
    value( x.value ? x.value->clone() : nullptr )
{
}


/** Destructor deletes value */
SyntaxConstant::~SyntaxConstant( void ) = default;


/** Assignment operator deletes value and makes a clone of the value */
SyntaxConstant& SyntaxConstant::operator=( const SyntaxConstant& x )
{
    if (this != &x)
    {
        SyntaxElement::operator=( x );
        
        std::unique_ptr<RevObject> replacement(x.value ? x.value->clone() : nullptr);
        value = std::move(replacement);
    }

    return (*this);
}


/** Type-safe clone of syntax element */
SyntaxConstant* SyntaxConstant::clone ( void ) const
{
    return new SyntaxConstant(*this);
}


/** Get semantic value of element */
RevPtr<RevVariable> SyntaxConstant::evaluateContent( const std::shared_ptr<Environment>& env, bool dynamic )
{
    // We return a clone in case this function is called repeatedly.
    if ( value == NULL )
        return RevPtr<RevVariable>( new RevVariable( std::unique_ptr<RevObject>{} ) );
    else 
        return RevPtr<RevVariable>( new RevVariable( std::unique_ptr<RevObject>(value->clone()) ) );
}


/**
 * Is the expression constant?
 * Of course we are!!!
 */
bool SyntaxConstant::isConstExpression( void ) const
{
    return true;
}

