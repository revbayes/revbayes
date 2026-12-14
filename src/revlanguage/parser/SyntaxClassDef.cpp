#include <utility>
#include <memory>
#include <cstddef>
#include <sstream>
#include <list>

#include "RbException.h"
#include "SyntaxClassDef.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "SyntaxElement.h"

namespace RevLanguage { class Environment; }

using namespace RevLanguage;


/** Construct definition from class name, base class name, and variable and function definitions */
SyntaxClassDef::SyntaxClassDef( const std::string &name, const std::string &base, std::list<std::unique_ptr<SyntaxElement>> defs ) :
    SyntaxElement(),
    className( name ),
    baseClass( base ),
    definitions( std::move(defs) )
{
}


/** Deep copy constructor */
SyntaxClassDef::SyntaxClassDef(const SyntaxClassDef& x) :
    SyntaxElement( x )
{
    className = x.className;
    baseClass = x.baseClass;
    for (const auto& element : x.definitions)
        definitions.push_back(std::unique_ptr<SyntaxElement>(element ? element->clone() : nullptr));
}


/** Destructor deletes members */
SyntaxClassDef::~SyntaxClassDef() = default;


/** Assignment operator */
SyntaxClassDef& SyntaxClassDef::operator=( const SyntaxClassDef& x )
{
    if (&x != this)
    {
        SyntaxClassDef replacement(x);
        SyntaxElement::operator=(x);
        std::swap(className, replacement.className);
        std::swap(baseClass, replacement.baseClass);
        definitions = std::move(replacement.definitions);
    }
    return *this;
}


/** Clone syntax element */
SyntaxElement* SyntaxClassDef::clone() const
{
    return new SyntaxClassDef( *this );
}


/** Get semantic value: insert a user-defined class in the user workspace */
RevPtr<RevVariable> SyntaxClassDef::evaluateContent( const std::shared_ptr<Environment>& env, bool dynamic )
{
    throw RbException( "Sorry, user-defined classes not implemented yet" );

    // No return value 
    return NULL;
}

