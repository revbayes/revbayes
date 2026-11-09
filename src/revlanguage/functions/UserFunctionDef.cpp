#include <memory>
#include <utility>
#include <cstddef>
#include <sstream>
#include <list>

#include "ArgumentRules.h"
#include "RbException.h"
#include "TypeSpec.h"
#include "UserFunctionDef.h"
#include "SyntaxElement.h"

using namespace RevLanguage;


/** Standard constructor */
UserFunctionDef::UserFunctionDef( ArgumentRules        argRules,
                                  const TypeSpec&             retType ,
                                  std::list<std::unique_ptr<SyntaxElement>>  stmts   ,
                                  std::string                 n)      :
    argumentRules( std::move(argRules) ),
    code( std::move(stmts) ),
    name( n ),
    referenceCount( 0 ),
    return_type( retType )
{
}


/** Copy constructor */
UserFunctionDef::UserFunctionDef( const UserFunctionDef& x ) :
    argumentRules( x.argumentRules ),
    name( x.name ),
    referenceCount( 0 ),
    return_type( x.return_type )
{
    for (const auto& statement : x.code)
        code.push_back(std::unique_ptr<SyntaxElement>(statement ? statement->clone() : nullptr));
}


/** Assignment operator. Deal with argument rules and code. */
UserFunctionDef& UserFunctionDef::operator=( const UserFunctionDef &f )
{
    if (this != &f)
    {
        if (return_type != f.return_type)
            throw RbException("Illegal assignment of user-function definition involving different return types");

        ArgumentRules new_rules(f.argumentRules);
        std::list<std::unique_ptr<SyntaxElement>> new_code;
        for (const auto& statement : f.code)
            new_code.push_back(std::unique_ptr<SyntaxElement>(statement ? statement->clone() : nullptr));
        argumentRules = std::move(new_rules);
        code = std::move(new_code);
    }
    return *this;
}


/** Destructor */
UserFunctionDef::~UserFunctionDef() = default;


/** Decrement reference count */
int UserFunctionDef::decrementReferenceCount( void )
{
    referenceCount--;

    return referenceCount;
}


/** Get argument rules */
const ArgumentRules& UserFunctionDef::getArgumentRules(void) const
{
    return argumentRules;
}


/** Get code */
const std::list<std::unique_ptr<SyntaxElement>>& UserFunctionDef::getCode(void) const
{
    return code;
}

/** Get name */
const std::string& UserFunctionDef::getName(void) const
{
    return name;
}

/** Get reference count */
int UserFunctionDef::getReferenceCount( void ) const
{
    return referenceCount;
}


/** Get return type */
const TypeSpec& UserFunctionDef::getReturnType(void) const
{
    return return_type;
}


/** Increment reference count */
void UserFunctionDef::incrementReferenceCount( void )
{
    referenceCount++;
}

