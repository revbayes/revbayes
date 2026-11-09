#include <memory>
#include <utility>
#include <cstddef>
#include <sstream>
#include <list>
#include <set>
#include <string>

#include "Environment.h"
#include "RbException.h"
#include "SyntaxFunctionDef.h"
#include "UserFunction.h"
#include "UserFunctionDef.h"
#include "RlUserInterface.h"
#include "UserProcedure.h"
#include "Workspace.h"
#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "FunctionTable.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlUtils.h"
#include "SyntaxElement.h"
#include "SyntaxFormal.h"
#include "TypeSpec.h"

namespace RevLanguage { class Function; }

using namespace RevLanguage;

/** Construct global function call from function name and arguments */
SyntaxFunctionDef::SyntaxFunctionDef( const std::string&            type,
                                      const std::string&            name,
                                      std::list<std::unique_ptr<SyntaxFormal>>     formals,
                                      std::list<std::unique_ptr<SyntaxElement>>    stmts,
                                      bool                          isProcDef) :
    SyntaxElement(),
    code( std::move(stmts) ),
    function_name( name ),
    formal_args( std::move(formals) ),
    return_type( RlUtils::Void ),
    is_procedure_def( isProcDef )
{
    if ( type == "" )
        return_type = RevObject::getClassTypeSpec();
    else
        return_type  = TypeSpec( Workspace::userWorkspace().getClassTypeSpecOfType( type ) );
}


/** Deep copy constructor */
SyntaxFunctionDef::SyntaxFunctionDef( const SyntaxFunctionDef& x ) :
    SyntaxElement( x ),
    function_name( x.function_name ),
    return_type( x.return_type ),
    is_procedure_def( x.is_procedure_def )
{
    for (const auto& element : x.formal_args)
        formal_args.push_back(std::unique_ptr<SyntaxFormal>(element ? element->clone() : nullptr));
    for (const auto& element : x.code)
        code.push_back(std::unique_ptr<SyntaxElement>(element ? element->clone() : nullptr));
}


/** Destructor deletes members */
SyntaxFunctionDef::~SyntaxFunctionDef( void ) = default;


/** Assignment operator */
SyntaxFunctionDef& SyntaxFunctionDef::operator=( const SyntaxFunctionDef& x )
{
    if (&x != this)
    {
        SyntaxFunctionDef replacement(x);
        SyntaxElement::operator=(x);
        std::swap(function_name, replacement.function_name);
        std::swap(return_type, replacement.return_type);
        std::swap(is_procedure_def, replacement.is_procedure_def);
        formal_args = std::move(replacement.formal_args);
        code = std::move(replacement.code);
    }
    return *this;
}


/** Type-safe clone of syntax element */
SyntaxFunctionDef* SyntaxFunctionDef::clone( void ) const
{
    return new SyntaxFunctionDef( *this );
}



/**
 * Get semantic value: insert a user-defined function or procedure in the user workspace.
 *
 * @todo Deal with local variables hiding external variables. Ask if user wants to replace
 *       an existing function or procedure.
 */
RevPtr<RevVariable> SyntaxFunctionDef::evaluateContent( const std::shared_ptr<Environment>& env, bool dynamic )
{
    // Get argument rules from the formals
    ArgumentRules argRules;
    for (const auto& formal : formal_args)
        argRules.push_back( formal->getArgumentRule() );

    // Check whether statements are function-safe if we are a function
    if ( !is_procedure_def )
    {
        // Load labeled formals as local variables
        std::set<std::string> localVars;
        for ( ArgumentRules::iterator it = argRules.begin(); it != argRules.end(); ++it )
        {
            if ( (*it)->getArgumentLabel() != "" )
                localVars.insert( (*it)->getArgumentLabel() );
        }

        // Now check that all statements are function-safe
        for (const auto& statement : code)
        {
            if ( !statement->isFunctionSafe( *env, localVars ) )
            {
                std::ostringstream msg;
                msg << "The code of the function includes statements that modify or potentially modify" << std::endl;
                msg << "external variables. This is not allowed in a function. Either modify the code" << std::endl;
                msg << "of your function, or redefine it as a procedure." << std::endl;
                throw RbException( msg.str() );
            }
        }

        // Finally check whether last statement (if there is one) retrieves an external variable
        auto rit = code.rbegin();
        if ( rit != code.rend() && (*rit)->retrievesExternVar( *env, localVars, false ) )
            throw RbException( "The code is not function-safe." );
    }

    // Clone into owners so a failure releases the completed part of the body.
    std::list<std::unique_ptr<SyntaxElement>> stmts;
    for (const auto& statement : code)
        stmts.push_back(std::unique_ptr<SyntaxElement>(statement ? statement->clone() : nullptr));

    // Keep the definition alive even if allocating the function or procedure throws.
    RevPtr<UserFunctionDef> functionDef = new UserFunctionDef( std::move(argRules), return_type, std::move(stmts), function_name );

    // Create the function or the procedure
    std::unique_ptr<Function> the_function;
    if ( is_procedure_def )
        the_function = std::make_unique<UserProcedure>(functionDef);
    else
        the_function = std::make_unique<UserFunction>(functionDef);
    
    // Insert the function/procedure in the (user) workspace
    if ( env->getFunctionTable().existsFunctionInFrame( function_name, the_function->getArgumentRules() ) )
    {
        bool ok;
        if ( is_procedure_def )
            ok = UserInterface::userInterface().ask( "Replace existing procedure with same signature" );
        else
            ok = UserInterface::userInterface().ask( "Replace existing function with same signature" );

        if ( ok )
        {
            env->getFunctionTable().replaceFunction( function_name, std::move(the_function) );
        }
        else
        {
            if ( is_procedure_def )
                RBOUT( "Registering of procedure canceled" );
            else
                RBOUT( "Registering of function canceled" );
        }
    }
    else
    {
        env->addFunction( std::move(the_function) );
    }

    // No return value 
    return NULL;
}


