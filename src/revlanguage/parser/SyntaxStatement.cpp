#include <utility>
#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <cstddef>
#include <cassert>
#include <iostream>
#include <list>

#include "RlBoolean.h"
#include "RevNullObject.h"
#include "Signals.h"
#include "SyntaxForLoop.h"
#include "SyntaxStatement.h"
#include "RlUserInterface.h"
#include "RbBoolean.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "SyntaxElement.h"

namespace RevLanguage { class Environment; }

using namespace RevLanguage;


/** Static vector of string giving names of statement types */
std::string SyntaxStatement::stmtName[] = { "IF", "IF_ELSE", "FOR", "WHILE", "NEXT", "BREAK", "RETURN" }; 


/** Construct from statement type */
SyntaxStatement::SyntaxStatement( statementT type ) : SyntaxElement(),
    statementType( type ),
    expression( nullptr )
{
}


/** Construct from statement type and expression (RETURN expression) */
SyntaxStatement::SyntaxStatement( statementT type, std::unique_ptr<SyntaxElement> expr ) : SyntaxElement(),
    statementType( type ),
    expression( std::move(expr) )
{
}


/** Construct from statement type, condition and statement list */
SyntaxStatement::SyntaxStatement( statementT type, std::unique_ptr<SyntaxElement> cond, std::list<std::unique_ptr<SyntaxElement>> stmts ) : SyntaxElement(),
    statementType( type ),
    expression( std::move(cond) ),
    statements1( std::move(stmts) )
{
}


/** Construct from statement type, condition and two statement lists */
SyntaxStatement::SyntaxStatement(statementT                   type,
                                 std::unique_ptr<SyntaxElement> cond,
                                 std::list<std::unique_ptr<SyntaxElement>>   stmts1,
                                 std::list<std::unique_ptr<SyntaxElement>>   stmts2) :
    SyntaxElement(),
    statementType( type ),
    expression( std::move(cond) ),
    statements1( std::move(stmts1) ),
    statements2( std::move(stmts2) )
{
}


/** Deep copy constructor */
SyntaxStatement::SyntaxStatement(const SyntaxStatement& x) : SyntaxElement( x )
{
    statementType = x.statementType;
    expression.reset(x.expression ? x.expression->clone() : nullptr);
    for (const auto& statement : x.statements1)
        statements1.push_back(std::unique_ptr<SyntaxElement>(statement ? statement->clone() : nullptr));
    for (const auto& statement : x.statements2)
        statements2.push_back(std::unique_ptr<SyntaxElement>(statement ? statement->clone() : nullptr));
}


/** Destructor deletes expression and statements */
SyntaxStatement::~SyntaxStatement() = default;


/** Assignment operator */
SyntaxStatement& SyntaxStatement::operator=( const SyntaxStatement& x )
{
    if (&x != this)
    {
        SyntaxStatement replacement(x);
        SyntaxElement::operator=(x);
        statementType = replacement.statementType;
        expression = std::move(replacement.expression);
        statements1 = std::move(replacement.statements1);
        statements2 = std::move(replacement.statements2);
    }
    return *this;
}


/** Type-safe clone of syntax element */
SyntaxStatement* SyntaxStatement::clone( void ) const
{
    return new SyntaxStatement( *this );
}


/**
 * Get semantic value: it is here that we execute the statement.
 *
 * @todo Return statements do not appear to be correctly handled in
 *       for loops. The return variable is discarded and the loop
 *       just continues.
 */
RevPtr<RevVariable> SyntaxStatement::evaluateContent(const std::shared_ptr<Environment>& env, bool dynamic)
{

    RevPtr<RevVariable> result = NULL;
    
    if ( statementType == For )
    {
        // Convert expression to for condition
        SyntaxForLoop* for_loop = dynamic_cast<SyntaxForLoop*>( expression.get() );
        assert ( for_loop != NULL );

        // Initialize for loop. We use current environment for the loop variables (as in R)
        Signals::getSignals().clearFlags();
        try
        {
            for_loop->initializeLoop( env );

            // Now loop over statements inside the for loop
            while ( for_loop->isFinished() == false )
            {
                // Get next loop state. This will update the value of the loop variable
                for_loop->getNextLoopState();

                for (const auto& statement : statements1)
                {
                    // Get a convenient pointer to the syntax element
                    SyntaxElement* theSyntaxElement = statement.get();

                    // Execute statement
                    result = theSyntaxElement->evaluateContent( env );

                    // We do not print the result (as in R).
                    // Print result if it is not an assign expression (== NULL)
                    if ( !Signals::getSignals().isSet( Signals::RETURN ) && !theSyntaxElement->isAssignment() &&
                         result != NULL && result->getRevObject() != RevNullObject::getInstance())
                    {
                        std::ostringstream msg;
                        result->getRevObject().printValue(msg,true);
                        RBOUT( msg.str() );
                    }

                    // Catch a return signal
                    // TODO: This appears to inappropriately discard the return value of a return statement
                    if ( !Signals::getSignals().isSet( Signals::RETURN ) && result != NULL)
                    {
                        result = NULL;  // discard result
                    }

                    // Catch signal
                    if ( !Signals::getSignals().isGood() )
                    {
                        break;
                    }

                }

                // Catch signals
                if ( Signals::getSignals().isSet(Signals::BREAK) )
                {
                    Signals::getSignals().clearFlags();
                    break;
                }
                else if ( Signals::getSignals().isSet(Signals::CONTINUE) )
                {
                    Signals::getSignals().clearFlags();  // Just continue with next loop state
                }
                else if ( Signals::getSignals().isSet(Signals::RETURN) )
                {
                    break;
                }
            }
        }
        catch (...)
        {
            // A failed initialization or body must not leave this AST's loop state active.
            for_loop->finalizeLoop();
            throw;
        }

        // Finalize the loop (resets the forloop state for next execution round)
        for_loop->finalizeLoop();
        
    }
    else if ( statementType == Break )
    {
        // Set BREAK signal
        Signals::getSignals().set(Signals::BREAK);
    }
    else if (statementType == Next)
    {
        // Set CONTINUE signal
        Signals::getSignals().set(Signals::CONTINUE);
    }
    else if ( statementType == While )
    {
        // Loop over statements inside the while loop, first checking the expression
        while ( isTrue( expression.get(), env ) )
        {

            for (const auto& statement : statements1)
            {
                SyntaxElement* theSyntaxElement = statement.get();

                // Execute statement
	            result = theSyntaxElement->evaluateContent( env );
                
                // Print result if it is not an assign expression (==NULL)
                if ( !Signals::getSignals().isSet( Signals::RETURN ) && !theSyntaxElement->isAssignment()
                        && result != NULL && result->getRevObject() != RevNullObject::getInstance() )
                {
                    std::ostringstream msg;
                    result->getRevObject().printValue(msg, true);
                    RBOUT( msg.str() );
                }
	 
	            // Free memory
                if ( !Signals::getSignals().isSet( Signals::RETURN ) && result != NULL )
                {
                    result = NULL;  // discard result
                }
	 
	            // Catch signal
	            if ( !Signals::getSignals().isGood() )
                    break;
            }

            // Catch signals
            if ( Signals::getSignals().isSet(Signals::BREAK) )
            {
	                 Signals::getSignals().clearFlags();
	                 break;
            }
            else if ( Signals::getSignals().isSet(Signals::CONTINUE) )
            {
	                 Signals::getSignals().clearFlags();  // Just continue with next loop state
            }
        }
    }
    else if ( statementType == Return )
    {
        // We need to get the return variable first (by evaluating the expression)
        // only afterwards we can set the signal because
        // the signal could have been cleared during the evaluation of the return value
        result = expression->evaluateContent(env);
        
        // Set RETURN signal and return expression value
        Signals::getSignals().set(Signals::RETURN);
        
        return result;
    }
    else if ( statementType == If )
    {
        // Process statements inside the if clause if expression is true
        if ( isTrue( expression.get(), env ) )
        {
            for (const auto& statement : statements1)
            {
                // Execute statement
                result = statement->evaluateContent(env);
                
                // Print result if it is not an assign expression (==NULL)
                if ( !Signals::getSignals().isSet( Signals::RETURN ) && !statement->isAssignment() && result != NULL )
                {
                    std::ostringstream msg;
                    result->getRevObject().printValue(msg, true);
                    RBOUT( msg.str() );
                }

                // Free memory
                if ( !Signals::getSignals().isSet( Signals::RETURN ) && result != NULL )
                {
                    result = NULL;  // discard result
                }
            }
        }
    }
    else if ( statementType == IfElse )
    {
        // Process statements inside the if clause if expression is true,
        // otherwise process statements in else clause
        if ( isTrue( expression.get(), env ) )
        {
            for (const auto& statement : statements1)
            {
                // Execute statement
                result = statement->evaluateContent( env );
                
                // Print result if it is not an assign expression (==NULL)
                if ( Signals::getSignals().isSet( Signals::RETURN ) == false && !statement->isAssignment() && result != NULL )
                {
                    std::ostringstream msg;
                    result->getRevObject().printValue(msg, true);
                    RBOUT( msg.str() );
                }
                
                // Free memory
                if ( Signals::getSignals().isSet( Signals::RETURN ) == false && result != NULL )
                {
                    result = NULL;  // discard result
                }
            }
        }
        else
        {
            for (const auto& statement : statements2)
            {
                // Execute statement
                result = statement->evaluateContent( env );
                
                // Print result if it is not an assign expression (==NULL)
                if ( Signals::getSignals().isSet( Signals::RETURN ) == false && !statement->isAssignment() && result != NULL )
                {
                    std::ostringstream msg;
                    result->getRevObject().printValue(msg, true);
                    RBOUT( msg.str() );
                }
                    
                // Free memory
                if ( Signals::getSignals().isSet( Signals::RETURN ) == false && result != NULL )
                {
                    result = NULL;  // discard result
                }
            }
        }
    }

    return result;
}


/**
 * This is a help function that evaluates the expression and then checks
 * whether the result is true or false, or can be interpreted as a RlBoolean
 * true or false value.
 */
bool SyntaxStatement::isTrue( SyntaxElement* expr, const std::shared_ptr<Environment>& env ) const
{
    RevPtr<RevVariable> temp = expr->evaluateContent( env );
    
    if ( temp == NULL )
        return false;
    
    if ( temp->getRevObject().isType( RlBoolean::getClassTypeSpec() ) )
    {
        bool retValue = valueForRevType<RlBoolean>(temp);
        
        return retValue;
    }
    else
    {
        std::unique_ptr<RevObject> tempObject(temp->getRevObject().convertTo( RlBoolean::getClassTypeSpec() ));
        RlBoolean* tempBool = cast_to_derived<RlBoolean*>( tempObject.get() );
        bool     retValue = tempBool->getValue();
        
        return   retValue;
    }
}

