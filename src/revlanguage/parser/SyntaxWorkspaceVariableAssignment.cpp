#include <utility>
#include <memory>
#include <sstream> // IWYU pragma: keep

#include "RbException.h"
#include "SyntaxWorkspaceVariableAssignment.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "SyntaxAssignment.h"
#include "TypeSpec.h"

namespace RevLanguage { class SyntaxElement; }

using namespace RevLanguage;

/** Basic constructor from lef-hand side and right-hand side expressions */
SyntaxWorkspaceVariableAssignment::SyntaxWorkspaceVariableAssignment( std::unique_ptr<SyntaxElement> lhsExpr, std::unique_ptr<SyntaxElement> rhsExpr ) : SyntaxAssignment(std::move(lhsExpr), std::move(rhsExpr))
{
    
}


/** Destructor deletes operands */
SyntaxWorkspaceVariableAssignment::~SyntaxWorkspaceVariableAssignment( void )
{
    
}


/** Type-safe clone of the syntax element */
SyntaxWorkspaceVariableAssignment* SyntaxWorkspaceVariableAssignment::clone () const
{
    return new SyntaxWorkspaceVariableAssignment( *this );
}


/**
 * Get semantic value. The semantic value of a WorkspaceVariable assignment is identical to
 * that of a constant assignment, the only difference being that the WorkspaceVariable
 * variable flag of the resulting variable will be set to true.
 *
 * Note that the return variable is not set to a WorkspaceVariable variable, in case it is
 * used in further assignments of other types.
 */
void SyntaxWorkspaceVariableAssignment::assign(RevPtr<RevVariable> &lhs, RevPtr<RevVariable> &rhs)
{
    
    // Get a reference to the Rev object value
    const RevObject& value = rhs->getRevObject();
    
    // TODO: This needs to be cleaned up because it is not used properly anymore! (Sebastian)
    // Perform type conversion if needed, otherwise just clone the value object
    std::unique_ptr<RevObject> newValue;
    if ( !value.getTypeSpec().isDerivedOf( lhs->getRequiredTypeSpec() ) )
    {
        // We are not of a derived type (or the same type) so we need to cast
        if (value.isConvertibleTo( lhs->getRequiredTypeSpec(), true ) )
        {
            newValue.reset(value.convertTo( lhs->getRequiredTypeSpec() ));
        }
        else
        {
            std::ostringstream msg;
            msg << "Cannot assign variable '" << lhs->getName() << "' with value of type '" << value.getTypeSpec().getType() << "'" << std::endl;
            msg << " because the variable requires type '" << lhs->getRequiredTypeSpec().getType() << "'" << std::endl;
            throw RbException( msg.str() );
        }
    }
    else
    {
        newValue.reset(value.clone());
        newValue->makeConstantValue();  // We cannot trust evaluateContent to return a constant variable
    }
    
    // Fill the slot with newValue. The variable itself will be
    // passed on as the semantic value of the statement and can
    // be used in further assignments.
    lhs->replaceRevObject( std::move(newValue) );
    lhs->setWorkspaceVariableState( true );
    
}




/** Should the rhs be evaluated dynamically? Yes, because we may want a move or monitor, etc. */
bool SyntaxWorkspaceVariableAssignment::isDynamic( void )
{
    return true;
}


