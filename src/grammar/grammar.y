%{
/**
 * @file
 * Grammar specification in bison format for RevBayes, a computing environment 
 * for evolutionary analysis, particularly Bayesian phylogenetic inference. The
 * language used by RevBayes is referred to as Rev.
 *
 * The grammar borrows heavily from the R grammar specification in the gram.y 
 * file of the R source code but deviates significantly in many respects, being
 * more similar to object-oriented languages like C++ or Java. The model description
 * syntax is inspired by the language used originally by BUGS to describe complex 
 * stochastic models. Unlike BUGS and similar programs, such as JAGS, RevBayes
 * allows models to be built in an interpreted (interactive) environment.
 *
 * @brief Grammar specification in bison format
 *
 * @author Fredrik Ronquist and Sebastian Hoehna
 */

/* The following statements go into the resulting C code */

#include "Environment.h"
#include "Integer.h"
#include "Natural.h"
#include "Probability.h"
#include "Parser.h"
#include "RlBoolean.h"
#include "RbException.h"
#include "RlString.h"
#include "Real.h"
#include "RealPos.h"
#include "SyntaxElement.h"
#include "SyntaxAdditionAssignment.h"
#include "SyntaxBinaryExpr.h"
#include "SyntaxClassDef.h"
#include "SyntaxConstant.h"
#include "SyntaxConstantAssignment.h"
#include "SyntaxDecrement.h"
#include "SyntaxDeterministicAssignment.h"
#include "SyntaxDivisionAssignment.h"
#include "SyntaxForLoop.h"
#include "SyntaxFormal.h"
#include "SyntaxFunctionCall.h"
#include "SyntaxFunctionDef.h"
#include "SyntaxIncrement.h"
#include "SyntaxIndexOperation.h"
#include "SyntaxLabeledExpr.h"
#include "SyntaxMultiplicationAssignment.h"
#include "SyntaxReferenceAssignment.h"
#include "SyntaxStatement.h"
#include "SyntaxStochasticAssignment.h"
#include "SyntaxSubtractionAssignment.h"
#include "SyntaxUnaryExpr.h"
#include "SyntaxVariableDecl.h"
#include "SyntaxVariable.h"
#include "SyntaxPipePlaceholder.h"
#include "SyntaxWorkspaceVariableAssignment.h"
#include "Workspace.h"

#include <memory>
#include <utility>
#include <iostream>
#include <list>
#include <sstream>
#include <string>
#include <cstdint>

using namespace RevLanguage;

extern int yylex(void);
extern char *yytext;

/* The function yyerror handles errors. It is defined below. */
int yyerror(const char *);
std::unique_ptr<RevLanguage::SyntaxElement> xxpipe(std::unique_ptr<RevLanguage::SyntaxElement> arg, std::unique_ptr<RevLanguage::SyntaxElement> fxnCallE);

/* We use the global parser to execute the syntax tree */
Parser& parser = Parser::getParser();


#define YY_NEVER_INTERACTIVE
%}

%code requires {
#include <memory>
#include <list>
}

/* Bison needs a union of the types handled by the parser */
%union {
    char*                                           c_string;
    std::string*                                    string;
    double                                          realValue;
    std::int64_t                                    longIntValue;
    bool                                            boolValue;
    RevLanguage::SyntaxElement*                     syntaxElement;
    RevLanguage::SyntaxVariable*                    syntaxVariable;
    RevLanguage::SyntaxFunctionCall*                syntaxFunctionCall;
    RevLanguage::SyntaxLabeledExpr*                 syntaxLabeledExpr;
    RevLanguage::SyntaxFormal*                      syntaxFormal;
    std::list<std::unique_ptr<RevLanguage::SyntaxElement>>*         syntaxElementList;
    std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>>*     argumentList;
    std::list<std::unique_ptr<RevLanguage::SyntaxFormal>>*          formalList;
};

/* Return types of the elements handled by the parser */
%type <c_string> NAME STRING
%type <realValue> REAL RBINF
%type <longIntValue> INT RBNULL
%type <boolValue> FALSE TRUE
%type <string> RBTAB
%type <string> identifier typeSpec optDims dimList 
%type <syntaxElement> variable
%type <syntaxFunctionCall> functionCall fxnCall
%type <syntaxLabeledExpr> argument
%type <syntaxFormal> formal
%type <syntaxElement> constant
%type <syntaxElement> statement expression stmt_or_expr
%type <syntaxElement> arrowAssign tildeAssign equationAssign workspaceAssign
%type <syntaxElement> referenceAssign
%type <syntaxElement> additionAssign subtractionAssign multiplicationAssign divisionAssign
%type <syntaxElement> declaration classDef memberDef
%type <syntaxElement> functionDef procedureDef
%type <syntaxElement> forStatement ifStatement whileStatement
%type <syntaxElement> forCond cond returnStatement
%type <syntaxElement> nextStatement breakStatement
%type <syntaxElementList> elementList optElements
%type <syntaxElementList> stmts stmtList
%type <syntaxElementList> memberDefs
%type <argumentList> argumentList optArguments vectorList vector
%type <formalList> formalList optFormals

/* Tokens returned by the lexer and handled by the parser */
%token REAL INT NAME STRING RBNULL RBTAB FALSE TRUE RBINF
%token FUNCTION PROCEDURE CLASS FOR IN IF ELSE WHILE NEXT BREAK RETURN
%token MOD_CONST MOD_DYNAMIC MOD_STOCHASTIC MOD_DETERMINISTIC PROTECTED
%token ARROW_ASSIGN TILDE_ASSIGN EQUATION_ASSIGN WORKSPACE_ASSIGN
%token REFERENCE_ASSIGN
%token ADDITION_ASSIGN SUBTRACTION_ASSIGN MULTIPLICATION_ASSIGN DIVISION_ASSIGN 
%token DECREMENT INCREMENT
%token EQUAL 
%token AND OR AND2 OR2 GT GE LT LE EQ NE
%token PIPE
%token PIPE_PLACEHOLDER
%token END_OF_INPUT

/* Destructors */
%destructor { delete $$; } elementList optElements stmts stmtList memberDefs
%destructor { delete $$; } argumentList optArguments vectorList vector
%destructor { delete $$; } formalList optFormals
%destructor { delete ($$); } identifier typeSpec optDims dimList 
%destructor { delete ($$); } variable functionCall fxnCall argument formal constant
%destructor { delete ($$); } statement expression stmt_or_expr 
%destructor { delete ($$); } arrowAssign tildeAssign equationAssign workspaceAssign
%destructor { delete ($$); } referenceAssign
%destructor { delete ($$); } additionAssign subtractionAssign multiplicationAssign divisionAssign
%destructor { delete ($$); } declaration classDef memberDef 
%destructor { delete ($$); } functionDef procedureDef 
%destructor { delete ($$); } forStatement ifStatement whileStatement 
%destructor { delete ($$); } forCond cond returnStatement
%destructor { delete ($$); } nextStatement breakStatement

/* Use location tracking */
%locations

/*
 * Precedence table, low to high, with order of evaluation.
 */
%left       '?'
%left       WHILE FOR
%right      IF
%left       ELSE
%right      ARROW_ASSIGN
%right      TILDE_ASSIGN
%right      EQUATION_ASSIGN
%right      REFERENCE_ASSIGN
%right      ADDITION_ASSIGN
%right      SUBTRACTION_ASSIGN
%right      MULTIPLICATION_ASSIGN
%right      DIVISION_ASSIGN
%right      EQUAL
%left       OR OR2
%left       AND AND2
%left       UNOT
%nonassoc   GT GE LT LE EQ NE
%left       '+' '-'
%left       '*' '/'
%left       PIPE
%left       ':' '%'
%right      DECREMENT INCREMENT
%left       UMINUS UPLUS
%right      '^'
%left       '.' UAND
%nonassoc   '(' '['

%%

/*
 * The grammar is based both on R and on more modern object-
 * oriented programming languages like C++ and Java. Like R,
 * it is a language intended for interactive use. It does
 * not support implicit looping or vector indexing like R
 * does. This means that explicit loops will have to be used
 * in more situations than in R. On the other hand, this
 * makes the language less ambiguous and more intuitive for
 * users familiar with Java or C++. All language objects
 * inherit from "RevObject". RevBayes allows types of variables
 * and function arguments, as well as return types of func-
 * tions, to be specified. However, types default to "RevObject",
 * allowing apparently untyped expressions to be evaluated.
 * Global variables can be declared but are more typically
 * created by assigning to them using various assignment
 * operators.
 *
 * RevBayes allows a natural description of graphical represen-
 * tations of complex probability models. The most essential
 * components are tilde assignment ('~') for creating stochastic
 * nodes and equation assignment (':=') for creating deterministic
 * nodes in model DAGs. Constant nodes are created using
 * arrow assignment ('<-'), as in R.
 *
 * The Rev language distinguishes between three ways of passing
 * arguments: constant, dynamic and mutable. The "constant" method
 * is effectively equivalent to passing by value. The "dynamic"
 * method is different in dynamic expressions, occurring on the
 * right-hand side of deterministic or stochastic assignments.
 * In those contexts, functions receive dynamically update versions
 * of the variables instead of constant values. This includes
 * the constructor functions of distributions. Finally, the
 * "mutable" method is similar to "dynamic", but allows the
 * function to modify the object passed in. Functions with
 * mutable arguments can only be used in the workspace, they
 * are not allowed in model DAGs because they potentially
 * violate the logic of DAGs, creating implicit loops.
 * 
 * Unlike R, right assignment ('->') is not supported. Also,
 * a number of constructs that are interpreted as expressions
 * in R are treated as statements or declarations in RevBayes
 * and have no return value (or the return value is discarded).
 * These constructs include control statements and function def-
 * initions, among others.
 *
 * For more discussion of the language, see the RevBayes
 * documentation at http://revbayes.net.
 */

prog    :       END_OF_INPUT
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison encountered end_of_input; ignored\n");
#endif
                    return 0;
                }
        |       '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison encountered newline; ignored\n");
#endif
                    return 0;
                }
        |       stmt_or_expr '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute statement or expression\n");
#endif
                    std::unique_ptr<SyntaxElement> root(std::exchange($1, nullptr));
                    return parser.execute(std::move(root), executionEnvironment);
                }
        |       stmt_or_expr ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute statement or expression\n");
#endif
                    std::unique_ptr<SyntaxElement> root(std::exchange($1, nullptr));
                    return parser.execute(std::move(root), executionEnvironment);
                }
        |       declaration '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute declaration\n");
#endif
                    std::unique_ptr<SyntaxElement> root(std::exchange($1, nullptr));
                    return parser.execute(std::move(root), executionEnvironment);
                }
        |       declaration ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute declaration\n");
#endif
                    std::unique_ptr<SyntaxElement> root(std::exchange($1, nullptr));
                    return parser.execute(std::move(root), executionEnvironment);
                }
        |       '?' identifier '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    int rv =  parser.help(*$2);
                    delete $2;
                    return rv;
                }
        |       '?' identifier ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    int rv =  parser.help(*$2);
                    delete $2;
                    return rv;
                }
        |       '?' identifier '.' identifier '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    int rv =  parser.help(*$2, *$4);
                    delete $2;
                    delete $4;
                    return rv;
                }
        |       '?' identifier '.' identifier ';'
                {
#ifdef DEBUG_BISON_FLEX
                printf("Bison trying to get help for symbol\n");
#endif
                int rv =  parser.help(*$2, *$4);
                delete $2;
                delete $4;
                return rv;
                }
        |       '?' functionCall '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for function call\n");
#endif
                    std::unique_ptr<SyntaxFunctionCall> root(std::exchange($2, nullptr));
                    return parser.help(root.get());
                }
        |       '?' functionCall ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for function call\n");
#endif
                    std::unique_ptr<SyntaxFunctionCall> root(std::exchange($2, nullptr));
                    return parser.help(root.get());
                }
        |       error '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison error when reading line %d position %d to line %d position %d\n", @$.first_line, @$.first_column, @$.last_line, @$.last_column);
#endif
                    YYABORT;
                }
        |       error ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison error when reading line %d position %d to line %d position %d\n", @$.first_line, @$.first_column, @$.last_line, @$.last_column);
#endif
                    YYABORT;
                }
        ;

expression  :   constant                    { $$ = $1; }
            |   PIPE_PLACEHOLDER            { $$ = new SyntaxPipePlaceholder(); }

            |   vector                      {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxLabeledExpr>>> args(std::exchange($1, nullptr));
                    $$ = new SyntaxFunctionCall("v", std::move(*args));
                }

            |   '(' expression ')'          { $$ = $2; }

            /* Transfer children out of parser slots before allocating their parent.
             * Local owners release them if construction throws. */
            |   '-' expression %prec UMINUS
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange($2, nullptr));
                    $$ = new SyntaxUnaryExpr(SyntaxUnaryExpr::UMinus, std::move(child));
                }
            |   '+' expression %prec UPLUS
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange($2, nullptr));
                    $$ = new SyntaxUnaryExpr(SyntaxUnaryExpr::UPlus, std::move(child));
                }
            |   '!' expression %prec UNOT
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange($2, nullptr));
                    $$ = new SyntaxUnaryExpr(SyntaxUnaryExpr::UNot, std::move(child));
                }
            |   AND expression %prec UAND
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange($2, nullptr));
                    $$ = new SyntaxUnaryExpr(SyntaxUnaryExpr::UAnd, std::move(child));
                }

            |   DECREMENT variable
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange($2, nullptr));
                    $$ = new SyntaxDecrement(std::move(child), false);
                }
            |   variable DECREMENT
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange($1, nullptr));
                    $$ = new SyntaxDecrement(std::move(child), true);
                }
            |   INCREMENT variable
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange($2, nullptr));
                    $$ = new SyntaxIncrement(std::move(child), false);
                }
            |   variable INCREMENT
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange($1, nullptr));
                    $$ = new SyntaxIncrement(std::move(child), true);
                }

            |   expression ':' expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Range, std::move(lhs), std::move(rhs));
                }

            |   expression '+' expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Add, std::move(lhs), std::move(rhs));
                }
            |   expression '-' expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Sub, std::move(lhs), std::move(rhs));
                }
            |   expression '*' expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Mul, std::move(lhs), std::move(rhs));
                }
            |   expression '/' expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Div, std::move(lhs), std::move(rhs));
                }
            |   expression '^' expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Exp, std::move(lhs), std::move(rhs));
                }
            |   expression '%' expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Mod, std::move(lhs), std::move(rhs));
                }

            |   expression LT expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Lt, std::move(lhs), std::move(rhs));
                }
            |   expression LE expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Le, std::move(lhs), std::move(rhs));
                }
            |   expression EQ expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Eq, std::move(lhs), std::move(rhs));
                }
            |   expression NE expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Ne, std::move(lhs), std::move(rhs));
                }
            |   expression GE expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Ge, std::move(lhs), std::move(rhs));
                }
            |   expression GT expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Gt, std::move(lhs), std::move(rhs));
                }

            |   expression AND expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::And, std::move(lhs), std::move(rhs));
                }
            |   expression OR expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Or, std::move(lhs), std::move(rhs));
                }
            |   expression AND2 expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::And2, std::move(lhs), std::move(rhs));
                }
            |   expression OR2 expression
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                    $$ = new SyntaxBinaryExpr(SyntaxBinaryExpr::Or2, std::move(lhs), std::move(rhs));
                }

            |   expression PIPE expression  {
                    std::unique_ptr<SyntaxElement> arg(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> call(std::exchange($3, nullptr));
                    $$ = xxpipe(std::move(arg), std::move(call)).release();
                }

            |   arrowAssign                 { $$ = $1; }
            |   equationAssign              { $$ = $1; }
            |   tildeAssign                 { $$ = $1; }
            |   workspaceAssign             { $$ = $1; }
            |   referenceAssign             { $$ = $1; }

            |   additionAssign              { $$ = $1; }
            |   subtractionAssign           { $$ = $1; }
            |   multiplicationAssign        { $$ = $1; }
            |   divisionAssign              { $$ = $1; }

            |   functionCall                { $$ = $1; }

            |   variable                    { $$ = $1; }

            ;

arrowAssign     :   expression ARROW_ASSIGN expression
                    { 
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting arrow assignment (ARROW_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                        $$ = new SyntaxConstantAssignment(std::move(lhs), std::move(rhs));
                    }
                ;

tildeAssign     :   expression TILDE_ASSIGN expression
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting tilde assignment (TILDE_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                        $$ = new SyntaxStochasticAssignment(std::move(lhs), std::move(rhs));
                    }
                ;

equationAssign  :   expression EQUATION_ASSIGN expression
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting equation assignment (EQUATION_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                        $$ = new SyntaxDeterministicAssignment(std::move(lhs), std::move(rhs)); 
                    }
                ;

workspaceAssign :   expression EQUAL expression
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting workspace assignment (WORKSPACE_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                        $$ = new SyntaxWorkspaceVariableAssignment(std::move(lhs), std::move(rhs));
                    }
                ;

referenceAssign :   expression REFERENCE_ASSIGN expression
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting reference assignment (REFERENCE_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                        $$ = new SyntaxReferenceAssignment(std::move(lhs), std::move(rhs));
                    }
                ;

additionAssign  :   expression ADDITION_ASSIGN expression
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting addition assignment (ADDITION_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                        $$ = new SyntaxAdditionAssignment(std::move(lhs), std::move(rhs)); 
                    }
                ;

subtractionAssign   :   expression SUBTRACTION_ASSIGN expression
                        {
#ifdef DEBUG_BISON_FLEX
                            printf("Parser inserting subtraction assignment (SUBTRACTION_ASSIGN) in syntax tree\n");
#endif
                            std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                            std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                            $$ = new SyntaxSubtractionAssignment(std::move(lhs), std::move(rhs)); 
                        }
                    ;

multiplicationAssign    :   expression MULTIPLICATION_ASSIGN expression
                            {
#ifdef DEBUG_BISON_FLEX
                                printf("Parser inserting multiplication assignment (MULTIPLICATION_ASSIGN) in syntax tree\n");
#endif
                                std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                                std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                                $$ = new SyntaxMultiplicationAssignment(std::move(lhs), std::move(rhs)); 
                            }
                        ;

divisionAssign  :   expression DIVISION_ASSIGN expression
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting division assignment (DIVISION_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange($1, nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange($3, nullptr));
                        $$ = new SyntaxDivisionAssignment(std::move(lhs), std::move(rhs)); 
                    }
                ;

variable    :   identifier optElements
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (NAMED_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<std::string> name(std::exchange($1, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> indices(std::exchange($2, nullptr));
                    std::unique_ptr<SyntaxElement> variable = std::make_unique<SyntaxVariable>(*name);
                    for (auto& index : *indices)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    $$ = variable.release();
                }
            |   fxnCall elementList
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (FUNCTION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable(std::exchange($1, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> indices(std::exchange($2, nullptr));
                    for (auto& index : *indices)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    $$ = variable.release();
                }
            |   '(' expression ')' elementList
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (EXPRESSION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable(std::exchange($2, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> indices(std::exchange($4, nullptr));
                    for (auto& index : *indices)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    $$ = variable.release();
                }
            |   variable '.' fxnCall elementList
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting member variable (FUNCTION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> receiver(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxFunctionCall> call(std::exchange($3, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> indices(std::exchange($4, nullptr));
                    call->setBaseVariable(std::move(receiver));
                    std::unique_ptr<SyntaxElement> variable = std::move(call);
                    for (auto& index : *indices)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    $$ = variable.release();
                }
            |   PIPE_PLACEHOLDER
                {
                    $$ = new SyntaxPipePlaceholder;
                }
            ;

optElements :   /* empty */                     { $$ = new std::list<std::unique_ptr<SyntaxElement>>(); }
            |   elementList                     { $$ = $1; }
            ;

elementList :   '[' expression ']'              {
                    std::unique_ptr<SyntaxElement> element(std::exchange($2, nullptr));
                    auto elements = std::make_unique<std::list<std::unique_ptr<SyntaxElement>>>();
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
            |   '[' ']'                         { $$ = new std::list<std::unique_ptr<SyntaxElement>>(); }
            |   elementList '[' expression ']'  {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange($3, nullptr));
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
            |   elementList '[' ']'             {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange($1, nullptr));
                    elements->push_back(nullptr);
                    $$ = elements.release();
                }
            ;

fxnCall     :   identifier '(' optArguments ')'
                {
                    std::unique_ptr<std::string> name(std::exchange($1, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxLabeledExpr>>> args(std::exchange($3, nullptr));
                    $$ = new SyntaxFunctionCall(*name, std::move(*args));
                }
            ;

functionCall    :   fxnCall
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting function call in syntax tree\n");
#endif
                        $$ = $1;
                    }
                |   variable '.' fxnCall
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting member call in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> receiver(std::exchange($1, nullptr));
                        std::unique_ptr<SyntaxFunctionCall> call(std::exchange($3, nullptr));
                        call->setBaseVariable(std::move(receiver));
                        $$ = call.release();
                    }
                |   functionCall '.' fxnCall
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting member call in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> receiver(std::exchange($1, nullptr));
                        std::unique_ptr<SyntaxFunctionCall> call(std::exchange($3, nullptr));
                        call->setBaseVariable(std::move(receiver));
                        $$ = call.release();
                    }
                ;


optArguments    :   /* empty */             { $$ = new std::list<std::unique_ptr<SyntaxLabeledExpr>>(); }
                |   argumentList            { $$ = $1; }
                ;

argumentList    :   argument                    {
                    std::unique_ptr<SyntaxLabeledExpr> argument(std::exchange($1, nullptr));
                    auto args = std::make_unique<std::list<std::unique_ptr<SyntaxLabeledExpr>>>();
                    args->push_back(std::move(argument));
                    $$ = args.release();
                }
                |   argumentList ',' argument   {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxLabeledExpr>>> args(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxLabeledExpr> argument(std::exchange($3, nullptr));
                    args->push_back(std::move(argument));
                    $$ = args.release();
                }
                ;

argument   :    expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting unlabeled argument in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> expression(std::exchange($1, nullptr));
                    $$ = new SyntaxLabeledExpr("", std::move(expression));
                }
            |   identifier EQUAL expression
                { 
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting labeled argument in syntax tree\n");
#endif
                    std::unique_ptr<std::string> label(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> expression(std::exchange($3, nullptr));
                    $$ = new SyntaxLabeledExpr(*label, std::move(expression));
                }
            ;

functionDef :   FUNCTION identifier '(' optFormals ')' stmts
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting function definition in syntax tree\n");
#endif
                    std::unique_ptr<std::string> name(std::exchange($2, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> formals(std::exchange($4, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange($6, nullptr));
                    $$ = new SyntaxFunctionDef("", *name, std::move(*formals), std::move(*stmts));
                }
 
            |   FUNCTION identifier optDims identifier '(' optFormals ')' stmts
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting typed function definition in syntax tree\n");
#endif
                    std::unique_ptr<std::string> type(std::exchange($2, nullptr));
                    std::unique_ptr<std::string> dims(std::exchange($3, nullptr));
                    std::unique_ptr<std::string> name(std::exchange($4, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> formals(std::exchange($6, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange($8, nullptr));
                    type->append(*dims);
                    $$ = new SyntaxFunctionDef(*type, *name, std::move(*formals), std::move(*stmts));
                }
            ;

procedureDef :   PROCEDURE identifier '(' optFormals ')' stmts
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting procedure definition in syntax tree\n");
#endif
                    std::unique_ptr<std::string> name(std::exchange($2, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> formals(std::exchange($4, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange($6, nullptr));
                    $$ = new SyntaxFunctionDef("", *name, std::move(*formals), std::move(*stmts), true);
                }
 
            |   PROCEDURE identifier optDims identifier '(' optFormals ')' stmts
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting typed procedure definition in syntax tree\n");
#endif
                    std::unique_ptr<std::string> type(std::exchange($2, nullptr));
                    std::unique_ptr<std::string> dims(std::exchange($3, nullptr));
                    std::unique_ptr<std::string> name(std::exchange($4, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> formals(std::exchange($6, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange($8, nullptr));
                    type->append(*dims);
                    $$ = new SyntaxFunctionDef(*type, *name, std::move(*formals), std::move(*stmts), true);
                }
            ;

optFormals  :   /* empty */             { $$ = new std::list<std::unique_ptr<SyntaxFormal>>(); }
            |   formalList              { $$ = $1; }
            ;

formalList  :   formal                  {
                    std::unique_ptr<SyntaxFormal> element(std::exchange($1, nullptr));
                    auto elements = std::make_unique<std::list<std::unique_ptr<SyntaxFormal>>>();
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
            |   formalList ',' formal   {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> elements(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxFormal> element(std::exchange($3, nullptr));
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
            ;

formal      :   identifier
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting labeled formal argument without default in syntax tree\n");
#endif
                    $$ = new SyntaxFormal(*$1, nullptr );
                    delete $1;
                }
            |   identifier EQUAL expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting labeled formal argument with default in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> default_value(std::exchange($3, nullptr));
                    $$ = new SyntaxFormal(*$1, std::move(default_value));
                    delete $1;
                }
            |   typeSpec identifier
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting typed labeled formal argument without default in syntax tree\n");
#endif
                    $$ = new SyntaxFormal(*$1, *$2, nullptr);
                    delete $1;
                    delete $2;
                }
            |   typeSpec identifier EQUAL expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting typed labeled formal argument with default in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> default_value(std::exchange($4, nullptr));
                    $$ = new SyntaxFormal(*$1, *$2, std::move(default_value));
                    delete $1;
                    delete $2;
                }
            ;

typeSpec    :   identifier optDims                      { $1->append(*($2)); delete $2; $$ = $1; }
            |   MOD_CONST identifier optDims            { $2->append(*($3)); $2->insert(0, "const ");           delete $3; $$ = $2; }
            |   MOD_DYNAMIC identifier optDims          { $2->append(*($3)); $2->insert(0, "dynamic ");         delete $3; $$ = $2; }
            |   MOD_STOCHASTIC identifier optDims       { $2->append(*($3)); $2->insert(0, "stochastic ");      delete $3; $$ = $2; }
            |   MOD_DETERMINISTIC identifier optDims    { $2->append(*($3)); $2->insert(0, "deterministic ");   delete $3; $$ = $2; }
            ;

optDims     :   /* empty */                 { $$ = new std::string(""); }
            |   dimList                     { $$ = $1; }
            ;

dimList     :   '[' ']'                     { $$ = new std::string("[]"); }
            |   dimList '[' ']'             { $1->append("[]"); $$ = $1; }
            ;

stmts       :   '{' stmtList '}'                { $$ = $2; }
            |   stmt_or_expr
                {
                    std::unique_ptr<SyntaxElement> statement(std::exchange($1, nullptr));
                    auto stmts = std::make_unique<std::list<std::unique_ptr<SyntaxElement>>>();
                    stmts->push_back(std::move(statement));
                    $$ = stmts.release();
                }
            ;

stmtList    :   /* empty */                 { $$ = new std::list<std::unique_ptr<SyntaxElement>>(); }
            |   stmt_or_expr                {
                    std::unique_ptr<SyntaxElement> element(std::exchange($1, nullptr));
                    auto elements = std::make_unique<std::list<std::unique_ptr<SyntaxElement>>>();
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
            |   stmtList ';' stmt_or_expr   {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange($3, nullptr));
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
            |   stmtList ';'                { $$ = $1; }
            |   stmtList '\n' stmt_or_expr  {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange($3, nullptr));
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
            |   stmtList '\n'               { $$ = $1; }
            ;

statement   :   ifStatement             { $$ = $1; }
            |   forStatement            { $$ = $1; }
            |   whileStatement          { $$ = $1; }
            |   nextStatement           { $$ = $1; }
            |   breakStatement          { $$ = $1; }
            |   returnStatement         { $$ = $1; }
            ;

stmt_or_expr    :   statement           { $$ = $1; }
                |   expression          { $$ = $1; }
                ;

declaration     :   classDef            { $$ = $1; }
                |   functionDef         { $$ = $1; }
                |   procedureDef        { $$ = $1; }
                |   identifier optElements identifier
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting variable declaration in syntax tree\n");
#endif
                        std::unique_ptr<std::string> type(std::exchange($1, nullptr));
                        std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> lengths(std::exchange($2, nullptr));
                        std::unique_ptr<std::string> name(std::exchange($3, nullptr));
                        $$ = new SyntaxVariableDecl(*type, std::move(*lengths), *name);
                    }
                ;

memberDefs      :   /* empty */                 { $$ = new std::list<std::unique_ptr<SyntaxElement>>(); }
                |   memberDef                   {
                    std::unique_ptr<SyntaxElement> element(std::exchange($1, nullptr));
                    auto elements = std::make_unique<std::list<std::unique_ptr<SyntaxElement>>>();
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
                |   memberDefs ';' memberDef    {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange($3, nullptr));
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
                |   memberDefs ';'              { $$ = $1; }
                |   memberDefs '\n' memberDef   {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange($3, nullptr));
                    elements->push_back(std::move(element));
                    $$ = elements.release();
                }
                |   memberDefs '\n'             { $$ = $1; }
                ;

memberDef   :   formal              { $$ = $1; }
            |   PROTECTED formal    { $2->setIsProtected(); $$ = $2; }
            |   functionDef         { $$ = $1; }
            |   procedureDef        { $$ = $1; }
            ;

classDef    :   CLASS identifier ':' identifier '{' memberDefs '}'
                {
#ifdef DEBUG_BISON_FLEX
                printf("Parser inserting class definition (CLASS_DEF) in syntax tree\n");
#endif
                    std::unique_ptr<std::string> name(std::exchange($2, nullptr));
                    std::unique_ptr<std::string> base(std::exchange($4, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> definitions(std::exchange($6, nullptr));
                    $$ = new SyntaxClassDef(*name, *base, std::move(*definitions));
                }
            ;

ifStatement :   IF cond stmts               {
                    std::unique_ptr<SyntaxElement> expression(std::exchange($2, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange($3, nullptr));
                    $$ = new SyntaxStatement(SyntaxStatement::If, std::move(expression), std::move(*stmts));
                }
            |   IF cond stmts ELSE stmts    {
                    std::unique_ptr<SyntaxElement> expression(std::exchange($2, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange($3, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> else_stmts(std::exchange($5, nullptr));
                    $$ = new SyntaxStatement(SyntaxStatement::IfElse, std::move(expression), std::move(*stmts), std::move(*else_stmts));
                }

cond    :   '(' expression ')'    { $$ = $2; }
        ;

forStatement    :   FOR forCond stmts   {
                    std::unique_ptr<SyntaxElement> expression(std::exchange($2, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange($3, nullptr));
                    $$ = new SyntaxStatement(SyntaxStatement::For, std::move(expression), std::move(*stmts));
                }
                ;

forCond     :   '(' identifier IN expression ')'    {
                    std::unique_ptr<std::string> name(std::exchange($2, nullptr));
                    std::unique_ptr<SyntaxElement> expression(std::exchange($4, nullptr));
                    $$ = new SyntaxForLoop(*name, std::move(expression));
                }
            ;

whileStatement  :   WHILE cond stmts    {
                    std::unique_ptr<SyntaxElement> expression(std::exchange($2, nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange($3, nullptr));
                    $$ = new SyntaxStatement(SyntaxStatement::While, std::move(expression), std::move(*stmts));
                }
                ;

nextStatement   :   NEXT    { $$ = new SyntaxStatement(SyntaxStatement::Next); }
                ;

breakStatement  :   BREAK   { $$ = new SyntaxStatement(SyntaxStatement::Break); }
                ;

returnStatement :   RETURN              { $$ = new SyntaxStatement(SyntaxStatement::Return); }
                |   RETURN expression   {
                    std::unique_ptr<SyntaxElement> expression(std::exchange($2, nullptr));
                    $$ = new SyntaxStatement(SyntaxStatement::Return, std::move(expression));
                }
                ;

identifier  :   NAME    { $$ = new std::string($1); }
            ;


vector      :   '[' vectorList ']'      { $$ = $2; }
            ;

vectorList  :   vectorList ',' expression   {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxLabeledExpr>>> args(std::exchange($1, nullptr));
                    std::unique_ptr<SyntaxElement> expression(std::exchange($3, nullptr));
                    args->push_back(std::make_unique<SyntaxLabeledExpr>("", std::move(expression)));
                    $$ = args.release();
                }
            |   expression
                {
                    std::unique_ptr<SyntaxElement> expression(std::exchange($1, nullptr));
                    auto args = std::make_unique<std::list<std::unique_ptr<SyntaxLabeledExpr>>>();
                    args->push_back(std::make_unique<SyntaxLabeledExpr>("", std::move(expression)));
                    $$ = args.release();
                }
            ;

constant    :   FALSE
                {
                    $$ = new SyntaxConstant( std::make_unique<RlBoolean>(false) );
                }
            |   TRUE
                {
                    $$ = new SyntaxConstant( std::make_unique<RlBoolean>(true) );
                }
            |   RBNULL
                {
                    $$ = new SyntaxConstant( nullptr );
                }
            |   RBTAB
                {
                    $$ = new SyntaxConstant( std::make_unique<RlString>("\t") );
                }
            |   RBINF
                {
                    $$ = new SyntaxConstant( std::make_unique<RealPos>( RbConstants::Double::inf ) );
                }
            |   INT
                {
                    if ( $1 < 0 ) {
                        $$ = new SyntaxConstant( std::make_unique<Integer>($1) );
                    }
                    else { 
                        $$ = new SyntaxConstant( std::make_unique<Natural>($1) );
                    }
                }
            |   STRING
                {
                    $$ = new SyntaxConstant( std::make_unique<RlString>($1) );
                }
            |   REAL
                {
                    /* This code records and preserves input format of the real */
                    /*
                    int prec;
                    bool sci;
                    int i=0;
                    while (yytext[i]!='\0') {
                    if (yytext[i]=='E' || yytext[i]=='e')
                        break;
                        i++;
                    }
                    if (yytext[i]!='\0') {
                        sci = true;
                        prec = i;
                        for (i=0; yytext[i]!='\0'; i++) {
                            if (yytext[i]=='.') {
                                prec--;
                            break;
                            }
                        }
                    }
                    else {
                        sci = false;
                        for (i=0; yytext[i]!='\0'; i++) {
                            if (yytext[i]=='.') {
                                break;
                            }
                        }
                        prec = (int)(strlen(yytext)) - 1 - i;
                    }
                    Real* real;
                    if ($1 >= 0.0)
                        real = new RealPos($1);
                    else
                        real = new Real($1);
                    real->setPrecision(prec);
                    real->setScientific(sci);
                    */
                    
                    if ($1 >= 0.0 && $1 <= 1.0) {
                        #ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting RealPos constant in syntax tree \n");
                        #endif
                        $$ = new SyntaxConstant( std::make_unique<Probability>($1) );
                    }
                    else if ($1 >= 0.0) {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting RealPos constant in syntax tree \n");
#endif
                        $$ = new SyntaxConstant( std::make_unique<RealPos>($1) );
                    }
                    else {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting Real constant in syntax tree \n");
#endif
                        $$ = new SyntaxConstant( std::make_unique<Real>($1) );
                    }
                }
            ;

%%


/* Definition of yyerror. */
int yyerror(const char *msg)
{
#ifdef DEBUG_BISON_FLEX
    printf("Bison code said: %s\n", msg);
#endif
    if ( foundNewline == true )
        foundErrorBeforeEnd = false;
    else
        foundErrorBeforeEnd = true;

    yylloc.first_column = yycolumn - yyleng;
    yylloc.last_column  = yycolumn - 1;

    return 1;
}

// Own both sides while validating and rewriting a pipe, including rejected expressions.
std::unique_ptr<RevLanguage::SyntaxElement> xxpipe(std::unique_ptr<RevLanguage::SyntaxElement> arg,
                                                std::unique_ptr<RevLanguage::SyntaxElement> fxnCallE)
{
    if (auto fxnCall = dynamic_cast<RevLanguage::SyntaxFunctionCall*>(fxnCallE.get()))
    {
        fxnCall->pipeAddArg(std::move(arg));
    }
    else
    {
        throw RbException("The pipe operator requires a function call as RHS.");
    }

    return fxnCallE;
}
