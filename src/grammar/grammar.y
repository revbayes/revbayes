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

/* Implementation includes for the generated C++ parser. */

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


extern char *yytext;

std::unique_ptr<RevLanguage::SyntaxElement> xxpipe(std::unique_ptr<RevLanguage::SyntaxElement> arg, std::unique_ptr<RevLanguage::SyntaxElement> fxnCallE);

/* We use the global parser to execute the syntax tree */
Parser& parser = Parser::getParser();


#define YY_NEVER_INTERACTIVE
%}

%require "3.2"
%skeleton "lalr1.cc"
%define api.namespace {RevLanguage}
%define api.parser.class {GrammarParser}
%define api.value.type variant
%define api.location.file none

%code requires {
#include <cstdint>
#include <memory>
#include <list>
#include <string>
#include "SyntaxElement.h"
#include "SyntaxFunctionCall.h"
#include "SyntaxLabeledExpr.h"
#include "SyntaxFormal.h"
}

%code provides {
int yylex(RevLanguage::GrammarParser::value_type* value, RevLanguage::GrammarParser::location_type* location);

// Diagnostics outlive parser-stack entries, as they did with the C parser's global yylloc.
extern RevLanguage::GrammarParser::location_type last_error_location;
}

/* Return types of the elements handled by the parser */
%type <std::string> NAME STRING
%type <double> REAL
%type <std::int64_t> INT
%type <std::string> identifier typeSpec optDims dimList
%type <std::unique_ptr<RevLanguage::SyntaxElement>> variable
%type <std::unique_ptr<RevLanguage::SyntaxFunctionCall>> functionCall fxnCall
%type <std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> argument
%type <std::unique_ptr<RevLanguage::SyntaxFormal>> formal
%type <std::unique_ptr<RevLanguage::SyntaxElement>> constant
%type <std::unique_ptr<RevLanguage::SyntaxElement>> statement expression stmt_or_expr
%type <std::unique_ptr<RevLanguage::SyntaxElement>> arrowAssign tildeAssign equationAssign workspaceAssign
%type <std::unique_ptr<RevLanguage::SyntaxElement>> referenceAssign
%type <std::unique_ptr<RevLanguage::SyntaxElement>> additionAssign subtractionAssign multiplicationAssign divisionAssign
%type <std::unique_ptr<RevLanguage::SyntaxElement>> declaration classDef memberDef
%type <std::unique_ptr<RevLanguage::SyntaxElement>> functionDef procedureDef
%type <std::unique_ptr<RevLanguage::SyntaxElement>> forStatement ifStatement whileStatement
%type <std::unique_ptr<RevLanguage::SyntaxElement>> forCond cond returnStatement
%type <std::unique_ptr<RevLanguage::SyntaxElement>> nextStatement breakStatement
%type <std::list<std::unique_ptr<RevLanguage::SyntaxElement>>> elementList optElements
%type <std::list<std::unique_ptr<RevLanguage::SyntaxElement>>> stmts stmtList
%type <std::list<std::unique_ptr<RevLanguage::SyntaxElement>>> memberDefs
%type <std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>>> argumentList optArguments vectorList vector
%type <std::list<std::unique_ptr<RevLanguage::SyntaxFormal>>> formalList optFormals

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

/* Direct returns preserve execution status codes. Remaining semantic values are destroyed
 * when the script's parser starts its next parse or is destroyed; completed roots move out. */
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
                    return parser.execute(std::move($1), executionEnvironment);
                }
        |       stmt_or_expr ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute statement or expression\n");
#endif
                    return parser.execute(std::move($1), executionEnvironment);
                }
        |       declaration '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute declaration\n");
#endif
                    return parser.execute(std::move($1), executionEnvironment);
                }
        |       declaration ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute declaration\n");
#endif
                    return parser.execute(std::move($1), executionEnvironment);
                }
        |       '?' identifier '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    return parser.help($2);
                }
        |       '?' identifier ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    return parser.help($2);
                }
        |       '?' identifier '.' identifier '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    return parser.help($2, $4);
                }
        |       '?' identifier '.' identifier ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    return parser.help($2, $4);
                }
        |       '?' functionCall '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for function call\n");
#endif
                    auto root = std::move($2);
                    return parser.help(root.get());
                }
        |       '?' functionCall ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for function call\n");
#endif
                    auto root = std::move($2);
                    return parser.help(root.get());
                }
        |       error '\n'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison error when reading line %d position %d to line %d position %d\n", @$.begin.line, @$.begin.column, @$.end.line, (@$.end.column - 1));
#endif
                    YYABORT;
                }
        |       error ';'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison error when reading line %d position %d to line %d position %d\n", @$.begin.line, @$.begin.column, @$.end.line, (@$.end.column - 1));
#endif
                    YYABORT;
                }
        ;

expression  :   constant                    { $$ = std::move($1); }
            |   PIPE_PLACEHOLDER            { $$ = std::make_unique<SyntaxPipePlaceholder>(); }

            |   vector                      { $$ = std::make_unique<SyntaxFunctionCall>("v", std::move($1)); }

            |   '(' expression ')'          { $$ = std::move($2); }

            /* Semantic values own their children; moves transfer them to the parent.
             * Untransferred children are destroyed with their parser-stack entries. */
            |   '-' expression %prec UMINUS
                { $$ = std::make_unique<SyntaxUnaryExpr>(SyntaxUnaryExpr::UMinus, std::move($2)); }
            |   '+' expression %prec UPLUS
                { $$ = std::make_unique<SyntaxUnaryExpr>(SyntaxUnaryExpr::UPlus, std::move($2)); }
            |   '!' expression %prec UNOT
                { $$ = std::make_unique<SyntaxUnaryExpr>(SyntaxUnaryExpr::UNot, std::move($2)); }
            |   AND expression %prec UAND
                { $$ = std::make_unique<SyntaxUnaryExpr>(SyntaxUnaryExpr::UAnd, std::move($2)); }

            |   DECREMENT variable
                { $$ = std::make_unique<SyntaxDecrement>(std::move($2), false); }
            |   variable DECREMENT
                { $$ = std::make_unique<SyntaxDecrement>(std::move($1), true); }
            |   INCREMENT variable
                { $$ = std::make_unique<SyntaxIncrement>(std::move($2), false); }
            |   variable INCREMENT
                { $$ = std::make_unique<SyntaxIncrement>(std::move($1), true); }

            |   expression ':' expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Range, std::move($1), std::move($3)); }

            |   expression '+' expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Add, std::move($1), std::move($3)); }
            |   expression '-' expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Sub, std::move($1), std::move($3)); }
            |   expression '*' expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Mul, std::move($1), std::move($3)); }
            |   expression '/' expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Div, std::move($1), std::move($3)); }
            |   expression '^' expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Exp, std::move($1), std::move($3)); }
            |   expression '%' expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Mod, std::move($1), std::move($3)); }

            |   expression LT expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Lt, std::move($1), std::move($3)); }
            |   expression LE expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Le, std::move($1), std::move($3)); }
            |   expression EQ expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Eq, std::move($1), std::move($3)); }
            |   expression NE expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Ne, std::move($1), std::move($3)); }
            |   expression GE expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Ge, std::move($1), std::move($3)); }
            |   expression GT expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Gt, std::move($1), std::move($3)); }

            |   expression AND expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::And, std::move($1), std::move($3)); }
            |   expression OR expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Or, std::move($1), std::move($3)); }
            |   expression AND2 expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::And2, std::move($1), std::move($3)); }
            |   expression OR2 expression
                { $$ = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Or2, std::move($1), std::move($3)); }

            |   expression PIPE expression  { $$ = xxpipe(std::move($1), std::move($3)); }

            |   arrowAssign                 { $$ = std::move($1); }
            |   equationAssign              { $$ = std::move($1); }
            |   tildeAssign                 { $$ = std::move($1); }
            |   workspaceAssign             { $$ = std::move($1); }
            |   referenceAssign             { $$ = std::move($1); }

            |   additionAssign              { $$ = std::move($1); }
            |   subtractionAssign           { $$ = std::move($1); }
            |   multiplicationAssign        { $$ = std::move($1); }
            |   divisionAssign              { $$ = std::move($1); }

            |   functionCall                { $$ = std::move($1); }

            |   variable                    { $$ = std::move($1); }

            ;

arrowAssign     :   expression ARROW_ASSIGN expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting arrow assignment (ARROW_ASSIGN) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxConstantAssignment>(std::move($1), std::move($3));
                }
                ;

tildeAssign     :   expression TILDE_ASSIGN expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting tilde assignment (TILDE_ASSIGN) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxStochasticAssignment>(std::move($1), std::move($3));
                }
                ;

equationAssign  :   expression EQUATION_ASSIGN expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting equation assignment (EQUATION_ASSIGN) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxDeterministicAssignment>(std::move($1), std::move($3));
                }
                ;

workspaceAssign :   expression EQUAL expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting workspace assignment (WORKSPACE_ASSIGN) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxWorkspaceVariableAssignment>(std::move($1), std::move($3));
                }
                ;

referenceAssign :   expression REFERENCE_ASSIGN expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting reference assignment (REFERENCE_ASSIGN) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxReferenceAssignment>(std::move($1), std::move($3));
                }
                ;

additionAssign  :   expression ADDITION_ASSIGN expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting addition assignment (ADDITION_ASSIGN) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxAdditionAssignment>(std::move($1), std::move($3));
                }
                ;

subtractionAssign   :   expression SUBTRACTION_ASSIGN expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting subtraction assignment (SUBTRACTION_ASSIGN) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxSubtractionAssignment>(std::move($1), std::move($3));
                }
                    ;

multiplicationAssign    :   expression MULTIPLICATION_ASSIGN expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting multiplication assignment (MULTIPLICATION_ASSIGN) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxMultiplicationAssignment>(std::move($1), std::move($3));
                }
                        ;

divisionAssign  :   expression DIVISION_ASSIGN expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting division assignment (DIVISION_ASSIGN) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxDivisionAssignment>(std::move($1), std::move($3));
                }
                ;

variable    :   identifier optElements
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (NAMED_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable = std::make_unique<SyntaxVariable>($1);
                    for (auto& index : $2)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    $$ = std::move(variable);
                }
            |   fxnCall elementList
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (FUNCTION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable = std::move($1);
                    for (auto& index : $2)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    $$ = std::move(variable);
                }
            |   '(' expression ')' elementList
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (EXPRESSION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable = std::move($2);
                    for (auto& index : $4)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    $$ = std::move(variable);
                }
            |   variable '.' fxnCall elementList
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting member variable (FUNCTION_VAR) in syntax tree\n");
#endif
                    $3->setBaseVariable(std::move($1));
                    std::unique_ptr<SyntaxElement> variable = std::move($3);
                    for (auto& index : $4)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    $$ = std::move(variable);
                }
            |   PIPE_PLACEHOLDER
                { $$ = std::make_unique<SyntaxPipePlaceholder>(); }
            ;

optElements :   /* empty */                     { $$ = std::list<std::unique_ptr<SyntaxElement>>(); }
            |   elementList                     { $$ = std::move($1); }
            ;

elementList :   '[' expression ']'              { $$.push_back(std::move($2)); }
            |   '[' ']'                         { $$ = std::list<std::unique_ptr<SyntaxElement>>(); }
            |   elementList '[' expression ']'  { $1.push_back(std::move($3)); $$ = std::move($1); }
            |   elementList '[' ']'             { $1.push_back(nullptr); $$ = std::move($1); }
            ;

fxnCall     :   identifier '(' optArguments ')'
                { $$ = std::make_unique<SyntaxFunctionCall>($1, std::move($3)); }
            ;

functionCall    :   fxnCall
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting function call in syntax tree\n");
#endif
                    $$ = std::move($1);
                }
                |   variable '.' fxnCall
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting member call in syntax tree\n");
#endif
                    $3->setBaseVariable(std::move($1));
                    $$ = std::move($3);
                }
                |   functionCall '.' fxnCall
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting member call in syntax tree\n");
#endif
                    $3->setBaseVariable(std::move($1));
                    $$ = std::move($3);
                }
                ;


optArguments    :   /* empty */             { $$ = std::list<std::unique_ptr<SyntaxLabeledExpr>>(); }
                |   argumentList            { $$ = std::move($1); }
                ;

argumentList    :   argument                    { $$.push_back(std::move($1)); }
                |   argumentList ',' argument   { $1.push_back(std::move($3)); $$ = std::move($1); }
                ;

argument   :    expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting unlabeled argument in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxLabeledExpr>("", std::move($1));
                }
            |   identifier EQUAL expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting labeled argument in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxLabeledExpr>($1, std::move($3));
                }
            ;

functionDef :   FUNCTION identifier '(' optFormals ')' stmts
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting function definition in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxFunctionDef>("", $2, std::move($4), std::move($6));
                }
 
            |   FUNCTION identifier optDims identifier '(' optFormals ')' stmts
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting typed function definition in syntax tree\n");
#endif
                    $2.append($3);
                    $$ = std::make_unique<SyntaxFunctionDef>($2, $4, std::move($6), std::move($8));
                }
            ;

procedureDef :   PROCEDURE identifier '(' optFormals ')' stmts
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting procedure definition in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxFunctionDef>("", $2, std::move($4), std::move($6), true);
                }
 
            |   PROCEDURE identifier optDims identifier '(' optFormals ')' stmts
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting typed procedure definition in syntax tree\n");
#endif
                    $2.append($3);
                    $$ = std::make_unique<SyntaxFunctionDef>($2, $4, std::move($6), std::move($8), true);
                }
            ;

optFormals  :   /* empty */             { $$ = std::list<std::unique_ptr<SyntaxFormal>>(); }
            |   formalList              { $$ = std::move($1); }
            ;

formalList  :   formal                  { $$.push_back(std::move($1)); }
            |   formalList ',' formal   { $1.push_back(std::move($3)); $$ = std::move($1); }
            ;

formal      :   identifier
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting labeled formal argument without default in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxFormal>($1, nullptr );
                }
            |   identifier EQUAL expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting labeled formal argument with default in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxFormal>($1, std::move($3));
                }
            |   typeSpec identifier
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting typed labeled formal argument without default in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxFormal>($1, $2, nullptr);
                }
            |   typeSpec identifier EQUAL expression
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting typed labeled formal argument with default in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxFormal>($1, $2, std::move($4));
                }
            ;

typeSpec    :   identifier optDims                      { $1.append($2); $$ = std::move($1); }
            |   MOD_CONST identifier optDims            { $2.append($3); $2.insert(0, "const "); $$ = std::move($2); }
            |   MOD_DYNAMIC identifier optDims          { $2.append($3); $2.insert(0, "dynamic "); $$ = std::move($2); }
            |   MOD_STOCHASTIC identifier optDims       { $2.append($3); $2.insert(0, "stochastic "); $$ = std::move($2); }
            |   MOD_DETERMINISTIC identifier optDims    { $2.append($3); $2.insert(0, "deterministic "); $$ = std::move($2); }
            ;

optDims     :   /* empty */                 { $$ = std::string(""); }
            |   dimList                     { $$ = std::move($1); }
            ;

dimList     :   '[' ']'                     { $$ = std::string("[]"); }
            |   dimList '[' ']'             { $1.append("[]"); $$ = std::move($1); }
            ;

stmts       :   '{' stmtList '}'                { $$ = std::move($2); }
            |   stmt_or_expr
                { $$.push_back(std::move($1)); }
            ;

stmtList    :   /* empty */                 { $$ = std::list<std::unique_ptr<SyntaxElement>>(); }
            |   stmt_or_expr                { $$.push_back(std::move($1)); }
            |   stmtList ';' stmt_or_expr   { $1.push_back(std::move($3)); $$ = std::move($1); }
            |   stmtList ';'                { $$ = std::move($1); }
            |   stmtList '\n' stmt_or_expr  { $1.push_back(std::move($3)); $$ = std::move($1); }
            |   stmtList '\n'               { $$ = std::move($1); }
            ;

statement   :   ifStatement             { $$ = std::move($1); }
            |   forStatement            { $$ = std::move($1); }
            |   whileStatement          { $$ = std::move($1); }
            |   nextStatement           { $$ = std::move($1); }
            |   breakStatement          { $$ = std::move($1); }
            |   returnStatement         { $$ = std::move($1); }
            ;

stmt_or_expr    :   statement           { $$ = std::move($1); }
                |   expression          { $$ = std::move($1); }
                ;

declaration     :   classDef            { $$ = std::move($1); }
                |   functionDef         { $$ = std::move($1); }
                |   procedureDef        { $$ = std::move($1); }
                |   identifier optElements identifier
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable declaration in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxVariableDecl>($1, std::move($2), $3);
                }
                ;

memberDefs      :   /* empty */                 { $$ = std::list<std::unique_ptr<SyntaxElement>>(); }
                |   memberDef                   { $$.push_back(std::move($1)); }
                |   memberDefs ';' memberDef    { $1.push_back(std::move($3)); $$ = std::move($1); }
                |   memberDefs ';'              { $$ = std::move($1); }
                |   memberDefs '\n' memberDef   { $1.push_back(std::move($3)); $$ = std::move($1); }
                |   memberDefs '\n'             { $$ = std::move($1); }
                ;

memberDef   :   formal              { $$ = std::move($1); }
            |   PROTECTED formal    { $2->setIsProtected(); $$ = std::move($2); }
            |   functionDef         { $$ = std::move($1); }
            |   procedureDef        { $$ = std::move($1); }
            ;

classDef    :   CLASS identifier ':' identifier '{' memberDefs '}'
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting class definition (CLASS_DEF) in syntax tree\n");
#endif
                    $$ = std::make_unique<SyntaxClassDef>($2, $4, std::move($6));
                }
            ;

ifStatement :   IF cond stmts               { $$ = std::make_unique<SyntaxStatement>(SyntaxStatement::If, std::move($2), std::move($3)); }
            |   IF cond stmts ELSE stmts    { $$ = std::make_unique<SyntaxStatement>(SyntaxStatement::IfElse, std::move($2), std::move($3), std::move($5)); }

cond    :   '(' expression ')'    { $$ = std::move($2); }
        ;

forStatement    :   FOR forCond stmts   { $$ = std::make_unique<SyntaxStatement>(SyntaxStatement::For, std::move($2), std::move($3)); }
                ;

forCond     :   '(' identifier IN expression ')'    { $$ = std::make_unique<SyntaxForLoop>($2, std::move($4)); }
            ;

whileStatement  :   WHILE cond stmts    { $$ = std::make_unique<SyntaxStatement>(SyntaxStatement::While, std::move($2), std::move($3)); }
                ;

nextStatement   :   NEXT    { $$ = std::make_unique<SyntaxStatement>(SyntaxStatement::Next); }
                ;

breakStatement  :   BREAK   { $$ = std::make_unique<SyntaxStatement>(SyntaxStatement::Break); }
                ;

returnStatement :   RETURN              { $$ = std::make_unique<SyntaxStatement>(SyntaxStatement::Return); }
                |   RETURN expression   { $$ = std::make_unique<SyntaxStatement>(SyntaxStatement::Return, std::move($2)); }
                ;

identifier  :   NAME    { $$ = std::move($1); }
            ;


vector      :   '[' vectorList ']'      { $$ = std::move($2); }
            ;

vectorList  :   vectorList ',' expression   { $1.push_back(std::make_unique<SyntaxLabeledExpr>("", std::move($3))); $$ = std::move($1); }
            |   expression
                { $$.push_back(std::make_unique<SyntaxLabeledExpr>("", std::move($1))); }
            ;

constant    :   FALSE
                { $$ = std::make_unique<SyntaxConstant>( std::make_unique<RlBoolean>(false) ); }
            |   TRUE
                { $$ = std::make_unique<SyntaxConstant>( std::make_unique<RlBoolean>(true) ); }
            |   RBNULL
                { $$ = std::make_unique<SyntaxConstant>( nullptr ); }
            |   RBTAB
                { $$ = std::make_unique<SyntaxConstant>( std::make_unique<RlString>("\t") ); }
            |   RBINF
                { $$ = std::make_unique<SyntaxConstant>( std::make_unique<RealPos>( RbConstants::Double::inf ) ); }
            |   INT
                {
                    if ( $1 < 0 ) {
                        $$ = std::make_unique<SyntaxConstant>( std::make_unique<Integer>($1) );
                    }
                    else {
                        $$ = std::make_unique<SyntaxConstant>( std::make_unique<Natural>($1) );
                    }
                }
            |   STRING
                { $$ = std::make_unique<SyntaxConstant>( std::make_unique<RlString>($1) ); }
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
                        $$ = std::make_unique<SyntaxConstant>( std::make_unique<Probability>($1) );
                    }
                    else if ($1 >= 0.0) {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting RealPos constant in syntax tree \n");
#endif
                        $$ = std::make_unique<SyntaxConstant>( std::make_unique<RealPos>($1) );
                    }
                    else {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting Real constant in syntax tree \n");
#endif
                        $$ = std::make_unique<SyntaxConstant>( std::make_unique<Real>($1) );
                    }
                }
            ;

%%


RevLanguage::GrammarParser::location_type last_error_location;

// Save the existing scanner-based diagnostic range independently of the parser stack.
void RevLanguage::GrammarParser::error(const location_type&, const std::string& msg)
{
#ifdef DEBUG_BISON_FLEX
    printf("Bison code said: %s\n", msg.c_str());
#endif
    foundErrorBeforeEnd = !foundNewline;
    last_error_location.begin.column = yycolumn - yyleng;
    last_error_location.end.column = yycolumn;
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
