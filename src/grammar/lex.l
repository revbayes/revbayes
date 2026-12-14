%{
/**
 * @file
 * Lexicographical analysis for the Rev language.
 *
 * @brief Lexicographical analysis using flex
 *
 * @author Fredrik Ronquist and Sebastian Hoehna
 */

/* The following statements go into the resulting cpp code */

/* Define the call-back function for receiving input */
#define YY_INPUT rrinput

#include <cstring>

/* Hack for Windows */
#ifdef WIN32
#define strdup(a) _strdup(a)
#define fileno _fileno
#define YY_SKIP_YYWRAP
#define yywrap() 1
int isatty(int) { return 0; }
#else
extern "C" { 
   char *strdup(const char *s);
}
#define YY_SKIP_YYWRAP
#define yywrap() 1
#endif
    
    
#ifndef WIN32
#include <unistd.h> // for isatty()
#endif

/* Include objects needed to understand grammar.tab.h */
#include "RbOptions.h"     // To catch any parser debug flags
#include "Parser.h"
#include "RlString.h"
#include "SyntaxElement.h"
#include "SyntaxFormal.h"
#include "SyntaxFunctionCall.h"
#include "SyntaxLabeledExpr.h"

#include "grammar.tab.h"

using token = RevLanguage::GrammarParser::token;
#define YY_DECL int yylex(RevLanguage::GrammarParser::value_type* value, RevLanguage::GrammarParser::location_type* location)

#define YY_NEVER_INTERACTIVE 1
extern void rrinput(char *,size_t &,size_t);
#define YY_NO_UNISTD_H

size_t yycolumn;

// Bison locations use an exclusive end column; keep the existing input column counter.
#define YY_USER_ACTION location->begin.column = yycolumn; yycolumn += yyleng; location->end.column = yycolumn;

%}

DIGIT    [0-9] 
EXP      [Ee][+-]?[0-9]+
ID       [_]*[a-zA-Z][a-zA-Z0-9_]*
STRING   \x22(\\.|[^\"])*\x22
COMMENT  \x23.*

%%
function                                {
                                            return token::FUNCTION;
                                        }
procedure                               {
                                            return token::PROCEDURE;
                                        }
class                                   {
                                            return token::CLASS;
                                        }
for                                     {
                                            return token::FOR;
                                        }
in                                      {
                                            return token::IN;
                                        }
if                                      {
                                            return token::IF;
                                        }
else                                    {
                                            return token::ELSE;
                                        }
while                                   {
                                            return token::WHILE;
                                        }
next                                    {
                                            return token::NEXT;
                                        }
break                                   {
                                            return token::BREAK;
                                        }
return                                  {
                                            return token::RETURN;
                                        }
null                                    {
                                            return token::RBNULL;
                                        }
tab                                     {
                                            return token::RBTAB;
                                        }
false                                   {
                                            return token::FALSE;
                                        }
true                                    {
                                            return token::TRUE;
                                        }
NULL                                    {
                                            return token::RBNULL;
                                        }
TAB                                     {
                                            return token::RBTAB;
                                        }
Inf                                     {
                                            return token::RBINF;
                                        }
FALSE                                   {
                                            return token::FALSE;
                                        }
TRUE                                    {
                                            return token::TRUE;
                                        }
const                                   {
                                            return token::MOD_CONST;
                                        }
dynamic                                 {
                                            return token::MOD_DYNAMIC;
                                        }
stochastic                              {
                                            return token::MOD_STOCHASTIC;
                                        }
deterministic                           {
                                            return token::MOD_DETERMINISTIC;
                                        }
protected                               {
                                            return token::PROTECTED;
                                        }
{DIGIT}+"."{DIGIT}*({EXP})?             {
#ifdef DEBUG_BISON_FLEX
                                            printf("Flex found real %s -- ", yytext);
#endif
                                            value->emplace<double>(strtod(yytext,NULL));
#ifdef DEBUG_BISON_FLEX
                                            printf("double value = %f\n",value->as<double>());
#endif
                                            return token::REAL;
                                        }
{DIGIT}*"."{DIGIT}+({EXP})?             {
                                            value->emplace<double>(strtod(yytext,NULL));
                                            return token::REAL;
                                        }
{DIGIT}+{EXP}                           { 
                                            /* Treat ints with exponents as floating point values */
                                            value->emplace<double>(strtod(yytext,NULL));
                                            return token::REAL;
                                        }
{DIGIT}+                                {
                                            value->emplace<std::int64_t>(strtoll(yytext,NULL,10));
                                            if ((value->as<std::int64_t>() == LLONG_MIN || value->as<std::int64_t>() == LLONG_MAX) && errno == ERANGE) {
                                                yy_fatal_error("Integer value out of range.");
                                            }
                                            return token::INT;
                                        }
{ID}                                    {
                                            value->emplace<std::string>(yytext, yyleng);
                                            return token::NAME;
                                        }
{STRING}                                {
                                            /* Strip quotes from string */
                                            value->emplace<std::string>(yytext + 1, yyleng - 2);
                                            return token::STRING;
                                        }
{COMMENT}                               {
                                            /* Ignore comment */
                                        }
"<-"                                    {
                                            return token::ARROW_ASSIGN;
                                        }
":="                                    {
                                            return token::EQUATION_ASSIGN;
                                        }
"~"                                     {
                                            return token::TILDE_ASSIGN;
                                        }
"<-&"                                   {
                                            return token::REFERENCE_ASSIGN;
                                        }
"+="                                    {
                                            return token::ADDITION_ASSIGN;
                                        }
"-="                                    {
                                            return token::SUBTRACTION_ASSIGN;
                                        }
"*="                                    {
                                            return token::MULTIPLICATION_ASSIGN;
                                        }
"/="                                    {
                                            return token::DIVISION_ASSIGN;
                                        }
"++"                                    {
                                            return token::INCREMENT;
                                        }
"--"                                    {
                                            return token::DECREMENT;
                                        }
"="                                     {
                                            return token::EQUAL;
                                        }
"&"                                     {
                                            return token::AND;
                                        }
"|"                                     {
                                            return token::OR;
                                        }
"&&"                                    {
                                            return token::AND;
                                        }
"||"                                    {
                                            return token::OR;
                                        }
">"                                     {
                                            return token::GT;
                                        }
">="                                    {
                                            return token::GE;
                                        }
"<"                                     {
                                            return token::LT;
                                        }
"<="                                    {
                                            return token::LE;
                                        }
"=="                                    {
                                            return token::EQ;
                                        }
"!="                                    {
                                            return token::NE;
                                        }
"|>"                                    {
                                            return token::PIPE;
                                        }
"_"                                     {
                                            return token::PIPE_PLACEHOLDER;
                                        }
[ \t]+                                  {
                                            /* Ignore white space */
                                        }
"\n"                                    {
                                            foundNewline = true;
                                            return yytext[0];
                                        }
";"                                     {
                                            return yytext[0];
                                        }
.                                       {
                                            /* any character not matching existing rules */
                                            /* pass it onto the parser and let the parser handle it */
                                            return yytext[0];
                                        }
%%

// A failed parse action can leave part of the abandoned command buffered in Flex.
void discardScannerInput()
{
    YY_FLUSH_BUFFER;
}
