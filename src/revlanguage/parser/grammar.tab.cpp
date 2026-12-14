// A Bison parser, made by GNU Bison 3.8.2.

// Skeleton implementation for Bison LALR(1) parsers in C++

// Copyright (C) 2002-2015, 2018-2021 Free Software Foundation, Inc.

// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.

// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://www.gnu.org/licenses/>.

// As a special exception, you may create a larger work that contains
// part or all of the Bison parser skeleton and distribute that work
// under terms of your choice, so long as that work isn't itself a
// parser generator using the skeleton or a modified version thereof
// as a parser skeleton.  Alternatively, if you modify or redistribute
// the parser skeleton itself, you may (at your option) remove this
// special exception, which will cause the skeleton and the resulting
// Bison output files to be licensed under the GNU General Public
// License without this special exception.

// This special exception was added by the Free Software Foundation in
// version 2.2 of Bison.

// DO NOT RELY ON FEATURES THAT ARE NOT DOCUMENTED in the manual,
// especially those whose name start with YY_ or yy_.  They are
// private implementation details that can be changed or removed.



// First part of user prologue.
#line 1 "./grammar.y"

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

#line 122 "./grammar.tab.cpp"


#include "grammar.tab.h"




#ifndef YY_
# if defined YYENABLE_NLS && YYENABLE_NLS
#  if ENABLE_NLS
#   include <libintl.h> // FIXME: INFRINGES ON USER NAME SPACE.
#   define YY_(msgid) dgettext ("bison-runtime", msgid)
#  endif
# endif
# ifndef YY_
#  define YY_(msgid) msgid
# endif
#endif


// Whether we are compiled with exception support.
#ifndef YY_EXCEPTIONS
# if defined __GNUC__ && !defined __EXCEPTIONS
#  define YY_EXCEPTIONS 0
# else
#  define YY_EXCEPTIONS 1
# endif
#endif

#define YYRHSLOC(Rhs, K) ((Rhs)[K].location)
/* YYLLOC_DEFAULT -- Set CURRENT to span from RHS[1] to RHS[N].
   If N is 0, then set CURRENT to the empty location which ends
   the previous symbol: RHS[0] (always defined).  */

# ifndef YYLLOC_DEFAULT
#  define YYLLOC_DEFAULT(Current, Rhs, N)                               \
    do                                                                  \
      if (N)                                                            \
        {                                                               \
          (Current).begin  = YYRHSLOC (Rhs, 1).begin;                   \
          (Current).end    = YYRHSLOC (Rhs, N).end;                     \
        }                                                               \
      else                                                              \
        {                                                               \
          (Current).begin = (Current).end = YYRHSLOC (Rhs, 0).end;      \
        }                                                               \
    while (false)
# endif


// Enable debugging if requested.
#if YYDEBUG

// A pseudo ostream that takes yydebug_ into account.
# define YYCDEBUG if (yydebug_) (*yycdebug_)

# define YY_SYMBOL_PRINT(Title, Symbol)         \
  do {                                          \
    if (yydebug_)                               \
    {                                           \
      *yycdebug_ << Title << ' ';               \
      yy_print_ (*yycdebug_, Symbol);           \
      *yycdebug_ << '\n';                       \
    }                                           \
  } while (false)

# define YY_REDUCE_PRINT(Rule)          \
  do {                                  \
    if (yydebug_)                       \
      yy_reduce_print_ (Rule);          \
  } while (false)

# define YY_STACK_PRINT()               \
  do {                                  \
    if (yydebug_)                       \
      yy_stack_print_ ();                \
  } while (false)

#else // !YYDEBUG

# define YYCDEBUG if (false) std::cerr
# define YY_SYMBOL_PRINT(Title, Symbol)  YY_USE (Symbol)
# define YY_REDUCE_PRINT(Rule)           static_cast<void> (0)
# define YY_STACK_PRINT()                static_cast<void> (0)

#endif // !YYDEBUG

#define yyerrok         (yyerrstatus_ = 0)
#define yyclearin       (yyla.clear ())

#define YYACCEPT        goto yyacceptlab
#define YYABORT         goto yyabortlab
#define YYERROR         goto yyerrorlab
#define YYRECOVERING()  (!!yyerrstatus_)

#line 84 "./grammar.y"
namespace RevLanguage {
#line 220 "./grammar.tab.cpp"

  /// Build a parser object.
  GrammarParser::GrammarParser ()
#if YYDEBUG
    : yydebug_ (false),
      yycdebug_ (&std::cerr)
#else

#endif
  {}

  GrammarParser::~GrammarParser ()
  {}

  GrammarParser::syntax_error::~syntax_error () YY_NOEXCEPT YY_NOTHROW
  {}

  /*---------.
  | symbol.  |
  `---------*/

  // basic_symbol.
  template <typename Base>
  GrammarParser::basic_symbol<Base>::basic_symbol (const basic_symbol& that)
    : Base (that)
    , value ()
    , location (that.location)
  {
    switch (this->kind ())
    {
      case symbol_kind::S_REAL: // REAL
        value.copy< double > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_INT: // INT
        value.copy< std::int64_t > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_optElements: // optElements
      case symbol_kind::S_elementList: // elementList
      case symbol_kind::S_stmts: // stmts
      case symbol_kind::S_stmtList: // stmtList
      case symbol_kind::S_memberDefs: // memberDefs
        value.copy< std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_optFormals: // optFormals
      case symbol_kind::S_formalList: // formalList
        value.copy< std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_optArguments: // optArguments
      case symbol_kind::S_argumentList: // argumentList
      case symbol_kind::S_vector: // vector
      case symbol_kind::S_vectorList: // vectorList
        value.copy< std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_NAME: // NAME
      case symbol_kind::S_STRING: // STRING
      case symbol_kind::S_typeSpec: // typeSpec
      case symbol_kind::S_optDims: // optDims
      case symbol_kind::S_dimList: // dimList
      case symbol_kind::S_identifier: // identifier
        value.copy< std::string > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_expression: // expression
      case symbol_kind::S_arrowAssign: // arrowAssign
      case symbol_kind::S_tildeAssign: // tildeAssign
      case symbol_kind::S_equationAssign: // equationAssign
      case symbol_kind::S_workspaceAssign: // workspaceAssign
      case symbol_kind::S_referenceAssign: // referenceAssign
      case symbol_kind::S_additionAssign: // additionAssign
      case symbol_kind::S_subtractionAssign: // subtractionAssign
      case symbol_kind::S_multiplicationAssign: // multiplicationAssign
      case symbol_kind::S_divisionAssign: // divisionAssign
      case symbol_kind::S_variable: // variable
      case symbol_kind::S_functionDef: // functionDef
      case symbol_kind::S_procedureDef: // procedureDef
      case symbol_kind::S_statement: // statement
      case symbol_kind::S_stmt_or_expr: // stmt_or_expr
      case symbol_kind::S_declaration: // declaration
      case symbol_kind::S_memberDef: // memberDef
      case symbol_kind::S_classDef: // classDef
      case symbol_kind::S_ifStatement: // ifStatement
      case symbol_kind::S_cond: // cond
      case symbol_kind::S_forStatement: // forStatement
      case symbol_kind::S_forCond: // forCond
      case symbol_kind::S_whileStatement: // whileStatement
      case symbol_kind::S_nextStatement: // nextStatement
      case symbol_kind::S_breakStatement: // breakStatement
      case symbol_kind::S_returnStatement: // returnStatement
      case symbol_kind::S_constant: // constant
        value.copy< std::unique_ptr<RevLanguage::SyntaxElement> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_formal: // formal
        value.copy< std::unique_ptr<RevLanguage::SyntaxFormal> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_fxnCall: // fxnCall
      case symbol_kind::S_functionCall: // functionCall
        value.copy< std::unique_ptr<RevLanguage::SyntaxFunctionCall> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_argument: // argument
        value.copy< std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > (YY_MOVE (that.value));
        break;

      default:
        break;
    }

  }




  template <typename Base>
  GrammarParser::symbol_kind_type
  GrammarParser::basic_symbol<Base>::type_get () const YY_NOEXCEPT
  {
    return this->kind ();
  }


  template <typename Base>
  bool
  GrammarParser::basic_symbol<Base>::empty () const YY_NOEXCEPT
  {
    return this->kind () == symbol_kind::S_YYEMPTY;
  }

  template <typename Base>
  void
  GrammarParser::basic_symbol<Base>::move (basic_symbol& s)
  {
    super_type::move (s);
    switch (this->kind ())
    {
      case symbol_kind::S_REAL: // REAL
        value.move< double > (YY_MOVE (s.value));
        break;

      case symbol_kind::S_INT: // INT
        value.move< std::int64_t > (YY_MOVE (s.value));
        break;

      case symbol_kind::S_optElements: // optElements
      case symbol_kind::S_elementList: // elementList
      case symbol_kind::S_stmts: // stmts
      case symbol_kind::S_stmtList: // stmtList
      case symbol_kind::S_memberDefs: // memberDefs
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > (YY_MOVE (s.value));
        break;

      case symbol_kind::S_optFormals: // optFormals
      case symbol_kind::S_formalList: // formalList
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > (YY_MOVE (s.value));
        break;

      case symbol_kind::S_optArguments: // optArguments
      case symbol_kind::S_argumentList: // argumentList
      case symbol_kind::S_vector: // vector
      case symbol_kind::S_vectorList: // vectorList
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > (YY_MOVE (s.value));
        break;

      case symbol_kind::S_NAME: // NAME
      case symbol_kind::S_STRING: // STRING
      case symbol_kind::S_typeSpec: // typeSpec
      case symbol_kind::S_optDims: // optDims
      case symbol_kind::S_dimList: // dimList
      case symbol_kind::S_identifier: // identifier
        value.move< std::string > (YY_MOVE (s.value));
        break;

      case symbol_kind::S_expression: // expression
      case symbol_kind::S_arrowAssign: // arrowAssign
      case symbol_kind::S_tildeAssign: // tildeAssign
      case symbol_kind::S_equationAssign: // equationAssign
      case symbol_kind::S_workspaceAssign: // workspaceAssign
      case symbol_kind::S_referenceAssign: // referenceAssign
      case symbol_kind::S_additionAssign: // additionAssign
      case symbol_kind::S_subtractionAssign: // subtractionAssign
      case symbol_kind::S_multiplicationAssign: // multiplicationAssign
      case symbol_kind::S_divisionAssign: // divisionAssign
      case symbol_kind::S_variable: // variable
      case symbol_kind::S_functionDef: // functionDef
      case symbol_kind::S_procedureDef: // procedureDef
      case symbol_kind::S_statement: // statement
      case symbol_kind::S_stmt_or_expr: // stmt_or_expr
      case symbol_kind::S_declaration: // declaration
      case symbol_kind::S_memberDef: // memberDef
      case symbol_kind::S_classDef: // classDef
      case symbol_kind::S_ifStatement: // ifStatement
      case symbol_kind::S_cond: // cond
      case symbol_kind::S_forStatement: // forStatement
      case symbol_kind::S_forCond: // forCond
      case symbol_kind::S_whileStatement: // whileStatement
      case symbol_kind::S_nextStatement: // nextStatement
      case symbol_kind::S_breakStatement: // breakStatement
      case symbol_kind::S_returnStatement: // returnStatement
      case symbol_kind::S_constant: // constant
        value.move< std::unique_ptr<RevLanguage::SyntaxElement> > (YY_MOVE (s.value));
        break;

      case symbol_kind::S_formal: // formal
        value.move< std::unique_ptr<RevLanguage::SyntaxFormal> > (YY_MOVE (s.value));
        break;

      case symbol_kind::S_fxnCall: // fxnCall
      case symbol_kind::S_functionCall: // functionCall
        value.move< std::unique_ptr<RevLanguage::SyntaxFunctionCall> > (YY_MOVE (s.value));
        break;

      case symbol_kind::S_argument: // argument
        value.move< std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > (YY_MOVE (s.value));
        break;

      default:
        break;
    }

    location = YY_MOVE (s.location);
  }

  // by_kind.
  GrammarParser::by_kind::by_kind () YY_NOEXCEPT
    : kind_ (symbol_kind::S_YYEMPTY)
  {}

#if 201103L <= YY_CPLUSPLUS
  GrammarParser::by_kind::by_kind (by_kind&& that) YY_NOEXCEPT
    : kind_ (that.kind_)
  {
    that.clear ();
  }
#endif

  GrammarParser::by_kind::by_kind (const by_kind& that) YY_NOEXCEPT
    : kind_ (that.kind_)
  {}

  GrammarParser::by_kind::by_kind (token_kind_type t) YY_NOEXCEPT
    : kind_ (yytranslate_ (t))
  {}



  void
  GrammarParser::by_kind::clear () YY_NOEXCEPT
  {
    kind_ = symbol_kind::S_YYEMPTY;
  }

  void
  GrammarParser::by_kind::move (by_kind& that)
  {
    kind_ = that.kind_;
    that.clear ();
  }

  GrammarParser::symbol_kind_type
  GrammarParser::by_kind::kind () const YY_NOEXCEPT
  {
    return kind_;
  }


  GrammarParser::symbol_kind_type
  GrammarParser::by_kind::type_get () const YY_NOEXCEPT
  {
    return this->kind ();
  }



  // by_state.
  GrammarParser::by_state::by_state () YY_NOEXCEPT
    : state (empty_state)
  {}

  GrammarParser::by_state::by_state (const by_state& that) YY_NOEXCEPT
    : state (that.state)
  {}

  void
  GrammarParser::by_state::clear () YY_NOEXCEPT
  {
    state = empty_state;
  }

  void
  GrammarParser::by_state::move (by_state& that)
  {
    state = that.state;
    that.clear ();
  }

  GrammarParser::by_state::by_state (state_type s) YY_NOEXCEPT
    : state (s)
  {}

  GrammarParser::symbol_kind_type
  GrammarParser::by_state::kind () const YY_NOEXCEPT
  {
    if (state == empty_state)
      return symbol_kind::S_YYEMPTY;
    else
      return YY_CAST (symbol_kind_type, yystos_[+state]);
  }

  GrammarParser::stack_symbol_type::stack_symbol_type ()
  {}

  GrammarParser::stack_symbol_type::stack_symbol_type (YY_RVREF (stack_symbol_type) that)
    : super_type (YY_MOVE (that.state), YY_MOVE (that.location))
  {
    switch (that.kind ())
    {
      case symbol_kind::S_REAL: // REAL
        value.YY_MOVE_OR_COPY< double > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_INT: // INT
        value.YY_MOVE_OR_COPY< std::int64_t > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_optElements: // optElements
      case symbol_kind::S_elementList: // elementList
      case symbol_kind::S_stmts: // stmts
      case symbol_kind::S_stmtList: // stmtList
      case symbol_kind::S_memberDefs: // memberDefs
        value.YY_MOVE_OR_COPY< std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_optFormals: // optFormals
      case symbol_kind::S_formalList: // formalList
        value.YY_MOVE_OR_COPY< std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_optArguments: // optArguments
      case symbol_kind::S_argumentList: // argumentList
      case symbol_kind::S_vector: // vector
      case symbol_kind::S_vectorList: // vectorList
        value.YY_MOVE_OR_COPY< std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_NAME: // NAME
      case symbol_kind::S_STRING: // STRING
      case symbol_kind::S_typeSpec: // typeSpec
      case symbol_kind::S_optDims: // optDims
      case symbol_kind::S_dimList: // dimList
      case symbol_kind::S_identifier: // identifier
        value.YY_MOVE_OR_COPY< std::string > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_expression: // expression
      case symbol_kind::S_arrowAssign: // arrowAssign
      case symbol_kind::S_tildeAssign: // tildeAssign
      case symbol_kind::S_equationAssign: // equationAssign
      case symbol_kind::S_workspaceAssign: // workspaceAssign
      case symbol_kind::S_referenceAssign: // referenceAssign
      case symbol_kind::S_additionAssign: // additionAssign
      case symbol_kind::S_subtractionAssign: // subtractionAssign
      case symbol_kind::S_multiplicationAssign: // multiplicationAssign
      case symbol_kind::S_divisionAssign: // divisionAssign
      case symbol_kind::S_variable: // variable
      case symbol_kind::S_functionDef: // functionDef
      case symbol_kind::S_procedureDef: // procedureDef
      case symbol_kind::S_statement: // statement
      case symbol_kind::S_stmt_or_expr: // stmt_or_expr
      case symbol_kind::S_declaration: // declaration
      case symbol_kind::S_memberDef: // memberDef
      case symbol_kind::S_classDef: // classDef
      case symbol_kind::S_ifStatement: // ifStatement
      case symbol_kind::S_cond: // cond
      case symbol_kind::S_forStatement: // forStatement
      case symbol_kind::S_forCond: // forCond
      case symbol_kind::S_whileStatement: // whileStatement
      case symbol_kind::S_nextStatement: // nextStatement
      case symbol_kind::S_breakStatement: // breakStatement
      case symbol_kind::S_returnStatement: // returnStatement
      case symbol_kind::S_constant: // constant
        value.YY_MOVE_OR_COPY< std::unique_ptr<RevLanguage::SyntaxElement> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_formal: // formal
        value.YY_MOVE_OR_COPY< std::unique_ptr<RevLanguage::SyntaxFormal> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_fxnCall: // fxnCall
      case symbol_kind::S_functionCall: // functionCall
        value.YY_MOVE_OR_COPY< std::unique_ptr<RevLanguage::SyntaxFunctionCall> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_argument: // argument
        value.YY_MOVE_OR_COPY< std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > (YY_MOVE (that.value));
        break;

      default:
        break;
    }

#if 201103L <= YY_CPLUSPLUS
    // that is emptied.
    that.state = empty_state;
#endif
  }

  GrammarParser::stack_symbol_type::stack_symbol_type (state_type s, YY_MOVE_REF (symbol_type) that)
    : super_type (s, YY_MOVE (that.location))
  {
    switch (that.kind ())
    {
      case symbol_kind::S_REAL: // REAL
        value.move< double > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_INT: // INT
        value.move< std::int64_t > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_optElements: // optElements
      case symbol_kind::S_elementList: // elementList
      case symbol_kind::S_stmts: // stmts
      case symbol_kind::S_stmtList: // stmtList
      case symbol_kind::S_memberDefs: // memberDefs
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_optFormals: // optFormals
      case symbol_kind::S_formalList: // formalList
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_optArguments: // optArguments
      case symbol_kind::S_argumentList: // argumentList
      case symbol_kind::S_vector: // vector
      case symbol_kind::S_vectorList: // vectorList
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_NAME: // NAME
      case symbol_kind::S_STRING: // STRING
      case symbol_kind::S_typeSpec: // typeSpec
      case symbol_kind::S_optDims: // optDims
      case symbol_kind::S_dimList: // dimList
      case symbol_kind::S_identifier: // identifier
        value.move< std::string > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_expression: // expression
      case symbol_kind::S_arrowAssign: // arrowAssign
      case symbol_kind::S_tildeAssign: // tildeAssign
      case symbol_kind::S_equationAssign: // equationAssign
      case symbol_kind::S_workspaceAssign: // workspaceAssign
      case symbol_kind::S_referenceAssign: // referenceAssign
      case symbol_kind::S_additionAssign: // additionAssign
      case symbol_kind::S_subtractionAssign: // subtractionAssign
      case symbol_kind::S_multiplicationAssign: // multiplicationAssign
      case symbol_kind::S_divisionAssign: // divisionAssign
      case symbol_kind::S_variable: // variable
      case symbol_kind::S_functionDef: // functionDef
      case symbol_kind::S_procedureDef: // procedureDef
      case symbol_kind::S_statement: // statement
      case symbol_kind::S_stmt_or_expr: // stmt_or_expr
      case symbol_kind::S_declaration: // declaration
      case symbol_kind::S_memberDef: // memberDef
      case symbol_kind::S_classDef: // classDef
      case symbol_kind::S_ifStatement: // ifStatement
      case symbol_kind::S_cond: // cond
      case symbol_kind::S_forStatement: // forStatement
      case symbol_kind::S_forCond: // forCond
      case symbol_kind::S_whileStatement: // whileStatement
      case symbol_kind::S_nextStatement: // nextStatement
      case symbol_kind::S_breakStatement: // breakStatement
      case symbol_kind::S_returnStatement: // returnStatement
      case symbol_kind::S_constant: // constant
        value.move< std::unique_ptr<RevLanguage::SyntaxElement> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_formal: // formal
        value.move< std::unique_ptr<RevLanguage::SyntaxFormal> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_fxnCall: // fxnCall
      case symbol_kind::S_functionCall: // functionCall
        value.move< std::unique_ptr<RevLanguage::SyntaxFunctionCall> > (YY_MOVE (that.value));
        break;

      case symbol_kind::S_argument: // argument
        value.move< std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > (YY_MOVE (that.value));
        break;

      default:
        break;
    }

    // that is emptied.
    that.kind_ = symbol_kind::S_YYEMPTY;
  }

#if YY_CPLUSPLUS < 201103L
  GrammarParser::stack_symbol_type&
  GrammarParser::stack_symbol_type::operator= (const stack_symbol_type& that)
  {
    state = that.state;
    switch (that.kind ())
    {
      case symbol_kind::S_REAL: // REAL
        value.copy< double > (that.value);
        break;

      case symbol_kind::S_INT: // INT
        value.copy< std::int64_t > (that.value);
        break;

      case symbol_kind::S_optElements: // optElements
      case symbol_kind::S_elementList: // elementList
      case symbol_kind::S_stmts: // stmts
      case symbol_kind::S_stmtList: // stmtList
      case symbol_kind::S_memberDefs: // memberDefs
        value.copy< std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > (that.value);
        break;

      case symbol_kind::S_optFormals: // optFormals
      case symbol_kind::S_formalList: // formalList
        value.copy< std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > (that.value);
        break;

      case symbol_kind::S_optArguments: // optArguments
      case symbol_kind::S_argumentList: // argumentList
      case symbol_kind::S_vector: // vector
      case symbol_kind::S_vectorList: // vectorList
        value.copy< std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > (that.value);
        break;

      case symbol_kind::S_NAME: // NAME
      case symbol_kind::S_STRING: // STRING
      case symbol_kind::S_typeSpec: // typeSpec
      case symbol_kind::S_optDims: // optDims
      case symbol_kind::S_dimList: // dimList
      case symbol_kind::S_identifier: // identifier
        value.copy< std::string > (that.value);
        break;

      case symbol_kind::S_expression: // expression
      case symbol_kind::S_arrowAssign: // arrowAssign
      case symbol_kind::S_tildeAssign: // tildeAssign
      case symbol_kind::S_equationAssign: // equationAssign
      case symbol_kind::S_workspaceAssign: // workspaceAssign
      case symbol_kind::S_referenceAssign: // referenceAssign
      case symbol_kind::S_additionAssign: // additionAssign
      case symbol_kind::S_subtractionAssign: // subtractionAssign
      case symbol_kind::S_multiplicationAssign: // multiplicationAssign
      case symbol_kind::S_divisionAssign: // divisionAssign
      case symbol_kind::S_variable: // variable
      case symbol_kind::S_functionDef: // functionDef
      case symbol_kind::S_procedureDef: // procedureDef
      case symbol_kind::S_statement: // statement
      case symbol_kind::S_stmt_or_expr: // stmt_or_expr
      case symbol_kind::S_declaration: // declaration
      case symbol_kind::S_memberDef: // memberDef
      case symbol_kind::S_classDef: // classDef
      case symbol_kind::S_ifStatement: // ifStatement
      case symbol_kind::S_cond: // cond
      case symbol_kind::S_forStatement: // forStatement
      case symbol_kind::S_forCond: // forCond
      case symbol_kind::S_whileStatement: // whileStatement
      case symbol_kind::S_nextStatement: // nextStatement
      case symbol_kind::S_breakStatement: // breakStatement
      case symbol_kind::S_returnStatement: // returnStatement
      case symbol_kind::S_constant: // constant
        value.copy< std::unique_ptr<RevLanguage::SyntaxElement> > (that.value);
        break;

      case symbol_kind::S_formal: // formal
        value.copy< std::unique_ptr<RevLanguage::SyntaxFormal> > (that.value);
        break;

      case symbol_kind::S_fxnCall: // fxnCall
      case symbol_kind::S_functionCall: // functionCall
        value.copy< std::unique_ptr<RevLanguage::SyntaxFunctionCall> > (that.value);
        break;

      case symbol_kind::S_argument: // argument
        value.copy< std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > (that.value);
        break;

      default:
        break;
    }

    location = that.location;
    return *this;
  }

  GrammarParser::stack_symbol_type&
  GrammarParser::stack_symbol_type::operator= (stack_symbol_type& that)
  {
    state = that.state;
    switch (that.kind ())
    {
      case symbol_kind::S_REAL: // REAL
        value.move< double > (that.value);
        break;

      case symbol_kind::S_INT: // INT
        value.move< std::int64_t > (that.value);
        break;

      case symbol_kind::S_optElements: // optElements
      case symbol_kind::S_elementList: // elementList
      case symbol_kind::S_stmts: // stmts
      case symbol_kind::S_stmtList: // stmtList
      case symbol_kind::S_memberDefs: // memberDefs
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > (that.value);
        break;

      case symbol_kind::S_optFormals: // optFormals
      case symbol_kind::S_formalList: // formalList
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > (that.value);
        break;

      case symbol_kind::S_optArguments: // optArguments
      case symbol_kind::S_argumentList: // argumentList
      case symbol_kind::S_vector: // vector
      case symbol_kind::S_vectorList: // vectorList
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > (that.value);
        break;

      case symbol_kind::S_NAME: // NAME
      case symbol_kind::S_STRING: // STRING
      case symbol_kind::S_typeSpec: // typeSpec
      case symbol_kind::S_optDims: // optDims
      case symbol_kind::S_dimList: // dimList
      case symbol_kind::S_identifier: // identifier
        value.move< std::string > (that.value);
        break;

      case symbol_kind::S_expression: // expression
      case symbol_kind::S_arrowAssign: // arrowAssign
      case symbol_kind::S_tildeAssign: // tildeAssign
      case symbol_kind::S_equationAssign: // equationAssign
      case symbol_kind::S_workspaceAssign: // workspaceAssign
      case symbol_kind::S_referenceAssign: // referenceAssign
      case symbol_kind::S_additionAssign: // additionAssign
      case symbol_kind::S_subtractionAssign: // subtractionAssign
      case symbol_kind::S_multiplicationAssign: // multiplicationAssign
      case symbol_kind::S_divisionAssign: // divisionAssign
      case symbol_kind::S_variable: // variable
      case symbol_kind::S_functionDef: // functionDef
      case symbol_kind::S_procedureDef: // procedureDef
      case symbol_kind::S_statement: // statement
      case symbol_kind::S_stmt_or_expr: // stmt_or_expr
      case symbol_kind::S_declaration: // declaration
      case symbol_kind::S_memberDef: // memberDef
      case symbol_kind::S_classDef: // classDef
      case symbol_kind::S_ifStatement: // ifStatement
      case symbol_kind::S_cond: // cond
      case symbol_kind::S_forStatement: // forStatement
      case symbol_kind::S_forCond: // forCond
      case symbol_kind::S_whileStatement: // whileStatement
      case symbol_kind::S_nextStatement: // nextStatement
      case symbol_kind::S_breakStatement: // breakStatement
      case symbol_kind::S_returnStatement: // returnStatement
      case symbol_kind::S_constant: // constant
        value.move< std::unique_ptr<RevLanguage::SyntaxElement> > (that.value);
        break;

      case symbol_kind::S_formal: // formal
        value.move< std::unique_ptr<RevLanguage::SyntaxFormal> > (that.value);
        break;

      case symbol_kind::S_fxnCall: // fxnCall
      case symbol_kind::S_functionCall: // functionCall
        value.move< std::unique_ptr<RevLanguage::SyntaxFunctionCall> > (that.value);
        break;

      case symbol_kind::S_argument: // argument
        value.move< std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > (that.value);
        break;

      default:
        break;
    }

    location = that.location;
    // that is emptied.
    that.state = empty_state;
    return *this;
  }
#endif

  template <typename Base>
  void
  GrammarParser::yy_destroy_ (const char* yymsg, basic_symbol<Base>& yysym) const
  {
    if (yymsg)
      YY_SYMBOL_PRINT (yymsg, yysym);
  }

#if YYDEBUG
  template <typename Base>
  void
  GrammarParser::yy_print_ (std::ostream& yyo, const basic_symbol<Base>& yysym) const
  {
    std::ostream& yyoutput = yyo;
    YY_USE (yyoutput);
    if (yysym.empty ())
      yyo << "empty symbol";
    else
      {
        symbol_kind_type yykind = yysym.kind ();
        yyo << (yykind < YYNTOKENS ? "token" : "nterm")
            << ' ' << yysym.name () << " ("
            << yysym.location << ": ";
        YY_USE (yykind);
        yyo << ')';
      }
  }
#endif

  void
  GrammarParser::yypush_ (const char* m, YY_MOVE_REF (stack_symbol_type) sym)
  {
    if (m)
      YY_SYMBOL_PRINT (m, sym);
    yystack_.push (YY_MOVE (sym));
  }

  void
  GrammarParser::yypush_ (const char* m, state_type s, YY_MOVE_REF (symbol_type) sym)
  {
#if 201103L <= YY_CPLUSPLUS
    yypush_ (m, stack_symbol_type (s, std::move (sym)));
#else
    stack_symbol_type ss (s, sym);
    yypush_ (m, ss);
#endif
  }

  void
  GrammarParser::yypop_ (int n) YY_NOEXCEPT
  {
    yystack_.pop (n);
  }

#if YYDEBUG
  std::ostream&
  GrammarParser::debug_stream () const
  {
    return *yycdebug_;
  }

  void
  GrammarParser::set_debug_stream (std::ostream& o)
  {
    yycdebug_ = &o;
  }


  GrammarParser::debug_level_type
  GrammarParser::debug_level () const
  {
    return yydebug_;
  }

  void
  GrammarParser::set_debug_level (debug_level_type l)
  {
    yydebug_ = l;
  }
#endif // YYDEBUG

  GrammarParser::state_type
  GrammarParser::yy_lr_goto_state_ (state_type yystate, int yysym)
  {
    int yyr = yypgoto_[yysym - YYNTOKENS] + yystate;
    if (0 <= yyr && yyr <= yylast_ && yycheck_[yyr] == yystate)
      return yytable_[yyr];
    else
      return yydefgoto_[yysym - YYNTOKENS];
  }

  bool
  GrammarParser::yy_pact_value_is_default_ (int yyvalue) YY_NOEXCEPT
  {
    return yyvalue == yypact_ninf_;
  }

  bool
  GrammarParser::yy_table_value_is_error_ (int yyvalue) YY_NOEXCEPT
  {
    return yyvalue == yytable_ninf_;
  }

  int
  GrammarParser::operator() ()
  {
    return parse ();
  }

  int
  GrammarParser::parse ()
  {
    int yyn;
    /// Length of the RHS of the rule being reduced.
    int yylen = 0;

    // Error handling.
    int yynerrs_ = 0;
    int yyerrstatus_ = 0;

    /// The lookahead symbol.
    symbol_type yyla;

    /// The locations where the error started and ended.
    stack_symbol_type yyerror_range[3];

    /// The return value of parse ().
    int yyresult;

#if YY_EXCEPTIONS
    try
#endif // YY_EXCEPTIONS
      {
    YYCDEBUG << "Starting parse\n";


    /* Initialize the stack.  The initial state will be set in
       yynewstate, since the latter expects the semantical and the
       location values to have been already stored, initialize these
       stacks with a primary value.  */
    yystack_.clear ();
    yypush_ (YY_NULLPTR, 0, YY_MOVE (yyla));

  /*-----------------------------------------------.
  | yynewstate -- push a new symbol on the stack.  |
  `-----------------------------------------------*/
  yynewstate:
    YYCDEBUG << "Entering state " << int (yystack_[0].state) << '\n';
    YY_STACK_PRINT ();

    // Accept?
    if (yystack_[0].state == yyfinal_)
      YYACCEPT;

    goto yybackup;


  /*-----------.
  | yybackup.  |
  `-----------*/
  yybackup:
    // Try to take a decision without lookahead.
    yyn = yypact_[+yystack_[0].state];
    if (yy_pact_value_is_default_ (yyn))
      goto yydefault;

    // Read a lookahead token.
    if (yyla.empty ())
      {
        YYCDEBUG << "Reading a token\n";
#if YY_EXCEPTIONS
        try
#endif // YY_EXCEPTIONS
          {
            yyla.kind_ = yytranslate_ (yylex (&yyla.value, &yyla.location));
          }
#if YY_EXCEPTIONS
        catch (const syntax_error& yyexc)
          {
            YYCDEBUG << "Caught exception: " << yyexc.what() << '\n';
            error (yyexc);
            goto yyerrlab1;
          }
#endif // YY_EXCEPTIONS
      }
    YY_SYMBOL_PRINT ("Next token is", yyla);

    if (yyla.kind () == symbol_kind::S_YYerror)
    {
      // The scanner already issued an error message, process directly
      // to error recovery.  But do not keep the error token as
      // lookahead, it is too special and may lead us to an endless
      // loop in error recovery. */
      yyla.kind_ = symbol_kind::S_YYUNDEF;
      goto yyerrlab1;
    }

    /* If the proper action on seeing token YYLA.TYPE is to reduce or
       to detect an error, take that action.  */
    yyn += yyla.kind ();
    if (yyn < 0 || yylast_ < yyn || yycheck_[yyn] != yyla.kind ())
      {
        goto yydefault;
      }

    // Reduce or error.
    yyn = yytable_[yyn];
    if (yyn <= 0)
      {
        if (yy_table_value_is_error_ (yyn))
          goto yyerrlab;
        yyn = -yyn;
        goto yyreduce;
      }

    // Count tokens shifted since error; after three, turn off error status.
    if (yyerrstatus_)
      --yyerrstatus_;

    // Shift the lookahead token.
    yypush_ ("Shifting", state_type (yyn), YY_MOVE (yyla));
    goto yynewstate;


  /*-----------------------------------------------------------.
  | yydefault -- do the default action for the current state.  |
  `-----------------------------------------------------------*/
  yydefault:
    yyn = yydefact_[+yystack_[0].state];
    if (yyn == 0)
      goto yyerrlab;
    goto yyreduce;


  /*-----------------------------.
  | yyreduce -- do a reduction.  |
  `-----------------------------*/
  yyreduce:
    yylen = yyr2_[yyn];
    {
      stack_symbol_type yylhs;
      yylhs.state = yy_lr_goto_state_ (yystack_[yylen].state, yyr1_[yyn]);
      /* Variants are always initialized to an empty instance of the
         correct type. The default '$$ = $1' action is NOT applied
         when using variants.  */
      switch (yyr1_[yyn])
    {
      case symbol_kind::S_REAL: // REAL
        yylhs.value.emplace< double > ();
        break;

      case symbol_kind::S_INT: // INT
        yylhs.value.emplace< std::int64_t > ();
        break;

      case symbol_kind::S_optElements: // optElements
      case symbol_kind::S_elementList: // elementList
      case symbol_kind::S_stmts: // stmts
      case symbol_kind::S_stmtList: // stmtList
      case symbol_kind::S_memberDefs: // memberDefs
        yylhs.value.emplace< std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ();
        break;

      case symbol_kind::S_optFormals: // optFormals
      case symbol_kind::S_formalList: // formalList
        yylhs.value.emplace< std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ();
        break;

      case symbol_kind::S_optArguments: // optArguments
      case symbol_kind::S_argumentList: // argumentList
      case symbol_kind::S_vector: // vector
      case symbol_kind::S_vectorList: // vectorList
        yylhs.value.emplace< std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ();
        break;

      case symbol_kind::S_NAME: // NAME
      case symbol_kind::S_STRING: // STRING
      case symbol_kind::S_typeSpec: // typeSpec
      case symbol_kind::S_optDims: // optDims
      case symbol_kind::S_dimList: // dimList
      case symbol_kind::S_identifier: // identifier
        yylhs.value.emplace< std::string > ();
        break;

      case symbol_kind::S_expression: // expression
      case symbol_kind::S_arrowAssign: // arrowAssign
      case symbol_kind::S_tildeAssign: // tildeAssign
      case symbol_kind::S_equationAssign: // equationAssign
      case symbol_kind::S_workspaceAssign: // workspaceAssign
      case symbol_kind::S_referenceAssign: // referenceAssign
      case symbol_kind::S_additionAssign: // additionAssign
      case symbol_kind::S_subtractionAssign: // subtractionAssign
      case symbol_kind::S_multiplicationAssign: // multiplicationAssign
      case symbol_kind::S_divisionAssign: // divisionAssign
      case symbol_kind::S_variable: // variable
      case symbol_kind::S_functionDef: // functionDef
      case symbol_kind::S_procedureDef: // procedureDef
      case symbol_kind::S_statement: // statement
      case symbol_kind::S_stmt_or_expr: // stmt_or_expr
      case symbol_kind::S_declaration: // declaration
      case symbol_kind::S_memberDef: // memberDef
      case symbol_kind::S_classDef: // classDef
      case symbol_kind::S_ifStatement: // ifStatement
      case symbol_kind::S_cond: // cond
      case symbol_kind::S_forStatement: // forStatement
      case symbol_kind::S_forCond: // forCond
      case symbol_kind::S_whileStatement: // whileStatement
      case symbol_kind::S_nextStatement: // nextStatement
      case symbol_kind::S_breakStatement: // breakStatement
      case symbol_kind::S_returnStatement: // returnStatement
      case symbol_kind::S_constant: // constant
        yylhs.value.emplace< std::unique_ptr<RevLanguage::SyntaxElement> > ();
        break;

      case symbol_kind::S_formal: // formal
        yylhs.value.emplace< std::unique_ptr<RevLanguage::SyntaxFormal> > ();
        break;

      case symbol_kind::S_fxnCall: // fxnCall
      case symbol_kind::S_functionCall: // functionCall
        yylhs.value.emplace< std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ();
        break;

      case symbol_kind::S_argument: // argument
        yylhs.value.emplace< std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > ();
        break;

      default:
        break;
    }


      // Default location.
      {
        stack_type::slice range (yystack_, yylen);
        YYLLOC_DEFAULT (yylhs.location, range, yylen);
        yyerror_range[1].location = yylhs.location;
      }

      // Perform the reduction.
      YY_REDUCE_PRINT (yyn);
#if YY_EXCEPTIONS
      try
#endif // YY_EXCEPTIONS
        {
          switch (yyn)
            {
  case 2: // prog: END_OF_INPUT
#line 233 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison encountered end_of_input; ignored\n");
#endif
                    return 0;
                }
#line 1273 "./grammar.tab.cpp"
    break;

  case 3: // prog: '\n'
#line 240 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison encountered newline; ignored\n");
#endif
                    return 0;
                }
#line 1284 "./grammar.tab.cpp"
    break;

  case 4: // prog: stmt_or_expr '\n'
#line 247 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute statement or expression\n");
#endif
                    return parser.execute(std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), executionEnvironment);
                }
#line 1295 "./grammar.tab.cpp"
    break;

  case 5: // prog: stmt_or_expr ';'
#line 254 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute statement or expression\n");
#endif
                    return parser.execute(std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), executionEnvironment);
                }
#line 1306 "./grammar.tab.cpp"
    break;

  case 6: // prog: declaration '\n'
#line 261 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute declaration\n");
#endif
                    return parser.execute(std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), executionEnvironment);
                }
#line 1317 "./grammar.tab.cpp"
    break;

  case 7: // prog: declaration ';'
#line 268 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute declaration\n");
#endif
                    return parser.execute(std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), executionEnvironment);
                }
#line 1328 "./grammar.tab.cpp"
    break;

  case 8: // prog: '?' identifier '\n'
#line 275 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    return parser.help(yystack_[1].value.as < std::string > ());
                }
#line 1339 "./grammar.tab.cpp"
    break;

  case 9: // prog: '?' identifier ';'
#line 282 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    return parser.help(yystack_[1].value.as < std::string > ());
                }
#line 1350 "./grammar.tab.cpp"
    break;

  case 10: // prog: '?' identifier '.' identifier '\n'
#line 289 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    return parser.help(yystack_[3].value.as < std::string > (), yystack_[1].value.as < std::string > ());
                }
#line 1361 "./grammar.tab.cpp"
    break;

  case 11: // prog: '?' identifier '.' identifier ';'
#line 296 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    return parser.help(yystack_[3].value.as < std::string > (), yystack_[1].value.as < std::string > ());
                }
#line 1372 "./grammar.tab.cpp"
    break;

  case 12: // prog: '?' functionCall '\n'
#line 303 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for function call\n");
#endif
                    auto root = std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ());
                    return parser.help(root.get());
                }
#line 1384 "./grammar.tab.cpp"
    break;

  case 13: // prog: '?' functionCall ';'
#line 311 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for function call\n");
#endif
                    auto root = std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ());
                    return parser.help(root.get());
                }
#line 1396 "./grammar.tab.cpp"
    break;

  case 14: // prog: error '\n'
#line 319 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison error when reading line %d position %d to line %d position %d\n", yylhs.location.begin.line, yylhs.location.begin.column, yylhs.location.end.line, (yylhs.location.end.column - 1));
#endif
                    YYABORT;
                }
#line 1407 "./grammar.tab.cpp"
    break;

  case 15: // prog: error ';'
#line 326 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison error when reading line %d position %d to line %d position %d\n", yylhs.location.begin.line, yylhs.location.begin.column, yylhs.location.end.line, (yylhs.location.end.column - 1));
#endif
                    YYABORT;
                }
#line 1418 "./grammar.tab.cpp"
    break;

  case 16: // expression: constant
#line 334 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1424 "./grammar.tab.cpp"
    break;

  case 17: // expression: PIPE_PLACEHOLDER
#line 335 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxPipePlaceholder>(); }
#line 1430 "./grammar.tab.cpp"
    break;

  case 18: // expression: vector
#line 337 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxFunctionCall>("v", std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ())); }
#line 1436 "./grammar.tab.cpp"
    break;

  case 19: // expression: '(' expression ')'
#line 339 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1442 "./grammar.tab.cpp"
    break;

  case 20: // expression: '-' expression
#line 344 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxUnaryExpr>(SyntaxUnaryExpr::UMinus, std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1448 "./grammar.tab.cpp"
    break;

  case 21: // expression: '+' expression
#line 346 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxUnaryExpr>(SyntaxUnaryExpr::UPlus, std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1454 "./grammar.tab.cpp"
    break;

  case 22: // expression: '!' expression
#line 348 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxUnaryExpr>(SyntaxUnaryExpr::UNot, std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1460 "./grammar.tab.cpp"
    break;

  case 23: // expression: AND expression
#line 350 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxUnaryExpr>(SyntaxUnaryExpr::UAnd, std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1466 "./grammar.tab.cpp"
    break;

  case 24: // expression: DECREMENT variable
#line 353 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxDecrement>(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), false); }
#line 1472 "./grammar.tab.cpp"
    break;

  case 25: // expression: variable DECREMENT
#line 355 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxDecrement>(std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), true); }
#line 1478 "./grammar.tab.cpp"
    break;

  case 26: // expression: INCREMENT variable
#line 357 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxIncrement>(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), false); }
#line 1484 "./grammar.tab.cpp"
    break;

  case 27: // expression: variable INCREMENT
#line 359 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxIncrement>(std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), true); }
#line 1490 "./grammar.tab.cpp"
    break;

  case 28: // expression: expression ':' expression
#line 362 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Range, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1496 "./grammar.tab.cpp"
    break;

  case 29: // expression: expression '+' expression
#line 365 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Add, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1502 "./grammar.tab.cpp"
    break;

  case 30: // expression: expression '-' expression
#line 367 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Sub, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1508 "./grammar.tab.cpp"
    break;

  case 31: // expression: expression '*' expression
#line 369 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Mul, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1514 "./grammar.tab.cpp"
    break;

  case 32: // expression: expression '/' expression
#line 371 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Div, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1520 "./grammar.tab.cpp"
    break;

  case 33: // expression: expression '^' expression
#line 373 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Exp, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1526 "./grammar.tab.cpp"
    break;

  case 34: // expression: expression '%' expression
#line 375 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Mod, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1532 "./grammar.tab.cpp"
    break;

  case 35: // expression: expression LT expression
#line 378 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Lt, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1538 "./grammar.tab.cpp"
    break;

  case 36: // expression: expression LE expression
#line 380 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Le, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1544 "./grammar.tab.cpp"
    break;

  case 37: // expression: expression EQ expression
#line 382 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Eq, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1550 "./grammar.tab.cpp"
    break;

  case 38: // expression: expression NE expression
#line 384 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Ne, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1556 "./grammar.tab.cpp"
    break;

  case 39: // expression: expression GE expression
#line 386 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Ge, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1562 "./grammar.tab.cpp"
    break;

  case 40: // expression: expression GT expression
#line 388 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Gt, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1568 "./grammar.tab.cpp"
    break;

  case 41: // expression: expression AND expression
#line 391 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::And, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1574 "./grammar.tab.cpp"
    break;

  case 42: // expression: expression OR expression
#line 393 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Or, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1580 "./grammar.tab.cpp"
    break;

  case 43: // expression: expression AND2 expression
#line 395 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::And2, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1586 "./grammar.tab.cpp"
    break;

  case 44: // expression: expression OR2 expression
#line 397 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxBinaryExpr>(SyntaxBinaryExpr::Or2, std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1592 "./grammar.tab.cpp"
    break;

  case 45: // expression: expression PIPE expression
#line 399 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = xxpipe(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1598 "./grammar.tab.cpp"
    break;

  case 46: // expression: arrowAssign
#line 401 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1604 "./grammar.tab.cpp"
    break;

  case 47: // expression: equationAssign
#line 402 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1610 "./grammar.tab.cpp"
    break;

  case 48: // expression: tildeAssign
#line 403 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1616 "./grammar.tab.cpp"
    break;

  case 49: // expression: workspaceAssign
#line 404 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1622 "./grammar.tab.cpp"
    break;

  case 50: // expression: referenceAssign
#line 405 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1628 "./grammar.tab.cpp"
    break;

  case 51: // expression: additionAssign
#line 407 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1634 "./grammar.tab.cpp"
    break;

  case 52: // expression: subtractionAssign
#line 408 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1640 "./grammar.tab.cpp"
    break;

  case 53: // expression: multiplicationAssign
#line 409 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1646 "./grammar.tab.cpp"
    break;

  case 54: // expression: divisionAssign
#line 410 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1652 "./grammar.tab.cpp"
    break;

  case 55: // expression: functionCall
#line 412 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ()); }
#line 1658 "./grammar.tab.cpp"
    break;

  case 56: // expression: variable
#line 414 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 1664 "./grammar.tab.cpp"
    break;

  case 57: // arrowAssign: expression ARROW_ASSIGN expression
#line 419 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting arrow assignment (ARROW_ASSIGN) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstantAssignment>(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1675 "./grammar.tab.cpp"
    break;

  case 58: // tildeAssign: expression TILDE_ASSIGN expression
#line 428 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting tilde assignment (TILDE_ASSIGN) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxStochasticAssignment>(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1686 "./grammar.tab.cpp"
    break;

  case 59: // equationAssign: expression EQUATION_ASSIGN expression
#line 437 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting equation assignment (EQUATION_ASSIGN) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxDeterministicAssignment>(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1697 "./grammar.tab.cpp"
    break;

  case 60: // workspaceAssign: expression EQUAL expression
#line 446 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting workspace assignment (WORKSPACE_ASSIGN) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxWorkspaceVariableAssignment>(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1708 "./grammar.tab.cpp"
    break;

  case 61: // referenceAssign: expression REFERENCE_ASSIGN expression
#line 455 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting reference assignment (REFERENCE_ASSIGN) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxReferenceAssignment>(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1719 "./grammar.tab.cpp"
    break;

  case 62: // additionAssign: expression ADDITION_ASSIGN expression
#line 464 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting addition assignment (ADDITION_ASSIGN) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxAdditionAssignment>(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1730 "./grammar.tab.cpp"
    break;

  case 63: // subtractionAssign: expression SUBTRACTION_ASSIGN expression
#line 473 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting subtraction assignment (SUBTRACTION_ASSIGN) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxSubtractionAssignment>(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1741 "./grammar.tab.cpp"
    break;

  case 64: // multiplicationAssign: expression MULTIPLICATION_ASSIGN expression
#line 482 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting multiplication assignment (MULTIPLICATION_ASSIGN) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxMultiplicationAssignment>(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1752 "./grammar.tab.cpp"
    break;

  case 65: // divisionAssign: expression DIVISION_ASSIGN expression
#line 491 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting division assignment (DIVISION_ASSIGN) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxDivisionAssignment>(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1763 "./grammar.tab.cpp"
    break;

  case 66: // variable: identifier optElements
#line 500 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (NAMED_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable = std::make_unique<SyntaxVariable>(yystack_[1].value.as < std::string > ());
                    for (auto& index : yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ())
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(variable);
                }
#line 1777 "./grammar.tab.cpp"
    break;

  case 67: // variable: fxnCall elementList
#line 510 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (FUNCTION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable = std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ());
                    for (auto& index : yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ())
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(variable);
                }
#line 1791 "./grammar.tab.cpp"
    break;

  case 68: // variable: '(' expression ')' elementList
#line 520 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (EXPRESSION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable = std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ());
                    for (auto& index : yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ())
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(variable);
                }
#line 1805 "./grammar.tab.cpp"
    break;

  case 69: // variable: variable '.' fxnCall elementList
#line 530 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting member variable (FUNCTION_VAR) in syntax tree\n");
#endif
                    yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ()->setBaseVariable(std::move(yystack_[3].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                    std::unique_ptr<SyntaxElement> variable = std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ());
                    for (auto& index : yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ())
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(variable);
                }
#line 1820 "./grammar.tab.cpp"
    break;

  case 70: // variable: PIPE_PLACEHOLDER
#line 541 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxPipePlaceholder>(); }
#line 1826 "./grammar.tab.cpp"
    break;

  case 71: // optElements: %empty
#line 544 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::list<std::unique_ptr<SyntaxElement>>(); }
#line 1832 "./grammar.tab.cpp"
    break;

  case 72: // optElements: elementList
#line 545 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 1838 "./grammar.tab.cpp"
    break;

  case 73: // elementList: '[' expression ']'
#line 548 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 1844 "./grammar.tab.cpp"
    break;

  case 74: // elementList: '[' ']'
#line 549 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::list<std::unique_ptr<SyntaxElement>>(); }
#line 1850 "./grammar.tab.cpp"
    break;

  case 75: // elementList: elementList '[' expression ']'
#line 550 "./grammar.y"
                                                { yystack_[3].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[3].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 1856 "./grammar.tab.cpp"
    break;

  case 76: // elementList: elementList '[' ']'
#line 551 "./grammar.y"
                                                { yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(nullptr); yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 1862 "./grammar.tab.cpp"
    break;

  case 77: // fxnCall: identifier '(' optArguments ')'
#line 555 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > () = std::make_unique<SyntaxFunctionCall>(yystack_[3].value.as < std::string > (), std::move(yystack_[1].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ())); }
#line 1868 "./grammar.tab.cpp"
    break;

  case 78: // functionCall: fxnCall
#line 559 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting function call in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ());
                }
#line 1879 "./grammar.tab.cpp"
    break;

  case 79: // functionCall: variable '.' fxnCall
#line 566 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting member call in syntax tree\n");
#endif
                    yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ()->setBaseVariable(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ());
                }
#line 1891 "./grammar.tab.cpp"
    break;

  case 80: // functionCall: functionCall '.' fxnCall
#line 574 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting member call in syntax tree\n");
#endif
                    yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ()->setBaseVariable(std::move(yystack_[2].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ()));
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ());
                }
#line 1903 "./grammar.tab.cpp"
    break;

  case 81: // optArguments: %empty
#line 584 "./grammar.y"
                                            { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > () = std::list<std::unique_ptr<SyntaxLabeledExpr>>(); }
#line 1909 "./grammar.tab.cpp"
    break;

  case 82: // optArguments: argumentList
#line 585 "./grammar.y"
                                            { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > () = std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ()); }
#line 1915 "./grammar.tab.cpp"
    break;

  case 83: // argumentList: argument
#line 588 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > ())); }
#line 1921 "./grammar.tab.cpp"
    break;

  case 84: // argumentList: argumentList ',' argument
#line 589 "./grammar.y"
                                                { yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > ())); yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > () = std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ()); }
#line 1927 "./grammar.tab.cpp"
    break;

  case 85: // argument: expression
#line 593 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting unlabeled argument in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > () = std::make_unique<SyntaxLabeledExpr>("", std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1938 "./grammar.tab.cpp"
    break;

  case 86: // argument: identifier EQUAL expression
#line 600 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting labeled argument in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > () = std::make_unique<SyntaxLabeledExpr>(yystack_[2].value.as < std::string > (), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 1949 "./grammar.tab.cpp"
    break;

  case 87: // functionDef: FUNCTION identifier '(' optFormals ')' stmts
#line 609 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting function definition in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxFunctionDef>("", yystack_[4].value.as < std::string > (), std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ()), std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()));
                }
#line 1960 "./grammar.tab.cpp"
    break;

  case 88: // functionDef: FUNCTION identifier optDims identifier '(' optFormals ')' stmts
#line 617 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting typed function definition in syntax tree\n");
#endif
                    yystack_[6].value.as < std::string > ().append(yystack_[5].value.as < std::string > ());
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxFunctionDef>(yystack_[6].value.as < std::string > (), yystack_[4].value.as < std::string > (), std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ()), std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()));
                }
#line 1972 "./grammar.tab.cpp"
    break;

  case 89: // procedureDef: PROCEDURE identifier '(' optFormals ')' stmts
#line 627 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting procedure definition in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxFunctionDef>("", yystack_[4].value.as < std::string > (), std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ()), std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()), true);
                }
#line 1983 "./grammar.tab.cpp"
    break;

  case 90: // procedureDef: PROCEDURE identifier optDims identifier '(' optFormals ')' stmts
#line 635 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting typed procedure definition in syntax tree\n");
#endif
                    yystack_[6].value.as < std::string > ().append(yystack_[5].value.as < std::string > ());
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxFunctionDef>(yystack_[6].value.as < std::string > (), yystack_[4].value.as < std::string > (), std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ()), std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()), true);
                }
#line 1995 "./grammar.tab.cpp"
    break;

  case 91: // optFormals: %empty
#line 644 "./grammar.y"
                                        { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > () = std::list<std::unique_ptr<SyntaxFormal>>(); }
#line 2001 "./grammar.tab.cpp"
    break;

  case 92: // optFormals: formalList
#line 645 "./grammar.y"
                                        { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > () = std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ()); }
#line 2007 "./grammar.tab.cpp"
    break;

  case 93: // formalList: formal
#line 648 "./grammar.y"
                                        { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFormal> > ())); }
#line 2013 "./grammar.tab.cpp"
    break;

  case 94: // formalList: formalList ',' formal
#line 649 "./grammar.y"
                                        { yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFormal> > ())); yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > () = std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ()); }
#line 2019 "./grammar.tab.cpp"
    break;

  case 95: // formal: identifier
#line 653 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting labeled formal argument without default in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxFormal> > () = std::make_unique<SyntaxFormal>(yystack_[0].value.as < std::string > (), nullptr );
                }
#line 2030 "./grammar.tab.cpp"
    break;

  case 96: // formal: identifier EQUAL expression
#line 660 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting labeled formal argument with default in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxFormal> > () = std::make_unique<SyntaxFormal>(yystack_[2].value.as < std::string > (), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 2041 "./grammar.tab.cpp"
    break;

  case 97: // formal: typeSpec identifier
#line 667 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting typed labeled formal argument without default in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxFormal> > () = std::make_unique<SyntaxFormal>(yystack_[1].value.as < std::string > (), yystack_[0].value.as < std::string > (), nullptr);
                }
#line 2052 "./grammar.tab.cpp"
    break;

  case 98: // formal: typeSpec identifier EQUAL expression
#line 674 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting typed labeled formal argument with default in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxFormal> > () = std::make_unique<SyntaxFormal>(yystack_[3].value.as < std::string > (), yystack_[2].value.as < std::string > (), std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()));
                }
#line 2063 "./grammar.tab.cpp"
    break;

  case 99: // typeSpec: identifier optDims
#line 682 "./grammar.y"
                                                        { yystack_[1].value.as < std::string > ().append(yystack_[0].value.as < std::string > ()); yylhs.value.as < std::string > () = std::move(yystack_[1].value.as < std::string > ()); }
#line 2069 "./grammar.tab.cpp"
    break;

  case 100: // typeSpec: MOD_CONST identifier optDims
#line 683 "./grammar.y"
                                                        { yystack_[1].value.as < std::string > ().append(yystack_[0].value.as < std::string > ()); yystack_[1].value.as < std::string > ().insert(0, "const "); yylhs.value.as < std::string > () = std::move(yystack_[1].value.as < std::string > ()); }
#line 2075 "./grammar.tab.cpp"
    break;

  case 101: // typeSpec: MOD_DYNAMIC identifier optDims
#line 684 "./grammar.y"
                                                        { yystack_[1].value.as < std::string > ().append(yystack_[0].value.as < std::string > ()); yystack_[1].value.as < std::string > ().insert(0, "dynamic "); yylhs.value.as < std::string > () = std::move(yystack_[1].value.as < std::string > ()); }
#line 2081 "./grammar.tab.cpp"
    break;

  case 102: // typeSpec: MOD_STOCHASTIC identifier optDims
#line 685 "./grammar.y"
                                                        { yystack_[1].value.as < std::string > ().append(yystack_[0].value.as < std::string > ()); yystack_[1].value.as < std::string > ().insert(0, "stochastic "); yylhs.value.as < std::string > () = std::move(yystack_[1].value.as < std::string > ()); }
#line 2087 "./grammar.tab.cpp"
    break;

  case 103: // typeSpec: MOD_DETERMINISTIC identifier optDims
#line 686 "./grammar.y"
                                                        { yystack_[1].value.as < std::string > ().append(yystack_[0].value.as < std::string > ()); yystack_[1].value.as < std::string > ().insert(0, "deterministic "); yylhs.value.as < std::string > () = std::move(yystack_[1].value.as < std::string > ()); }
#line 2093 "./grammar.tab.cpp"
    break;

  case 104: // optDims: %empty
#line 689 "./grammar.y"
                                            { yylhs.value.as < std::string > () = std::string(""); }
#line 2099 "./grammar.tab.cpp"
    break;

  case 105: // optDims: dimList
#line 690 "./grammar.y"
                                            { yylhs.value.as < std::string > () = std::move(yystack_[0].value.as < std::string > ()); }
#line 2105 "./grammar.tab.cpp"
    break;

  case 106: // dimList: '[' ']'
#line 693 "./grammar.y"
                                            { yylhs.value.as < std::string > () = std::string("[]"); }
#line 2111 "./grammar.tab.cpp"
    break;

  case 107: // dimList: dimList '[' ']'
#line 694 "./grammar.y"
                                            { yystack_[2].value.as < std::string > ().append("[]"); yylhs.value.as < std::string > () = std::move(yystack_[2].value.as < std::string > ()); }
#line 2117 "./grammar.tab.cpp"
    break;

  case 108: // stmts: '{' stmtList '}'
#line 697 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[1].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 2123 "./grammar.tab.cpp"
    break;

  case 109: // stmts: stmt_or_expr
#line 699 "./grammar.y"
                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 2129 "./grammar.tab.cpp"
    break;

  case 110: // stmtList: %empty
#line 702 "./grammar.y"
                                            { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::list<std::unique_ptr<SyntaxElement>>(); }
#line 2135 "./grammar.tab.cpp"
    break;

  case 111: // stmtList: stmt_or_expr
#line 703 "./grammar.y"
                                            { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 2141 "./grammar.tab.cpp"
    break;

  case 112: // stmtList: stmtList ';' stmt_or_expr
#line 704 "./grammar.y"
                                            { yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 2147 "./grammar.tab.cpp"
    break;

  case 113: // stmtList: stmtList ';'
#line 705 "./grammar.y"
                                            { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[1].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 2153 "./grammar.tab.cpp"
    break;

  case 114: // stmtList: stmtList '\n' stmt_or_expr
#line 706 "./grammar.y"
                                            { yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 2159 "./grammar.tab.cpp"
    break;

  case 115: // stmtList: stmtList '\n'
#line 707 "./grammar.y"
                                            { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[1].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 2165 "./grammar.tab.cpp"
    break;

  case 116: // statement: ifStatement
#line 710 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2171 "./grammar.tab.cpp"
    break;

  case 117: // statement: forStatement
#line 711 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2177 "./grammar.tab.cpp"
    break;

  case 118: // statement: whileStatement
#line 712 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2183 "./grammar.tab.cpp"
    break;

  case 119: // statement: nextStatement
#line 713 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2189 "./grammar.tab.cpp"
    break;

  case 120: // statement: breakStatement
#line 714 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2195 "./grammar.tab.cpp"
    break;

  case 121: // statement: returnStatement
#line 715 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2201 "./grammar.tab.cpp"
    break;

  case 122: // stmt_or_expr: statement
#line 718 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2207 "./grammar.tab.cpp"
    break;

  case 123: // stmt_or_expr: expression
#line 719 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2213 "./grammar.tab.cpp"
    break;

  case 124: // declaration: classDef
#line 722 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2219 "./grammar.tab.cpp"
    break;

  case 125: // declaration: functionDef
#line 723 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2225 "./grammar.tab.cpp"
    break;

  case 126: // declaration: procedureDef
#line 724 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2231 "./grammar.tab.cpp"
    break;

  case 127: // declaration: identifier optElements identifier
#line 726 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable declaration in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxVariableDecl>(yystack_[2].value.as < std::string > (), std::move(yystack_[1].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()), yystack_[0].value.as < std::string > ());
                }
#line 2242 "./grammar.tab.cpp"
    break;

  case 128: // memberDefs: %empty
#line 734 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::list<std::unique_ptr<SyntaxElement>>(); }
#line 2248 "./grammar.tab.cpp"
    break;

  case 129: // memberDefs: memberDef
#line 735 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 2254 "./grammar.tab.cpp"
    break;

  case 130: // memberDefs: memberDefs ';' memberDef
#line 736 "./grammar.y"
                                                { yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 2260 "./grammar.tab.cpp"
    break;

  case 131: // memberDefs: memberDefs ';'
#line 737 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[1].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 2266 "./grammar.tab.cpp"
    break;

  case 132: // memberDefs: memberDefs '\n' memberDef
#line 738 "./grammar.y"
                                                { yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ().push_back(std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 2272 "./grammar.tab.cpp"
    break;

  case 133: // memberDefs: memberDefs '\n'
#line 739 "./grammar.y"
                                                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > () = std::move(yystack_[1].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()); }
#line 2278 "./grammar.tab.cpp"
    break;

  case 134: // memberDef: formal
#line 742 "./grammar.y"
                                    { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFormal> > ()); }
#line 2284 "./grammar.tab.cpp"
    break;

  case 135: // memberDef: PROTECTED formal
#line 743 "./grammar.y"
                                    { yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFormal> > ()->setIsProtected(); yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxFormal> > ()); }
#line 2290 "./grammar.tab.cpp"
    break;

  case 136: // memberDef: functionDef
#line 744 "./grammar.y"
                                    { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2296 "./grammar.tab.cpp"
    break;

  case 137: // memberDef: procedureDef
#line 745 "./grammar.y"
                                    { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2302 "./grammar.tab.cpp"
    break;

  case 138: // classDef: CLASS identifier ':' identifier '{' memberDefs '}'
#line 749 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting class definition (CLASS_DEF) in syntax tree\n");
#endif
                    yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxClassDef>(yystack_[5].value.as < std::string > (), yystack_[3].value.as < std::string > (), std::move(yystack_[1].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()));
                }
#line 2313 "./grammar.tab.cpp"
    break;

  case 139: // ifStatement: IF cond stmts
#line 757 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxStatement>(SyntaxStatement::If, std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ())); }
#line 2319 "./grammar.tab.cpp"
    break;

  case 140: // ifStatement: IF cond stmts ELSE stmts
#line 758 "./grammar.y"
                                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxStatement>(SyntaxStatement::IfElse, std::move(yystack_[3].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ()), std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ())); }
#line 2325 "./grammar.tab.cpp"
    break;

  case 141: // cond: '(' expression ')'
#line 760 "./grammar.y"
                                  { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()); }
#line 2331 "./grammar.tab.cpp"
    break;

  case 142: // forStatement: FOR forCond stmts
#line 763 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxStatement>(SyntaxStatement::For, std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ())); }
#line 2337 "./grammar.tab.cpp"
    break;

  case 143: // forCond: '(' identifier IN expression ')'
#line 766 "./grammar.y"
                                                    { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxForLoop>(yystack_[3].value.as < std::string > (), std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 2343 "./grammar.tab.cpp"
    break;

  case 144: // whileStatement: WHILE cond stmts
#line 769 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxStatement>(SyntaxStatement::While, std::move(yystack_[1].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()), std::move(yystack_[0].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ())); }
#line 2349 "./grammar.tab.cpp"
    break;

  case 145: // nextStatement: NEXT
#line 772 "./grammar.y"
                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxStatement>(SyntaxStatement::Next); }
#line 2355 "./grammar.tab.cpp"
    break;

  case 146: // breakStatement: BREAK
#line 775 "./grammar.y"
                            { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxStatement>(SyntaxStatement::Break); }
#line 2361 "./grammar.tab.cpp"
    break;

  case 147: // returnStatement: RETURN
#line 778 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxStatement>(SyntaxStatement::Return); }
#line 2367 "./grammar.tab.cpp"
    break;

  case 148: // returnStatement: RETURN expression
#line 779 "./grammar.y"
                                        { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxStatement>(SyntaxStatement::Return, std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ())); }
#line 2373 "./grammar.tab.cpp"
    break;

  case 149: // identifier: NAME
#line 782 "./grammar.y"
                        { yylhs.value.as < std::string > () = std::move(yystack_[0].value.as < std::string > ()); }
#line 2379 "./grammar.tab.cpp"
    break;

  case 150: // vector: '[' vectorList ']'
#line 786 "./grammar.y"
                                        { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > () = std::move(yystack_[1].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ()); }
#line 2385 "./grammar.tab.cpp"
    break;

  case 151: // vectorList: vectorList ',' expression
#line 789 "./grammar.y"
                                            { yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ().push_back(std::make_unique<SyntaxLabeledExpr>("", std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()))); yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > () = std::move(yystack_[2].value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ()); }
#line 2391 "./grammar.tab.cpp"
    break;

  case 152: // vectorList: expression
#line 791 "./grammar.y"
                { yylhs.value.as < std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ().push_back(std::make_unique<SyntaxLabeledExpr>("", std::move(yystack_[0].value.as < std::unique_ptr<RevLanguage::SyntaxElement> > ()))); }
#line 2397 "./grammar.tab.cpp"
    break;

  case 153: // constant: FALSE
#line 795 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<RlBoolean>(false) ); }
#line 2403 "./grammar.tab.cpp"
    break;

  case 154: // constant: TRUE
#line 797 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<RlBoolean>(true) ); }
#line 2409 "./grammar.tab.cpp"
    break;

  case 155: // constant: RBNULL
#line 799 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( nullptr ); }
#line 2415 "./grammar.tab.cpp"
    break;

  case 156: // constant: RBTAB
#line 801 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<RlString>("\t") ); }
#line 2421 "./grammar.tab.cpp"
    break;

  case 157: // constant: RBINF
#line 803 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<RealPos>( RbConstants::Double::inf ) ); }
#line 2427 "./grammar.tab.cpp"
    break;

  case 158: // constant: INT
#line 805 "./grammar.y"
                {
                    if ( yystack_[0].value.as < std::int64_t > () < 0 ) {
                        yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<Integer>(yystack_[0].value.as < std::int64_t > ()) );
                    }
                    else {
                        yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<Natural>(yystack_[0].value.as < std::int64_t > ()) );
                    }
                }
#line 2440 "./grammar.tab.cpp"
    break;

  case 159: // constant: STRING
#line 814 "./grammar.y"
                { yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<RlString>(yystack_[0].value.as < std::string > ()) ); }
#line 2446 "./grammar.tab.cpp"
    break;

  case 160: // constant: REAL
#line 816 "./grammar.y"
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
                    
                    if (yystack_[0].value.as < double > () >= 0.0 && yystack_[0].value.as < double > () <= 1.0) {
                        #ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting RealPos constant in syntax tree \n");
                        #endif
                        yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<Probability>(yystack_[0].value.as < double > ()) );
                    }
                    else if (yystack_[0].value.as < double > () >= 0.0) {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting RealPos constant in syntax tree \n");
#endif
                        yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<RealPos>(yystack_[0].value.as < double > ()) );
                    }
                    else {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting Real constant in syntax tree \n");
#endif
                        yylhs.value.as < std::unique_ptr<RevLanguage::SyntaxElement> > () = std::make_unique<SyntaxConstant>( std::make_unique<Real>(yystack_[0].value.as < double > ()) );
                    }
                }
#line 2509 "./grammar.tab.cpp"
    break;


#line 2513 "./grammar.tab.cpp"

            default:
              break;
            }
        }
#if YY_EXCEPTIONS
      catch (const syntax_error& yyexc)
        {
          YYCDEBUG << "Caught exception: " << yyexc.what() << '\n';
          error (yyexc);
          YYERROR;
        }
#endif // YY_EXCEPTIONS
      YY_SYMBOL_PRINT ("-> $$ =", yylhs);
      yypop_ (yylen);
      yylen = 0;

      // Shift the result of the reduction.
      yypush_ (YY_NULLPTR, YY_MOVE (yylhs));
    }
    goto yynewstate;


  /*--------------------------------------.
  | yyerrlab -- here on detecting error.  |
  `--------------------------------------*/
  yyerrlab:
    // If not already recovering from an error, report this error.
    if (!yyerrstatus_)
      {
        ++yynerrs_;
        std::string msg = YY_("syntax error");
        error (yyla.location, YY_MOVE (msg));
      }


    yyerror_range[1].location = yyla.location;
    if (yyerrstatus_ == 3)
      {
        /* If just tried and failed to reuse lookahead token after an
           error, discard it.  */

        // Return failure if at end of input.
        if (yyla.kind () == symbol_kind::S_YYEOF)
          YYABORT;
        else if (!yyla.empty ())
          {
            yy_destroy_ ("Error: discarding", yyla);
            yyla.clear ();
          }
      }

    // Else will try to reuse lookahead token after shifting the error token.
    goto yyerrlab1;


  /*---------------------------------------------------.
  | yyerrorlab -- error raised explicitly by YYERROR.  |
  `---------------------------------------------------*/
  yyerrorlab:
    /* Pacify compilers when the user code never invokes YYERROR and
       the label yyerrorlab therefore never appears in user code.  */
    if (false)
      YYERROR;

    /* Do not reclaim the symbols of the rule whose action triggered
       this YYERROR.  */
    yypop_ (yylen);
    yylen = 0;
    YY_STACK_PRINT ();
    goto yyerrlab1;


  /*-------------------------------------------------------------.
  | yyerrlab1 -- common code for both syntax error and YYERROR.  |
  `-------------------------------------------------------------*/
  yyerrlab1:
    yyerrstatus_ = 3;   // Each real token shifted decrements this.
    // Pop stack until we find a state that shifts the error token.
    for (;;)
      {
        yyn = yypact_[+yystack_[0].state];
        if (!yy_pact_value_is_default_ (yyn))
          {
            yyn += symbol_kind::S_YYerror;
            if (0 <= yyn && yyn <= yylast_
                && yycheck_[yyn] == symbol_kind::S_YYerror)
              {
                yyn = yytable_[yyn];
                if (0 < yyn)
                  break;
              }
          }

        // Pop the current state because it cannot handle the error token.
        if (yystack_.size () == 1)
          YYABORT;

        yyerror_range[1].location = yystack_[0].location;
        yy_destroy_ ("Error: popping", yystack_[0]);
        yypop_ ();
        YY_STACK_PRINT ();
      }
    {
      stack_symbol_type error_token;

      yyerror_range[2].location = yyla.location;
      YYLLOC_DEFAULT (error_token.location, yyerror_range, 2);

      // Shift the error token.
      error_token.state = state_type (yyn);
      yypush_ ("Shifting", YY_MOVE (error_token));
    }
    goto yynewstate;


  /*-------------------------------------.
  | yyacceptlab -- YYACCEPT comes here.  |
  `-------------------------------------*/
  yyacceptlab:
    yyresult = 0;
    goto yyreturn;


  /*-----------------------------------.
  | yyabortlab -- YYABORT comes here.  |
  `-----------------------------------*/
  yyabortlab:
    yyresult = 1;
    goto yyreturn;


  /*-----------------------------------------------------.
  | yyreturn -- parsing is finished, return the result.  |
  `-----------------------------------------------------*/
  yyreturn:
    if (!yyla.empty ())
      yy_destroy_ ("Cleanup: discarding lookahead", yyla);

    /* Do not reclaim the symbols of the rule whose action triggered
       this YYABORT or YYACCEPT.  */
    yypop_ (yylen);
    YY_STACK_PRINT ();
    while (1 < yystack_.size ())
      {
        yy_destroy_ ("Cleanup: popping", yystack_[0]);
        yypop_ ();
      }

    return yyresult;
  }
#if YY_EXCEPTIONS
    catch (...)
      {
        YYCDEBUG << "Exception caught: cleaning lookahead and stack\n";
        // Do not try to display the values of the reclaimed symbols,
        // as their printers might throw an exception.
        if (!yyla.empty ())
          yy_destroy_ (YY_NULLPTR, yyla);

        while (1 < yystack_.size ())
          {
            yy_destroy_ (YY_NULLPTR, yystack_[0]);
            yypop_ ();
          }
        throw;
      }
#endif // YY_EXCEPTIONS
  }

  void
  GrammarParser::error (const syntax_error& yyexc)
  {
    error (yyexc.location, yyexc.what ());
  }

#if YYDEBUG || 0
  const char *
  GrammarParser::symbol_name (symbol_kind_type yysymbol)
  {
    return yytname_[yysymbol];
  }
#endif // #if YYDEBUG || 0









  const short GrammarParser::yypact_ninf_ = -223;

  const signed char GrammarParser::yytable_ninf_ = -105;

  const short
  GrammarParser::yypact_[] =
  {
     364,   -54,  -223,  -223,  -223,  -223,  -223,  -223,  -223,  -223,
    -223,    12,    12,    12,   -60,   -46,   -46,  -223,  -223,   517,
       2,     2,   517,   -19,  -223,     2,   517,   517,   517,   517,
    -223,   517,    26,   754,  -223,  -223,  -223,  -223,  -223,  -223,
    -223,  -223,  -223,   -16,   -36,   -14,  -223,  -223,  -223,   -40,
      41,  -223,  -223,  -223,  -223,  -223,  -223,  -223,     3,  -223,
    -223,  -223,  -223,    47,    53,    -3,    12,   292,   517,   292,
     292,   754,     3,  -223,   517,    -2,   -36,    -2,  -223,     7,
      18,    28,    14,    14,   598,   754,    51,   982,  -223,   517,
     517,   517,   517,   517,   517,   517,   517,   517,   517,   517,
     517,   517,   517,   517,   517,   517,   517,   517,   517,   517,
     517,   517,   517,   517,   517,   517,  -223,  -223,    12,   385,
      13,    12,  -223,  -223,  -223,  -223,   517,    12,    13,    50,
      -7,    12,    16,    50,    12,    12,    84,   463,  -223,  -223,
     637,    93,  -223,  -223,   676,    12,  -223,  -223,    12,  -223,
    -223,   -36,  -223,   517,   754,   786,   818,   850,   881,   911,
     937,   209,   962,   982,   278,   982,   278,  1002,  1002,  1002,
    1002,  1002,  1002,    39,   -23,   -23,     4,     4,    14,    14,
      14,   -36,    49,  -223,   503,   439,  -223,   754,    35,    44,
    -223,   -34,  -223,    12,    12,    12,    12,    52,    59,  -223,
      12,     5,  -223,    77,    65,    55,    78,    73,   517,   -45,
    -223,  -223,   292,   -36,   -36,    71,    13,   754,    13,  -223,
    -223,   557,  -223,   517,   517,    82,    82,    82,    82,   292,
      50,   111,   517,  -223,    50,  -223,   292,    50,    34,   715,
     463,   463,  -223,  -223,  -223,  -223,  -223,  -223,   754,  -223,
    -223,  -223,  -223,  -223,  -223,   517,   754,   110,  -223,   112,
      50,  -223,  -223,  -223,    10,  -223,  -223,  -223,  -223,   754,
     292,   292,  -223,    34,    34,  -223,  -223,  -223,  -223,  -223
  };

  const unsigned char
  GrammarParser::yydefact_[] =
  {
       0,     0,   160,   158,   149,   159,   155,   156,   153,   154,
     157,     0,     0,     0,     0,     0,     0,   145,   146,   147,
       0,     0,     0,    17,     2,     0,     0,     0,     0,     0,
       3,     0,     0,   123,    46,    48,    47,    49,    50,    51,
      52,    53,    54,    56,    78,    55,   125,   126,   122,     0,
       0,   124,   116,   117,   118,   119,   120,   121,    71,    18,
      16,    14,    15,   104,   104,     0,     0,     0,     0,     0,
       0,   148,    71,    70,     0,    24,     0,    26,    23,     0,
       0,     0,    21,    20,     0,   152,     0,    22,     1,     0,
       0,     0,     0,     0,     0,     0,     0,     0,     0,     0,
       0,     0,     0,     0,     0,     0,     0,     0,     0,     0,
       0,     0,     0,     0,     0,     0,    25,    27,     0,     0,
      67,     0,     4,     5,     6,     7,    81,    66,    72,    91,
       0,     0,   105,    91,     0,     0,     0,   110,   142,   109,
       0,   139,   144,    66,     0,     0,    12,    13,     0,     8,
       9,    19,   150,     0,    57,    58,    59,    61,    62,    63,
      64,    65,    60,    41,    42,    43,    44,    40,    39,    35,
      36,    37,    38,    45,    29,    30,    31,    32,    28,    34,
      33,    79,     0,    74,     0,     0,    80,    85,     0,    82,
      83,    71,   127,     0,     0,     0,     0,     0,    92,    93,
       0,    95,   106,     0,     0,     0,     0,     0,     0,     0,
     111,   141,     0,     0,     0,     0,    68,   151,    69,    73,
      76,     0,    77,     0,     0,   104,   104,   104,   104,     0,
       0,    97,     0,    99,    91,   107,     0,    91,   128,     0,
     115,   113,   108,   140,    10,    11,    75,    84,    86,   100,
     101,   102,   103,    87,    94,     0,    96,     0,    89,     0,
       0,   136,   137,   134,     0,   129,   143,   114,   112,    98,
       0,     0,   135,   133,   131,   138,    88,    90,   132,   130
  };

  const short
  GrammarParser::yypgoto_[] =
  {
    -223,  -223,    62,  -223,  -223,  -223,  -223,  -223,  -223,  -223,
    -223,  -223,    87,   125,   -35,   -17,   159,  -223,  -223,   -33,
     187,   189,  -131,  -223,  -222,  -223,   -15,  -223,   -27,  -223,
    -223,     1,  -223,  -223,  -132,  -223,  -223,   175,  -223,  -223,
    -223,  -223,  -223,  -223,     0,  -223,  -223,  -223
  };

  const short
  GrammarParser::yydefgoto_[] =
  {
       0,    32,    33,    34,    35,    36,    37,    38,    39,    40,
      41,    42,    43,   143,   128,    44,    45,   188,   189,   190,
     261,   262,   197,   198,   199,   200,   131,   132,   138,   209,
      48,   139,    50,   264,   265,    51,    52,    69,    53,    67,
      54,    55,    56,    57,    72,    59,    86,    60
  };

  const short
  GrammarParser::yytable_[] =
  {
      58,    49,   205,    76,    76,   224,    66,     4,   254,   120,
    -104,    63,    64,    65,    61,    62,   263,     4,   -70,   -70,
      68,   116,   117,   240,   241,    81,    88,   108,   122,   123,
     242,   119,   126,   119,   111,   112,   113,   114,   272,     4,
     115,   120,   141,   142,   232,   -70,    11,    12,   118,   134,
     121,   263,   263,    73,   108,     4,   135,   193,   194,   195,
     196,   260,   145,   113,   114,   202,   136,   115,    74,   126,
     119,   118,   130,   193,   194,   195,   196,   115,   273,   274,
     185,    71,   121,   204,    78,   275,   146,   147,    82,    83,
      84,    85,   148,    87,   126,   119,   149,   150,   113,   114,
     208,   181,   115,   257,   186,   222,   259,    75,    77,   124,
     125,   212,    79,   129,   130,   126,   216,   223,   182,   133,
     130,   182,   229,   152,   153,   236,   191,   192,   214,   201,
     140,   203,   230,   201,   206,   207,   144,   235,   210,   244,
     245,   278,   279,   234,   237,   182,   218,   238,   215,   130,
     255,   154,   155,   156,   157,   158,   159,   160,   161,   162,
     163,   164,   165,   166,   167,   168,   169,   170,   171,   172,
     173,   174,   175,   176,   177,   178,   179,   180,   216,   218,
     270,   184,   271,   127,    80,   243,   233,    46,   187,    47,
     247,    70,     0,   225,   226,   227,   228,     0,     0,     0,
     231,     0,   253,     0,     0,     0,     0,     0,     0,   258,
     249,   250,   251,   252,     0,   217,     0,     0,     0,     0,
       0,     0,     0,   191,     0,     0,     0,     0,     0,     0,
     201,     0,     0,     0,   201,     0,     0,   201,   201,     0,
       0,   267,   268,   276,   277,    96,     0,   221,    97,    98,
      99,   100,   101,   102,   103,   104,   105,   106,   107,   108,
     201,     0,     0,     0,   109,   110,   111,   112,   113,   114,
     239,     0,   115,   201,   201,     0,     0,     0,     0,     0,
       0,     0,     0,     0,     0,   187,   248,     0,     0,     0,
       0,     0,     0,     0,   256,     2,     3,     4,     5,     6,
       7,     8,     9,    10,     0,     0,     0,    14,     0,    15,
       0,    16,    17,    18,    19,     0,     0,   269,    98,     0,
     100,     0,   102,   103,   104,   105,   106,   107,   108,    20,
      21,     0,    22,   109,   110,   111,   112,   113,   114,     0,
       0,   115,     0,    23,     0,     0,     0,    26,    27,     0,
       0,     0,     0,     0,     0,     0,     0,     0,    28,    29,
       0,     0,     0,    31,     0,     1,   137,     2,     3,     4,
       5,     6,     7,     8,     9,    10,    11,    12,    13,    14,
       0,    15,     0,    16,    17,    18,    19,     0,     2,     3,
       4,     5,     6,     7,     8,     9,    10,     0,     0,     0,
       0,    20,    21,     0,    22,     0,     0,     0,     0,     0,
       0,     0,     0,     0,     0,    23,    24,    25,     0,    26,
      27,     0,    20,    21,     0,    22,     0,     0,     0,     0,
      28,    29,    30,     0,     0,    31,    23,     0,     0,     0,
      26,    27,     2,     3,     4,     5,     6,     7,     8,     9,
      10,    28,    29,     0,     0,     0,    31,   183,     0,     0,
       0,     0,     0,     0,     0,     0,     2,     3,     4,     5,
       6,     7,     8,     9,    10,     0,    20,    21,    14,    22,
      15,     0,    16,    17,    18,    19,     0,     0,     0,     0,
      23,     0,     0,     0,    26,    27,     0,     0,     0,     0,
      20,    21,     0,    22,     0,    28,    29,     0,     0,     0,
      31,   220,     0,     0,    23,     0,     0,     0,    26,    27,
       2,     3,     4,     5,     6,     7,     8,     9,    10,    28,
      29,    89,    90,    91,    31,    92,    93,    94,    95,    96,
       0,     0,    97,    98,    99,   100,   101,   102,   103,   104,
     105,   106,   107,   108,    20,    21,     0,    22,   109,   110,
     111,   112,   113,   114,     0,     0,   115,     0,    23,     0,
       0,     0,    26,    27,     0,   219,     0,     0,     0,     0,
       0,     0,     0,    28,    29,    89,    90,    91,    31,    92,
      93,    94,    95,    96,     0,     0,    97,    98,    99,   100,
     101,   102,   103,   104,   105,   106,   107,   108,     0,     0,
       0,     0,   109,   110,   111,   112,   113,   114,     0,     0,
     115,     0,     0,     0,     0,     0,    89,    90,    91,   246,
      92,    93,    94,    95,    96,     0,     0,    97,    98,    99,
     100,   101,   102,   103,   104,   105,   106,   107,   108,     0,
       0,     0,     0,   109,   110,   111,   112,   113,   114,     0,
       0,   115,     0,     0,     0,    89,    90,    91,   151,    92,
      93,    94,    95,    96,     0,     0,    97,    98,    99,   100,
     101,   102,   103,   104,   105,   106,   107,   108,     0,     0,
       0,     0,   109,   110,   111,   112,   113,   114,     0,     0,
     115,     0,     0,     0,    89,    90,    91,   211,    92,    93,
      94,    95,    96,     0,     0,    97,    98,    99,   100,   101,
     102,   103,   104,   105,   106,   107,   108,     0,     0,     0,
       0,   109,   110,   111,   112,   113,   114,     0,     0,   115,
       0,     0,     0,    89,    90,    91,   213,    92,    93,    94,
      95,    96,     0,     0,    97,    98,    99,   100,   101,   102,
     103,   104,   105,   106,   107,   108,     0,     0,     0,     0,
     109,   110,   111,   112,   113,   114,     0,     0,   115,     0,
       0,     0,    89,    90,    91,   266,    92,    93,    94,    95,
      96,     0,     0,    97,    98,    99,   100,   101,   102,   103,
     104,   105,   106,   107,   108,     0,     0,     0,     0,   109,
     110,   111,   112,   113,   114,    90,    91,   115,    92,    93,
      94,    95,    96,     0,     0,    97,    98,    99,   100,   101,
     102,   103,   104,   105,   106,   107,   108,     0,     0,     0,
       0,   109,   110,   111,   112,   113,   114,     0,    91,   115,
      92,    93,    94,    95,    96,     0,     0,    97,    98,    99,
     100,   101,   102,   103,   104,   105,   106,   107,   108,     0,
       0,     0,     0,   109,   110,   111,   112,   113,   114,     0,
       0,   115,    92,    93,    94,    95,    96,     0,     0,    97,
      98,    99,   100,   101,   102,   103,   104,   105,   106,   107,
     108,     0,     0,     0,     0,   109,   110,   111,   112,   113,
     114,     0,     0,   115,    93,    94,    95,    96,     0,     0,
      97,    98,    99,   100,   101,   102,   103,   104,   105,   106,
     107,   108,     0,     0,     0,     0,   109,   110,   111,   112,
     113,   114,     0,     0,   115,    94,    95,    96,     0,     0,
      97,    98,    99,   100,   101,   102,   103,   104,   105,   106,
     107,   108,     0,     0,     0,     0,   109,   110,   111,   112,
     113,   114,    95,    96,   115,     0,    97,    98,    99,   100,
     101,   102,   103,   104,   105,   106,   107,   108,     0,     0,
       0,     0,   109,   110,   111,   112,   113,   114,     0,     0,
     115,    97,    98,    99,   100,   101,   102,   103,   104,   105,
     106,   107,   108,     0,     0,     0,     0,   109,   110,   111,
     112,   113,   114,     0,     0,   115,   102,   103,   104,   105,
     106,   107,   108,     0,     0,     0,     0,   109,   110,   111,
     112,   113,   114,     0,     0,   115,  -105,  -105,  -105,  -105,
    -105,  -105,   108,     0,     0,     0,     0,   109,   110,   111,
     112,   113,   114,     0,     0,   115
  };

  const short
  GrammarParser::yycheck_[] =
  {
       0,     0,   133,    20,    21,    39,    66,     5,   230,    44,
       5,    11,    12,    13,    68,    69,   238,     5,    37,    38,
      66,    37,    38,    68,    69,    25,     0,    50,    68,    69,
      75,    67,    66,    67,    57,    58,    59,    60,   260,     5,
      63,    76,    69,    70,    39,    64,    12,    13,    64,    64,
      64,   273,   274,    51,    50,     5,    59,    23,    24,    25,
      26,    27,    64,    59,    60,    72,    66,    63,    66,    66,
      67,    64,    67,    23,    24,    25,    26,    63,    68,    69,
      67,    19,    64,    67,    22,    75,    68,    69,    26,    27,
      28,    29,    64,    31,    66,    67,    68,    69,    59,    60,
      16,   118,    63,   234,   121,    70,   237,    20,    21,    68,
      69,    18,    25,    66,    67,    66,   151,    73,   118,    66,
      67,   121,    70,    72,    73,    70,   126,   127,   145,   129,
      68,   131,    73,   133,   134,   135,    74,    72,   137,    68,
      69,   273,   274,    66,    66,   145,   181,    74,   148,    67,
      39,    89,    90,    91,    92,    93,    94,    95,    96,    97,
      98,    99,   100,   101,   102,   103,   104,   105,   106,   107,
     108,   109,   110,   111,   112,   113,   114,   115,   213,   214,
      70,   119,    70,    58,    25,   212,   201,     0,   126,     0,
     223,    16,    -1,   193,   194,   195,   196,    -1,    -1,    -1,
     200,    -1,   229,    -1,    -1,    -1,    -1,    -1,    -1,   236,
     225,   226,   227,   228,    -1,   153,    -1,    -1,    -1,    -1,
      -1,    -1,    -1,   223,    -1,    -1,    -1,    -1,    -1,    -1,
     230,    -1,    -1,    -1,   234,    -1,    -1,   237,   238,    -1,
      -1,   240,   241,   270,   271,    36,    -1,   185,    39,    40,
      41,    42,    43,    44,    45,    46,    47,    48,    49,    50,
     260,    -1,    -1,    -1,    55,    56,    57,    58,    59,    60,
     208,    -1,    63,   273,   274,    -1,    -1,    -1,    -1,    -1,
      -1,    -1,    -1,    -1,    -1,   223,   224,    -1,    -1,    -1,
      -1,    -1,    -1,    -1,   232,     3,     4,     5,     6,     7,
       8,     9,    10,    11,    -1,    -1,    -1,    15,    -1,    17,
      -1,    19,    20,    21,    22,    -1,    -1,   255,    40,    -1,
      42,    -1,    44,    45,    46,    47,    48,    49,    50,    37,
      38,    -1,    40,    55,    56,    57,    58,    59,    60,    -1,
      -1,    63,    -1,    51,    -1,    -1,    -1,    55,    56,    -1,
      -1,    -1,    -1,    -1,    -1,    -1,    -1,    -1,    66,    67,
      -1,    -1,    -1,    71,    -1,     1,    74,     3,     4,     5,
       6,     7,     8,     9,    10,    11,    12,    13,    14,    15,
      -1,    17,    -1,    19,    20,    21,    22,    -1,     3,     4,
       5,     6,     7,     8,     9,    10,    11,    -1,    -1,    -1,
      -1,    37,    38,    -1,    40,    -1,    -1,    -1,    -1,    -1,
      -1,    -1,    -1,    -1,    -1,    51,    52,    53,    -1,    55,
      56,    -1,    37,    38,    -1,    40,    -1,    -1,    -1,    -1,
      66,    67,    68,    -1,    -1,    71,    51,    -1,    -1,    -1,
      55,    56,     3,     4,     5,     6,     7,     8,     9,    10,
      11,    66,    67,    -1,    -1,    -1,    71,    72,    -1,    -1,
      -1,    -1,    -1,    -1,    -1,    -1,     3,     4,     5,     6,
       7,     8,     9,    10,    11,    -1,    37,    38,    15,    40,
      17,    -1,    19,    20,    21,    22,    -1,    -1,    -1,    -1,
      51,    -1,    -1,    -1,    55,    56,    -1,    -1,    -1,    -1,
      37,    38,    -1,    40,    -1,    66,    67,    -1,    -1,    -1,
      71,    72,    -1,    -1,    51,    -1,    -1,    -1,    55,    56,
       3,     4,     5,     6,     7,     8,     9,    10,    11,    66,
      67,    28,    29,    30,    71,    32,    33,    34,    35,    36,
      -1,    -1,    39,    40,    41,    42,    43,    44,    45,    46,
      47,    48,    49,    50,    37,    38,    -1,    40,    55,    56,
      57,    58,    59,    60,    -1,    -1,    63,    -1,    51,    -1,
      -1,    -1,    55,    56,    -1,    72,    -1,    -1,    -1,    -1,
      -1,    -1,    -1,    66,    67,    28,    29,    30,    71,    32,
      33,    34,    35,    36,    -1,    -1,    39,    40,    41,    42,
      43,    44,    45,    46,    47,    48,    49,    50,    -1,    -1,
      -1,    -1,    55,    56,    57,    58,    59,    60,    -1,    -1,
      63,    -1,    -1,    -1,    -1,    -1,    28,    29,    30,    72,
      32,    33,    34,    35,    36,    -1,    -1,    39,    40,    41,
      42,    43,    44,    45,    46,    47,    48,    49,    50,    -1,
      -1,    -1,    -1,    55,    56,    57,    58,    59,    60,    -1,
      -1,    63,    -1,    -1,    -1,    28,    29,    30,    70,    32,
      33,    34,    35,    36,    -1,    -1,    39,    40,    41,    42,
      43,    44,    45,    46,    47,    48,    49,    50,    -1,    -1,
      -1,    -1,    55,    56,    57,    58,    59,    60,    -1,    -1,
      63,    -1,    -1,    -1,    28,    29,    30,    70,    32,    33,
      34,    35,    36,    -1,    -1,    39,    40,    41,    42,    43,
      44,    45,    46,    47,    48,    49,    50,    -1,    -1,    -1,
      -1,    55,    56,    57,    58,    59,    60,    -1,    -1,    63,
      -1,    -1,    -1,    28,    29,    30,    70,    32,    33,    34,
      35,    36,    -1,    -1,    39,    40,    41,    42,    43,    44,
      45,    46,    47,    48,    49,    50,    -1,    -1,    -1,    -1,
      55,    56,    57,    58,    59,    60,    -1,    -1,    63,    -1,
      -1,    -1,    28,    29,    30,    70,    32,    33,    34,    35,
      36,    -1,    -1,    39,    40,    41,    42,    43,    44,    45,
      46,    47,    48,    49,    50,    -1,    -1,    -1,    -1,    55,
      56,    57,    58,    59,    60,    29,    30,    63,    32,    33,
      34,    35,    36,    -1,    -1,    39,    40,    41,    42,    43,
      44,    45,    46,    47,    48,    49,    50,    -1,    -1,    -1,
      -1,    55,    56,    57,    58,    59,    60,    -1,    30,    63,
      32,    33,    34,    35,    36,    -1,    -1,    39,    40,    41,
      42,    43,    44,    45,    46,    47,    48,    49,    50,    -1,
      -1,    -1,    -1,    55,    56,    57,    58,    59,    60,    -1,
      -1,    63,    32,    33,    34,    35,    36,    -1,    -1,    39,
      40,    41,    42,    43,    44,    45,    46,    47,    48,    49,
      50,    -1,    -1,    -1,    -1,    55,    56,    57,    58,    59,
      60,    -1,    -1,    63,    33,    34,    35,    36,    -1,    -1,
      39,    40,    41,    42,    43,    44,    45,    46,    47,    48,
      49,    50,    -1,    -1,    -1,    -1,    55,    56,    57,    58,
      59,    60,    -1,    -1,    63,    34,    35,    36,    -1,    -1,
      39,    40,    41,    42,    43,    44,    45,    46,    47,    48,
      49,    50,    -1,    -1,    -1,    -1,    55,    56,    57,    58,
      59,    60,    35,    36,    63,    -1,    39,    40,    41,    42,
      43,    44,    45,    46,    47,    48,    49,    50,    -1,    -1,
      -1,    -1,    55,    56,    57,    58,    59,    60,    -1,    -1,
      63,    39,    40,    41,    42,    43,    44,    45,    46,    47,
      48,    49,    50,    -1,    -1,    -1,    -1,    55,    56,    57,
      58,    59,    60,    -1,    -1,    63,    44,    45,    46,    47,
      48,    49,    50,    -1,    -1,    -1,    -1,    55,    56,    57,
      58,    59,    60,    -1,    -1,    63,    44,    45,    46,    47,
      48,    49,    50,    -1,    -1,    -1,    -1,    55,    56,    57,
      58,    59,    60,    -1,    -1,    63
  };

  const signed char
  GrammarParser::yystos_[] =
  {
       0,     1,     3,     4,     5,     6,     7,     8,     9,    10,
      11,    12,    13,    14,    15,    17,    19,    20,    21,    22,
      37,    38,    40,    51,    52,    53,    55,    56,    66,    67,
      68,    71,    77,    78,    79,    80,    81,    82,    83,    84,
      85,    86,    87,    88,    91,    92,    96,    97,   106,   107,
     108,   111,   112,   114,   116,   117,   118,   119,   120,   121,
     123,    68,    69,   120,   120,   120,    66,   115,    66,   113,
     113,    78,   120,    51,    66,    88,    91,    88,    78,    88,
      92,   120,    78,    78,    78,    78,   122,    78,     0,    28,
      29,    30,    32,    33,    34,    35,    36,    39,    40,    41,
      42,    43,    44,    45,    46,    47,    48,    49,    50,    55,
      56,    57,    58,    59,    60,    63,    37,    38,    64,    67,
      90,    64,    68,    69,    68,    69,    66,    89,    90,    66,
      67,   102,   103,    66,   102,    59,   120,    74,   104,   107,
      78,   104,   104,    89,    78,    64,    68,    69,    64,    68,
      69,    70,    72,    73,    78,    78,    78,    78,    78,    78,
      78,    78,    78,    78,    78,    78,    78,    78,    78,    78,
      78,    78,    78,    78,    78,    78,    78,    78,    78,    78,
      78,    91,   120,    72,    78,    67,    91,    78,    93,    94,
      95,   120,   120,    23,    24,    25,    26,    98,    99,   100,
     101,   120,    72,   120,    67,    98,   120,   120,    16,   105,
     107,    70,    18,    70,    91,   120,    90,    78,    90,    72,
      72,    78,    70,    73,    39,   120,   120,   120,   120,    70,
      73,   120,    39,   102,    66,    72,    70,    66,    74,    78,
      68,    69,    75,   104,    68,    69,    72,    95,    78,   102,
     102,   102,   102,   104,   100,    39,    78,    98,   104,    98,
      27,    96,    97,   100,   109,   110,    70,   107,   107,    78,
      70,    70,   100,    68,    69,    75,   104,   104,   110,   110
  };

  const signed char
  GrammarParser::yyr1_[] =
  {
       0,    76,    77,    77,    77,    77,    77,    77,    77,    77,
      77,    77,    77,    77,    77,    77,    78,    78,    78,    78,
      78,    78,    78,    78,    78,    78,    78,    78,    78,    78,
      78,    78,    78,    78,    78,    78,    78,    78,    78,    78,
      78,    78,    78,    78,    78,    78,    78,    78,    78,    78,
      78,    78,    78,    78,    78,    78,    78,    79,    80,    81,
      82,    83,    84,    85,    86,    87,    88,    88,    88,    88,
      88,    89,    89,    90,    90,    90,    90,    91,    92,    92,
      92,    93,    93,    94,    94,    95,    95,    96,    96,    97,
      97,    98,    98,    99,    99,   100,   100,   100,   100,   101,
     101,   101,   101,   101,   102,   102,   103,   103,   104,   104,
     105,   105,   105,   105,   105,   105,   106,   106,   106,   106,
     106,   106,   107,   107,   108,   108,   108,   108,   109,   109,
     109,   109,   109,   109,   110,   110,   110,   110,   111,   112,
     112,   113,   114,   115,   116,   117,   118,   119,   119,   120,
     121,   122,   122,   123,   123,   123,   123,   123,   123,   123,
     123
  };

  const signed char
  GrammarParser::yyr2_[] =
  {
       0,     2,     1,     1,     2,     2,     2,     2,     3,     3,
       5,     5,     3,     3,     2,     2,     1,     1,     1,     3,
       2,     2,     2,     2,     2,     2,     2,     2,     3,     3,
       3,     3,     3,     3,     3,     3,     3,     3,     3,     3,
       3,     3,     3,     3,     3,     3,     1,     1,     1,     1,
       1,     1,     1,     1,     1,     1,     1,     3,     3,     3,
       3,     3,     3,     3,     3,     3,     2,     2,     4,     4,
       1,     0,     1,     3,     2,     4,     3,     4,     1,     3,
       3,     0,     1,     1,     3,     1,     3,     6,     8,     6,
       8,     0,     1,     1,     3,     1,     3,     2,     4,     2,
       3,     3,     3,     3,     0,     1,     2,     3,     3,     1,
       0,     1,     3,     2,     3,     2,     1,     1,     1,     1,
       1,     1,     1,     1,     1,     1,     1,     3,     0,     1,
       3,     2,     3,     2,     1,     2,     1,     1,     7,     3,
       5,     3,     3,     5,     3,     1,     1,     1,     2,     1,
       3,     3,     1,     1,     1,     1,     1,     1,     1,     1,
       1
  };


#if YYDEBUG
  // YYTNAME[SYMBOL-NUM] -- String name of the symbol SYMBOL-NUM.
  // First, the terminals, then, starting at \a YYNTOKENS, nonterminals.
  const char*
  const GrammarParser::yytname_[] =
  {
  "\"end of file\"", "error", "\"invalid token\"", "REAL", "INT", "NAME",
  "STRING", "RBNULL", "RBTAB", "FALSE", "TRUE", "RBINF", "FUNCTION",
  "PROCEDURE", "CLASS", "FOR", "IN", "IF", "ELSE", "WHILE", "NEXT",
  "BREAK", "RETURN", "MOD_CONST", "MOD_DYNAMIC", "MOD_STOCHASTIC",
  "MOD_DETERMINISTIC", "PROTECTED", "ARROW_ASSIGN", "TILDE_ASSIGN",
  "EQUATION_ASSIGN", "WORKSPACE_ASSIGN", "REFERENCE_ASSIGN",
  "ADDITION_ASSIGN", "SUBTRACTION_ASSIGN", "MULTIPLICATION_ASSIGN",
  "DIVISION_ASSIGN", "DECREMENT", "INCREMENT", "EQUAL", "AND", "OR",
  "AND2", "OR2", "GT", "GE", "LT", "LE", "EQ", "NE", "PIPE",
  "PIPE_PLACEHOLDER", "END_OF_INPUT", "'?'", "UNOT", "'+'", "'-'", "'*'",
  "'/'", "':'", "'%'", "UMINUS", "UPLUS", "'^'", "'.'", "UAND", "'('",
  "'['", "'\\n'", "';'", "')'", "'!'", "']'", "','", "'{'", "'}'",
  "$accept", "prog", "expression", "arrowAssign", "tildeAssign",
  "equationAssign", "workspaceAssign", "referenceAssign", "additionAssign",
  "subtractionAssign", "multiplicationAssign", "divisionAssign",
  "variable", "optElements", "elementList", "fxnCall", "functionCall",
  "optArguments", "argumentList", "argument", "functionDef",
  "procedureDef", "optFormals", "formalList", "formal", "typeSpec",
  "optDims", "dimList", "stmts", "stmtList", "statement", "stmt_or_expr",
  "declaration", "memberDefs", "memberDef", "classDef", "ifStatement",
  "cond", "forStatement", "forCond", "whileStatement", "nextStatement",
  "breakStatement", "returnStatement", "identifier", "vector",
  "vectorList", "constant", YY_NULLPTR
  };
#endif


#if YYDEBUG
  const short
  GrammarParser::yyrline_[] =
  {
       0,   232,   232,   239,   246,   253,   260,   267,   274,   281,
     288,   295,   302,   310,   318,   325,   334,   335,   337,   339,
     343,   345,   347,   349,   352,   354,   356,   358,   361,   364,
     366,   368,   370,   372,   374,   377,   379,   381,   383,   385,
     387,   390,   392,   394,   396,   399,   401,   402,   403,   404,
     405,   407,   408,   409,   410,   412,   414,   418,   427,   436,
     445,   454,   463,   472,   481,   490,   499,   509,   519,   529,
     540,   544,   545,   548,   549,   550,   551,   554,   558,   565,
     573,   584,   585,   588,   589,   592,   599,   608,   616,   626,
     634,   644,   645,   648,   649,   652,   659,   666,   673,   682,
     683,   684,   685,   686,   689,   690,   693,   694,   697,   698,
     702,   703,   704,   705,   706,   707,   710,   711,   712,   713,
     714,   715,   718,   719,   722,   723,   724,   725,   734,   735,
     736,   737,   738,   739,   742,   743,   744,   745,   748,   757,
     758,   760,   763,   766,   769,   772,   775,   778,   779,   782,
     786,   789,   790,   794,   796,   798,   800,   802,   804,   813,
     815
  };

  void
  GrammarParser::yy_stack_print_ () const
  {
    *yycdebug_ << "Stack now";
    for (stack_type::const_iterator
           i = yystack_.begin (),
           i_end = yystack_.end ();
         i != i_end; ++i)
      *yycdebug_ << ' ' << int (i->state);
    *yycdebug_ << '\n';
  }

  void
  GrammarParser::yy_reduce_print_ (int yyrule) const
  {
    int yylno = yyrline_[yyrule];
    int yynrhs = yyr2_[yyrule];
    // Print the symbols being reduced, and their result.
    *yycdebug_ << "Reducing stack by rule " << yyrule - 1
               << " (line " << yylno << "):\n";
    // The symbols being reduced.
    for (int yyi = 0; yyi < yynrhs; yyi++)
      YY_SYMBOL_PRINT ("   $" << yyi + 1 << " =",
                       yystack_[(yynrhs) - (yyi + 1)]);
  }
#endif // YYDEBUG

  GrammarParser::symbol_kind_type
  GrammarParser::yytranslate_ (int t) YY_NOEXCEPT
  {
    // YYTRANSLATE[TOKEN-NUM] -- Symbol number corresponding to
    // TOKEN-NUM as returned by yylex.
    static
    const signed char
    translate_table[] =
    {
       0,     2,     2,     2,     2,     2,     2,     2,     2,     2,
      68,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,    71,     2,     2,     2,    60,     2,     2,
      66,    70,    57,    55,    73,    56,    64,    58,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,    59,    69,
       2,     2,     2,    53,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,    67,     2,    72,    63,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,    74,     2,    75,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     2,     2,     2,     2,
       2,     2,     2,     2,     2,     2,     1,     2,     3,     4,
       5,     6,     7,     8,     9,    10,    11,    12,    13,    14,
      15,    16,    17,    18,    19,    20,    21,    22,    23,    24,
      25,    26,    27,    28,    29,    30,    31,    32,    33,    34,
      35,    36,    37,    38,    39,    40,    41,    42,    43,    44,
      45,    46,    47,    48,    49,    50,    51,    52,    54,    61,
      62,    65
    };
    // Last valid token kind.
    const int code_max = 311;

    if (t <= 0)
      return symbol_kind::S_YYEOF;
    else if (t <= code_max)
      return static_cast <symbol_kind_type> (translate_table[t]);
    else
      return symbol_kind::S_YYUNDEF;
  }

#line 84 "./grammar.y"
} // RevLanguage
#line 3236 "./grammar.tab.cpp"

#line 876 "./grammar.y"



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
