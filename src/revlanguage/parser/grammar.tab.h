// A Bison parser, made by GNU Bison 3.8.2.

// Skeleton interface for Bison LALR(1) parsers in C++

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


/**
 ** \file ./grammar.tab.h
 ** Define the RevLanguage::parser class.
 */

// C++ LALR(1) parser skeleton written by Akim Demaille.

// DO NOT RELY ON FEATURES THAT ARE NOT DOCUMENTED in the manual,
// especially those whose name start with YY_ or yy_.  They are
// private implementation details that can be changed or removed.

#ifndef YY_YY_GRAMMAR_TAB_H_INCLUDED
# define YY_YY_GRAMMAR_TAB_H_INCLUDED
// "%code requires" blocks.
#line 89 "./grammar.y"

#include <cstdint>
#include <memory>
#include <list>
#include <string>
#include "SyntaxElement.h"
#include "SyntaxFunctionCall.h"
#include "SyntaxLabeledExpr.h"
#include "SyntaxFormal.h"

#line 60 "./grammar.tab.h"


# include <cstdlib> // std::abort
# include <iostream>
# include <stdexcept>
# include <string>
# include <vector>

#if defined __cplusplus
# define YY_CPLUSPLUS __cplusplus
#else
# define YY_CPLUSPLUS 199711L
#endif

// Support move semantics when possible.
#if 201103L <= YY_CPLUSPLUS
# define YY_MOVE           std::move
# define YY_MOVE_OR_COPY   move
# define YY_MOVE_REF(Type) Type&&
# define YY_RVREF(Type)    Type&&
# define YY_COPY(Type)     Type
#else
# define YY_MOVE
# define YY_MOVE_OR_COPY   copy
# define YY_MOVE_REF(Type) Type&
# define YY_RVREF(Type)    const Type&
# define YY_COPY(Type)     const Type&
#endif

// Support noexcept when possible.
#if 201103L <= YY_CPLUSPLUS
# define YY_NOEXCEPT noexcept
# define YY_NOTHROW
#else
# define YY_NOEXCEPT
# define YY_NOTHROW throw ()
#endif

// Support constexpr when possible.
#if 201703 <= YY_CPLUSPLUS
# define YY_CONSTEXPR constexpr
#else
# define YY_CONSTEXPR
#endif



#ifndef YY_ATTRIBUTE_PURE
# if defined __GNUC__ && 2 < __GNUC__ + (96 <= __GNUC_MINOR__)
#  define YY_ATTRIBUTE_PURE __attribute__ ((__pure__))
# else
#  define YY_ATTRIBUTE_PURE
# endif
#endif

#ifndef YY_ATTRIBUTE_UNUSED
# if defined __GNUC__ && 2 < __GNUC__ + (7 <= __GNUC_MINOR__)
#  define YY_ATTRIBUTE_UNUSED __attribute__ ((__unused__))
# else
#  define YY_ATTRIBUTE_UNUSED
# endif
#endif

/* Suppress unused-variable warnings by "using" E.  */
#if ! defined lint || defined __GNUC__
# define YY_USE(E) ((void) (E))
#else
# define YY_USE(E) /* empty */
#endif

/* Suppress an incorrect diagnostic about yylval being uninitialized.  */
#if defined __GNUC__ && ! defined __ICC && 406 <= __GNUC__ * 100 + __GNUC_MINOR__
# if __GNUC__ * 100 + __GNUC_MINOR__ < 407
#  define YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN                           \
    _Pragma ("GCC diagnostic push")                                     \
    _Pragma ("GCC diagnostic ignored \"-Wuninitialized\"")
# else
#  define YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN                           \
    _Pragma ("GCC diagnostic push")                                     \
    _Pragma ("GCC diagnostic ignored \"-Wuninitialized\"")              \
    _Pragma ("GCC diagnostic ignored \"-Wmaybe-uninitialized\"")
# endif
# define YY_IGNORE_MAYBE_UNINITIALIZED_END      \
    _Pragma ("GCC diagnostic pop")
#else
# define YY_INITIAL_VALUE(Value) Value
#endif
#ifndef YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
# define YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
# define YY_IGNORE_MAYBE_UNINITIALIZED_END
#endif
#ifndef YY_INITIAL_VALUE
# define YY_INITIAL_VALUE(Value) /* Nothing. */
#endif

#if defined __cplusplus && defined __GNUC__ && ! defined __ICC && 6 <= __GNUC__
# define YY_IGNORE_USELESS_CAST_BEGIN                          \
    _Pragma ("GCC diagnostic push")                            \
    _Pragma ("GCC diagnostic ignored \"-Wuseless-cast\"")
# define YY_IGNORE_USELESS_CAST_END            \
    _Pragma ("GCC diagnostic pop")
#endif
#ifndef YY_IGNORE_USELESS_CAST_BEGIN
# define YY_IGNORE_USELESS_CAST_BEGIN
# define YY_IGNORE_USELESS_CAST_END
#endif

# ifndef YY_CAST
#  ifdef __cplusplus
#   define YY_CAST(Type, Val) static_cast<Type> (Val)
#   define YY_REINTERPRET_CAST(Type, Val) reinterpret_cast<Type> (Val)
#  else
#   define YY_CAST(Type, Val) ((Type) (Val))
#   define YY_REINTERPRET_CAST(Type, Val) ((Type) (Val))
#  endif
# endif
# ifndef YY_NULLPTR
#  if defined __cplusplus
#   if 201103L <= __cplusplus
#    define YY_NULLPTR nullptr
#   else
#    define YY_NULLPTR 0
#   endif
#  else
#   define YY_NULLPTR ((void*)0)
#  endif
# endif

/* Debug traces.  */
#ifndef YYDEBUG
# define YYDEBUG 0
#endif

#line 84 "./grammar.y"
namespace RevLanguage {
#line 196 "./grammar.tab.h"


  /// A point in a source file.
  class position
  {
  public:
    /// Type for file name.
    typedef const std::string filename_type;
    /// Type for line and column numbers.
    typedef int counter_type;

    /// Construct a position.
    explicit position (filename_type* f = YY_NULLPTR,
                       counter_type l = 1,
                       counter_type c = 1)
      : filename (f)
      , line (l)
      , column (c)
    {}


    /// Initialization.
    void initialize (filename_type* fn = YY_NULLPTR,
                     counter_type l = 1,
                     counter_type c = 1)
    {
      filename = fn;
      line = l;
      column = c;
    }

    /** \name Line and Column related manipulators
     ** \{ */
    /// (line related) Advance to the COUNT next lines.
    void lines (counter_type count = 1)
    {
      if (count)
        {
          column = 1;
          line = add_ (line, count, 1);
        }
    }

    /// (column related) Advance to the COUNT next columns.
    void columns (counter_type count = 1)
    {
      column = add_ (column, count, 1);
    }
    /** \} */

    /// File name to which this position refers.
    filename_type* filename;
    /// Current line number.
    counter_type line;
    /// Current column number.
    counter_type column;

  private:
    /// Compute max (min, lhs+rhs).
    static counter_type add_ (counter_type lhs, counter_type rhs, counter_type min)
    {
      return lhs + rhs < min ? min : lhs + rhs;
    }
  };

  /// Add \a width columns, in place.
  inline position&
  operator+= (position& res, position::counter_type width)
  {
    res.columns (width);
    return res;
  }

  /// Add \a width columns.
  inline position
  operator+ (position res, position::counter_type width)
  {
    return res += width;
  }

  /// Subtract \a width columns, in place.
  inline position&
  operator-= (position& res, position::counter_type width)
  {
    return res += -width;
  }

  /// Subtract \a width columns.
  inline position
  operator- (position res, position::counter_type width)
  {
    return res -= width;
  }

  /** \brief Intercept output stream redirection.
   ** \param ostr the destination output stream
   ** \param pos a reference to the position to redirect
   */
  template <typename YYChar>
  std::basic_ostream<YYChar>&
  operator<< (std::basic_ostream<YYChar>& ostr, const position& pos)
  {
    if (pos.filename)
      ostr << *pos.filename << ':';
    return ostr << pos.line << '.' << pos.column;
  }

  /// Two points in a source file.
  class location
  {
  public:
    /// Type for file name.
    typedef position::filename_type filename_type;
    /// Type for line and column numbers.
    typedef position::counter_type counter_type;

    /// Construct a location from \a b to \a e.
    location (const position& b, const position& e)
      : begin (b)
      , end (e)
    {}

    /// Construct a 0-width location in \a p.
    explicit location (const position& p = position ())
      : begin (p)
      , end (p)
    {}

    /// Construct a 0-width location in \a f, \a l, \a c.
    explicit location (filename_type* f,
                       counter_type l = 1,
                       counter_type c = 1)
      : begin (f, l, c)
      , end (f, l, c)
    {}


    /// Initialization.
    void initialize (filename_type* f = YY_NULLPTR,
                     counter_type l = 1,
                     counter_type c = 1)
    {
      begin.initialize (f, l, c);
      end = begin;
    }

    /** \name Line and Column related manipulators
     ** \{ */
  public:
    /// Reset initial location to final location.
    void step ()
    {
      begin = end;
    }

    /// Extend the current location to the COUNT next columns.
    void columns (counter_type count = 1)
    {
      end += count;
    }

    /// Extend the current location to the COUNT next lines.
    void lines (counter_type count = 1)
    {
      end.lines (count);
    }
    /** \} */


  public:
    /// Beginning of the located region.
    position begin;
    /// End of the located region.
    position end;
  };

  /// Join two locations, in place.
  inline location&
  operator+= (location& res, const location& end)
  {
    res.end = end.end;
    return res;
  }

  /// Join two locations.
  inline location
  operator+ (location res, const location& end)
  {
    return res += end;
  }

  /// Add \a width columns to the end position, in place.
  inline location&
  operator+= (location& res, location::counter_type width)
  {
    res.columns (width);
    return res;
  }

  /// Add \a width columns to the end position.
  inline location
  operator+ (location res, location::counter_type width)
  {
    return res += width;
  }

  /// Subtract \a width columns to the end position, in place.
  inline location&
  operator-= (location& res, location::counter_type width)
  {
    return res += -width;
  }

  /// Subtract \a width columns to the end position.
  inline location
  operator- (location res, location::counter_type width)
  {
    return res -= width;
  }

  /** \brief Intercept output stream redirection.
   ** \param ostr the destination output stream
   ** \param loc a reference to the location to redirect
   **
   ** Avoid duplicate information.
   */
  template <typename YYChar>
  std::basic_ostream<YYChar>&
  operator<< (std::basic_ostream<YYChar>& ostr, const location& loc)
  {
    location::counter_type end_col
      = 0 < loc.end.column ? loc.end.column - 1 : 0;
    ostr << loc.begin;
    if (loc.end.filename
        && (!loc.begin.filename
            || *loc.begin.filename != *loc.end.filename))
      ostr << '-' << loc.end.filename << ':' << loc.end.line << '.' << end_col;
    else if (loc.begin.line < loc.end.line)
      ostr << '-' << loc.end.line << '.' << end_col;
    else if (loc.begin.column < end_col)
      ostr << '-' << end_col;
    return ostr;
  }


  /// A Bison parser.
  class GrammarParser
  {
  public:
#ifdef YYSTYPE
# ifdef __GNUC__
#  pragma GCC message "bison: do not #define YYSTYPE in C++, use %define api.value.type"
# endif
    typedef YYSTYPE value_type;
#else
  /// A buffer to store and retrieve objects.
  ///
  /// Sort of a variant, but does not keep track of the nature
  /// of the stored data, since that knowledge is available
  /// via the current parser state.
  class value_type
  {
  public:
    /// Type of *this.
    typedef value_type self_type;

    /// Empty construction.
    value_type () YY_NOEXCEPT
      : yyraw_ ()
    {}

    /// Construct and fill.
    template <typename T>
    value_type (YY_RVREF (T) t)
    {
      new (yyas_<T> ()) T (YY_MOVE (t));
    }

#if 201103L <= YY_CPLUSPLUS
    /// Non copyable.
    value_type (const self_type&) = delete;
    /// Non copyable.
    self_type& operator= (const self_type&) = delete;
#endif

    /// Destruction, allowed only if empty.
    ~value_type () YY_NOEXCEPT
    {}

# if 201103L <= YY_CPLUSPLUS
    /// Instantiate a \a T in here from \a t.
    template <typename T, typename... U>
    T&
    emplace (U&&... u)
    {
      return *new (yyas_<T> ()) T (std::forward <U>(u)...);
    }
# else
    /// Instantiate an empty \a T in here.
    template <typename T>
    T&
    emplace ()
    {
      return *new (yyas_<T> ()) T ();
    }

    /// Instantiate a \a T in here from \a t.
    template <typename T>
    T&
    emplace (const T& t)
    {
      return *new (yyas_<T> ()) T (t);
    }
# endif

    /// Instantiate an empty \a T in here.
    /// Obsolete, use emplace.
    template <typename T>
    T&
    build ()
    {
      return emplace<T> ();
    }

    /// Instantiate a \a T in here from \a t.
    /// Obsolete, use emplace.
    template <typename T>
    T&
    build (const T& t)
    {
      return emplace<T> (t);
    }

    /// Accessor to a built \a T.
    template <typename T>
    T&
    as () YY_NOEXCEPT
    {
      return *yyas_<T> ();
    }

    /// Const accessor to a built \a T (for %printer).
    template <typename T>
    const T&
    as () const YY_NOEXCEPT
    {
      return *yyas_<T> ();
    }

    /// Swap the content with \a that, of same type.
    ///
    /// Both variants must be built beforehand, because swapping the actual
    /// data requires reading it (with as()), and this is not possible on
    /// unconstructed variants: it would require some dynamic testing, which
    /// should not be the variant's responsibility.
    /// Swapping between built and (possibly) non-built is done with
    /// self_type::move ().
    template <typename T>
    void
    swap (self_type& that) YY_NOEXCEPT
    {
      std::swap (as<T> (), that.as<T> ());
    }

    /// Move the content of \a that to this.
    ///
    /// Destroys \a that.
    template <typename T>
    void
    move (self_type& that)
    {
# if 201103L <= YY_CPLUSPLUS
      emplace<T> (std::move (that.as<T> ()));
# else
      emplace<T> ();
      swap<T> (that);
# endif
      that.destroy<T> ();
    }

# if 201103L <= YY_CPLUSPLUS
    /// Move the content of \a that to this.
    template <typename T>
    void
    move (self_type&& that)
    {
      emplace<T> (std::move (that.as<T> ()));
      that.destroy<T> ();
    }
#endif

    /// Copy the content of \a that to this.
    template <typename T>
    void
    copy (const self_type& that)
    {
      emplace<T> (that.as<T> ());
    }

    /// Destroy the stored \a T.
    template <typename T>
    void
    destroy ()
    {
      as<T> ().~T ();
    }

  private:
#if YY_CPLUSPLUS < 201103L
    /// Non copyable.
    value_type (const self_type&);
    /// Non copyable.
    self_type& operator= (const self_type&);
#endif

    /// Accessor to raw memory as \a T.
    template <typename T>
    T*
    yyas_ () YY_NOEXCEPT
    {
      void *yyp = yyraw_;
      return static_cast<T*> (yyp);
     }

    /// Const accessor to raw memory as \a T.
    template <typename T>
    const T*
    yyas_ () const YY_NOEXCEPT
    {
      const void *yyp = yyraw_;
      return static_cast<const T*> (yyp);
     }

    /// An auxiliary type to compute the largest semantic type.
    union union_type
    {
      // REAL
      char dummy1[sizeof (double)];

      // INT
      char dummy2[sizeof (std::int64_t)];

      // optElements
      // elementList
      // stmts
      // stmtList
      // memberDefs
      char dummy3[sizeof (std::list<std::unique_ptr<RevLanguage::SyntaxElement>>)];

      // optFormals
      // formalList
      char dummy4[sizeof (std::list<std::unique_ptr<RevLanguage::SyntaxFormal>>)];

      // optArguments
      // argumentList
      // vector
      // vectorList
      char dummy5[sizeof (std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>>)];

      // NAME
      // STRING
      // typeSpec
      // optDims
      // dimList
      // identifier
      char dummy6[sizeof (std::string)];

      // expression
      // arrowAssign
      // tildeAssign
      // equationAssign
      // workspaceAssign
      // referenceAssign
      // additionAssign
      // subtractionAssign
      // multiplicationAssign
      // divisionAssign
      // variable
      // functionDef
      // procedureDef
      // statement
      // stmt_or_expr
      // declaration
      // memberDef
      // classDef
      // ifStatement
      // cond
      // forStatement
      // forCond
      // whileStatement
      // nextStatement
      // breakStatement
      // returnStatement
      // constant
      char dummy7[sizeof (std::unique_ptr<RevLanguage::SyntaxElement>)];

      // formal
      char dummy8[sizeof (std::unique_ptr<RevLanguage::SyntaxFormal>)];

      // fxnCall
      // functionCall
      char dummy9[sizeof (std::unique_ptr<RevLanguage::SyntaxFunctionCall>)];

      // argument
      char dummy10[sizeof (std::unique_ptr<RevLanguage::SyntaxLabeledExpr>)];
    };

    /// The size of the largest semantic type.
    enum { size = sizeof (union_type) };

    /// A buffer to store semantic values.
    union
    {
      /// Strongest alignment constraints.
      long double yyalign_me_;
      /// A buffer large enough to store any of the semantic values.
      char yyraw_[size];
    };
  };

#endif
    /// Backward compatibility (Bison 3.8).
    typedef value_type semantic_type;

    /// Symbol locations.
    typedef location location_type;

    /// Syntax errors thrown from user actions.
    struct syntax_error : std::runtime_error
    {
      syntax_error (const location_type& l, const std::string& m)
        : std::runtime_error (m)
        , location (l)
      {}

      syntax_error (const syntax_error& s)
        : std::runtime_error (s.what ())
        , location (s.location)
      {}

      ~syntax_error () YY_NOEXCEPT YY_NOTHROW;

      location_type location;
    };

    /// Token kinds.
    struct token
    {
      enum token_kind_type
      {
        YYEMPTY = -2,
    YYEOF = 0,                     // "end of file"
    YYerror = 256,                 // error
    YYUNDEF = 257,                 // "invalid token"
    REAL = 258,                    // REAL
    INT = 259,                     // INT
    NAME = 260,                    // NAME
    STRING = 261,                  // STRING
    RBNULL = 262,                  // RBNULL
    RBTAB = 263,                   // RBTAB
    FALSE = 264,                   // FALSE
    TRUE = 265,                    // TRUE
    RBINF = 266,                   // RBINF
    FUNCTION = 267,                // FUNCTION
    PROCEDURE = 268,               // PROCEDURE
    CLASS = 269,                   // CLASS
    FOR = 270,                     // FOR
    IN = 271,                      // IN
    IF = 272,                      // IF
    ELSE = 273,                    // ELSE
    WHILE = 274,                   // WHILE
    NEXT = 275,                    // NEXT
    BREAK = 276,                   // BREAK
    RETURN = 277,                  // RETURN
    MOD_CONST = 278,               // MOD_CONST
    MOD_DYNAMIC = 279,             // MOD_DYNAMIC
    MOD_STOCHASTIC = 280,          // MOD_STOCHASTIC
    MOD_DETERMINISTIC = 281,       // MOD_DETERMINISTIC
    PROTECTED = 282,               // PROTECTED
    ARROW_ASSIGN = 283,            // ARROW_ASSIGN
    TILDE_ASSIGN = 284,            // TILDE_ASSIGN
    EQUATION_ASSIGN = 285,         // EQUATION_ASSIGN
    WORKSPACE_ASSIGN = 286,        // WORKSPACE_ASSIGN
    REFERENCE_ASSIGN = 287,        // REFERENCE_ASSIGN
    ADDITION_ASSIGN = 288,         // ADDITION_ASSIGN
    SUBTRACTION_ASSIGN = 289,      // SUBTRACTION_ASSIGN
    MULTIPLICATION_ASSIGN = 290,   // MULTIPLICATION_ASSIGN
    DIVISION_ASSIGN = 291,         // DIVISION_ASSIGN
    DECREMENT = 292,               // DECREMENT
    INCREMENT = 293,               // INCREMENT
    EQUAL = 294,                   // EQUAL
    AND = 295,                     // AND
    OR = 296,                      // OR
    AND2 = 297,                    // AND2
    OR2 = 298,                     // OR2
    GT = 299,                      // GT
    GE = 300,                      // GE
    LT = 301,                      // LT
    LE = 302,                      // LE
    EQ = 303,                      // EQ
    NE = 304,                      // NE
    PIPE = 305,                    // PIPE
    PIPE_PLACEHOLDER = 306,        // PIPE_PLACEHOLDER
    END_OF_INPUT = 307,            // END_OF_INPUT
    UNOT = 308,                    // UNOT
    UMINUS = 309,                  // UMINUS
    UPLUS = 310,                   // UPLUS
    UAND = 311                     // UAND
      };
      /// Backward compatibility alias (Bison 3.6).
      typedef token_kind_type yytokentype;
    };

    /// Token kind, as returned by yylex.
    typedef token::token_kind_type token_kind_type;

    /// Backward compatibility alias (Bison 3.6).
    typedef token_kind_type token_type;

    /// Symbol kinds.
    struct symbol_kind
    {
      enum symbol_kind_type
      {
        YYNTOKENS = 76, ///< Number of tokens.
        S_YYEMPTY = -2,
        S_YYEOF = 0,                             // "end of file"
        S_YYerror = 1,                           // error
        S_YYUNDEF = 2,                           // "invalid token"
        S_REAL = 3,                              // REAL
        S_INT = 4,                               // INT
        S_NAME = 5,                              // NAME
        S_STRING = 6,                            // STRING
        S_RBNULL = 7,                            // RBNULL
        S_RBTAB = 8,                             // RBTAB
        S_FALSE = 9,                             // FALSE
        S_TRUE = 10,                             // TRUE
        S_RBINF = 11,                            // RBINF
        S_FUNCTION = 12,                         // FUNCTION
        S_PROCEDURE = 13,                        // PROCEDURE
        S_CLASS = 14,                            // CLASS
        S_FOR = 15,                              // FOR
        S_IN = 16,                               // IN
        S_IF = 17,                               // IF
        S_ELSE = 18,                             // ELSE
        S_WHILE = 19,                            // WHILE
        S_NEXT = 20,                             // NEXT
        S_BREAK = 21,                            // BREAK
        S_RETURN = 22,                           // RETURN
        S_MOD_CONST = 23,                        // MOD_CONST
        S_MOD_DYNAMIC = 24,                      // MOD_DYNAMIC
        S_MOD_STOCHASTIC = 25,                   // MOD_STOCHASTIC
        S_MOD_DETERMINISTIC = 26,                // MOD_DETERMINISTIC
        S_PROTECTED = 27,                        // PROTECTED
        S_ARROW_ASSIGN = 28,                     // ARROW_ASSIGN
        S_TILDE_ASSIGN = 29,                     // TILDE_ASSIGN
        S_EQUATION_ASSIGN = 30,                  // EQUATION_ASSIGN
        S_WORKSPACE_ASSIGN = 31,                 // WORKSPACE_ASSIGN
        S_REFERENCE_ASSIGN = 32,                 // REFERENCE_ASSIGN
        S_ADDITION_ASSIGN = 33,                  // ADDITION_ASSIGN
        S_SUBTRACTION_ASSIGN = 34,               // SUBTRACTION_ASSIGN
        S_MULTIPLICATION_ASSIGN = 35,            // MULTIPLICATION_ASSIGN
        S_DIVISION_ASSIGN = 36,                  // DIVISION_ASSIGN
        S_DECREMENT = 37,                        // DECREMENT
        S_INCREMENT = 38,                        // INCREMENT
        S_EQUAL = 39,                            // EQUAL
        S_AND = 40,                              // AND
        S_OR = 41,                               // OR
        S_AND2 = 42,                             // AND2
        S_OR2 = 43,                              // OR2
        S_GT = 44,                               // GT
        S_GE = 45,                               // GE
        S_LT = 46,                               // LT
        S_LE = 47,                               // LE
        S_EQ = 48,                               // EQ
        S_NE = 49,                               // NE
        S_PIPE = 50,                             // PIPE
        S_PIPE_PLACEHOLDER = 51,                 // PIPE_PLACEHOLDER
        S_END_OF_INPUT = 52,                     // END_OF_INPUT
        S_53_ = 53,                              // '?'
        S_UNOT = 54,                             // UNOT
        S_55_ = 55,                              // '+'
        S_56_ = 56,                              // '-'
        S_57_ = 57,                              // '*'
        S_58_ = 58,                              // '/'
        S_59_ = 59,                              // ':'
        S_60_ = 60,                              // '%'
        S_UMINUS = 61,                           // UMINUS
        S_UPLUS = 62,                            // UPLUS
        S_63_ = 63,                              // '^'
        S_64_ = 64,                              // '.'
        S_UAND = 65,                             // UAND
        S_66_ = 66,                              // '('
        S_67_ = 67,                              // '['
        S_68_n_ = 68,                            // '\n'
        S_69_ = 69,                              // ';'
        S_70_ = 70,                              // ')'
        S_71_ = 71,                              // '!'
        S_72_ = 72,                              // ']'
        S_73_ = 73,                              // ','
        S_74_ = 74,                              // '{'
        S_75_ = 75,                              // '}'
        S_YYACCEPT = 76,                         // $accept
        S_prog = 77,                             // prog
        S_expression = 78,                       // expression
        S_arrowAssign = 79,                      // arrowAssign
        S_tildeAssign = 80,                      // tildeAssign
        S_equationAssign = 81,                   // equationAssign
        S_workspaceAssign = 82,                  // workspaceAssign
        S_referenceAssign = 83,                  // referenceAssign
        S_additionAssign = 84,                   // additionAssign
        S_subtractionAssign = 85,                // subtractionAssign
        S_multiplicationAssign = 86,             // multiplicationAssign
        S_divisionAssign = 87,                   // divisionAssign
        S_variable = 88,                         // variable
        S_optElements = 89,                      // optElements
        S_elementList = 90,                      // elementList
        S_fxnCall = 91,                          // fxnCall
        S_functionCall = 92,                     // functionCall
        S_optArguments = 93,                     // optArguments
        S_argumentList = 94,                     // argumentList
        S_argument = 95,                         // argument
        S_functionDef = 96,                      // functionDef
        S_procedureDef = 97,                     // procedureDef
        S_optFormals = 98,                       // optFormals
        S_formalList = 99,                       // formalList
        S_formal = 100,                          // formal
        S_typeSpec = 101,                        // typeSpec
        S_optDims = 102,                         // optDims
        S_dimList = 103,                         // dimList
        S_stmts = 104,                           // stmts
        S_stmtList = 105,                        // stmtList
        S_statement = 106,                       // statement
        S_stmt_or_expr = 107,                    // stmt_or_expr
        S_declaration = 108,                     // declaration
        S_memberDefs = 109,                      // memberDefs
        S_memberDef = 110,                       // memberDef
        S_classDef = 111,                        // classDef
        S_ifStatement = 112,                     // ifStatement
        S_cond = 113,                            // cond
        S_forStatement = 114,                    // forStatement
        S_forCond = 115,                         // forCond
        S_whileStatement = 116,                  // whileStatement
        S_nextStatement = 117,                   // nextStatement
        S_breakStatement = 118,                  // breakStatement
        S_returnStatement = 119,                 // returnStatement
        S_identifier = 120,                      // identifier
        S_vector = 121,                          // vector
        S_vectorList = 122,                      // vectorList
        S_constant = 123                         // constant
      };
    };

    /// (Internal) symbol kind.
    typedef symbol_kind::symbol_kind_type symbol_kind_type;

    /// The number of tokens.
    static const symbol_kind_type YYNTOKENS = symbol_kind::YYNTOKENS;

    /// A complete symbol.
    ///
    /// Expects its Base type to provide access to the symbol kind
    /// via kind ().
    ///
    /// Provide access to semantic value and location.
    template <typename Base>
    struct basic_symbol : Base
    {
      /// Alias to Base.
      typedef Base super_type;

      /// Default constructor.
      basic_symbol () YY_NOEXCEPT
        : value ()
        , location ()
      {}

#if 201103L <= YY_CPLUSPLUS
      /// Move constructor.
      basic_symbol (basic_symbol&& that)
        : Base (std::move (that))
        , value ()
        , location (std::move (that.location))
      {
        switch (this->kind ())
    {
      case symbol_kind::S_REAL: // REAL
        value.move< double > (std::move (that.value));
        break;

      case symbol_kind::S_INT: // INT
        value.move< std::int64_t > (std::move (that.value));
        break;

      case symbol_kind::S_optElements: // optElements
      case symbol_kind::S_elementList: // elementList
      case symbol_kind::S_stmts: // stmts
      case symbol_kind::S_stmtList: // stmtList
      case symbol_kind::S_memberDefs: // memberDefs
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > (std::move (that.value));
        break;

      case symbol_kind::S_optFormals: // optFormals
      case symbol_kind::S_formalList: // formalList
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > (std::move (that.value));
        break;

      case symbol_kind::S_optArguments: // optArguments
      case symbol_kind::S_argumentList: // argumentList
      case symbol_kind::S_vector: // vector
      case symbol_kind::S_vectorList: // vectorList
        value.move< std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > (std::move (that.value));
        break;

      case symbol_kind::S_NAME: // NAME
      case symbol_kind::S_STRING: // STRING
      case symbol_kind::S_typeSpec: // typeSpec
      case symbol_kind::S_optDims: // optDims
      case symbol_kind::S_dimList: // dimList
      case symbol_kind::S_identifier: // identifier
        value.move< std::string > (std::move (that.value));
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
        value.move< std::unique_ptr<RevLanguage::SyntaxElement> > (std::move (that.value));
        break;

      case symbol_kind::S_formal: // formal
        value.move< std::unique_ptr<RevLanguage::SyntaxFormal> > (std::move (that.value));
        break;

      case symbol_kind::S_fxnCall: // fxnCall
      case symbol_kind::S_functionCall: // functionCall
        value.move< std::unique_ptr<RevLanguage::SyntaxFunctionCall> > (std::move (that.value));
        break;

      case symbol_kind::S_argument: // argument
        value.move< std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > (std::move (that.value));
        break;

      default:
        break;
    }

      }
#endif

      /// Copy constructor.
      basic_symbol (const basic_symbol& that);

      /// Constructors for typed symbols.
#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, location_type&& l)
        : Base (t)
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const location_type& l)
        : Base (t)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, double&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const double& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, std::int64_t&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const std::int64_t& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, std::list<std::unique_ptr<RevLanguage::SyntaxElement>>&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const std::list<std::unique_ptr<RevLanguage::SyntaxElement>>& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, std::list<std::unique_ptr<RevLanguage::SyntaxFormal>>&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const std::list<std::unique_ptr<RevLanguage::SyntaxFormal>>& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>>&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>>& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, std::string&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const std::string& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, std::unique_ptr<RevLanguage::SyntaxElement>&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const std::unique_ptr<RevLanguage::SyntaxElement>& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, std::unique_ptr<RevLanguage::SyntaxFormal>&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const std::unique_ptr<RevLanguage::SyntaxFormal>& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, std::unique_ptr<RevLanguage::SyntaxFunctionCall>&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const std::unique_ptr<RevLanguage::SyntaxFunctionCall>& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

#if 201103L <= YY_CPLUSPLUS
      basic_symbol (typename Base::kind_type t, std::unique_ptr<RevLanguage::SyntaxLabeledExpr>&& v, location_type&& l)
        : Base (t)
        , value (std::move (v))
        , location (std::move (l))
      {}
#else
      basic_symbol (typename Base::kind_type t, const std::unique_ptr<RevLanguage::SyntaxLabeledExpr>& v, const location_type& l)
        : Base (t)
        , value (v)
        , location (l)
      {}
#endif

      /// Destroy the symbol.
      ~basic_symbol ()
      {
        clear ();
      }



      /// Destroy contents, and record that is empty.
      void clear () YY_NOEXCEPT
      {
        // User destructor.
        symbol_kind_type yykind = this->kind ();
        basic_symbol<Base>& yysym = *this;
        (void) yysym;
        switch (yykind)
        {
       default:
          break;
        }

        // Value type destructor.
switch (yykind)
    {
      case symbol_kind::S_REAL: // REAL
        value.template destroy< double > ();
        break;

      case symbol_kind::S_INT: // INT
        value.template destroy< std::int64_t > ();
        break;

      case symbol_kind::S_optElements: // optElements
      case symbol_kind::S_elementList: // elementList
      case symbol_kind::S_stmts: // stmts
      case symbol_kind::S_stmtList: // stmtList
      case symbol_kind::S_memberDefs: // memberDefs
        value.template destroy< std::list<std::unique_ptr<RevLanguage::SyntaxElement>> > ();
        break;

      case symbol_kind::S_optFormals: // optFormals
      case symbol_kind::S_formalList: // formalList
        value.template destroy< std::list<std::unique_ptr<RevLanguage::SyntaxFormal>> > ();
        break;

      case symbol_kind::S_optArguments: // optArguments
      case symbol_kind::S_argumentList: // argumentList
      case symbol_kind::S_vector: // vector
      case symbol_kind::S_vectorList: // vectorList
        value.template destroy< std::list<std::unique_ptr<RevLanguage::SyntaxLabeledExpr>> > ();
        break;

      case symbol_kind::S_NAME: // NAME
      case symbol_kind::S_STRING: // STRING
      case symbol_kind::S_typeSpec: // typeSpec
      case symbol_kind::S_optDims: // optDims
      case symbol_kind::S_dimList: // dimList
      case symbol_kind::S_identifier: // identifier
        value.template destroy< std::string > ();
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
        value.template destroy< std::unique_ptr<RevLanguage::SyntaxElement> > ();
        break;

      case symbol_kind::S_formal: // formal
        value.template destroy< std::unique_ptr<RevLanguage::SyntaxFormal> > ();
        break;

      case symbol_kind::S_fxnCall: // fxnCall
      case symbol_kind::S_functionCall: // functionCall
        value.template destroy< std::unique_ptr<RevLanguage::SyntaxFunctionCall> > ();
        break;

      case symbol_kind::S_argument: // argument
        value.template destroy< std::unique_ptr<RevLanguage::SyntaxLabeledExpr> > ();
        break;

      default:
        break;
    }

        Base::clear ();
      }

#if YYDEBUG || 0
      /// The user-facing name of this symbol.
      const char *name () const YY_NOEXCEPT
      {
        return GrammarParser::symbol_name (this->kind ());
      }
#endif // #if YYDEBUG || 0


      /// Backward compatibility (Bison 3.6).
      symbol_kind_type type_get () const YY_NOEXCEPT;

      /// Whether empty.
      bool empty () const YY_NOEXCEPT;

      /// Destructive move, \a s is emptied into this.
      void move (basic_symbol& s);

      /// The semantic value.
      value_type value;

      /// The location.
      location_type location;

    private:
#if YY_CPLUSPLUS < 201103L
      /// Assignment operator.
      basic_symbol& operator= (const basic_symbol& that);
#endif
    };

    /// Type access provider for token (enum) based symbols.
    struct by_kind
    {
      /// The symbol kind as needed by the constructor.
      typedef token_kind_type kind_type;

      /// Default constructor.
      by_kind () YY_NOEXCEPT;

#if 201103L <= YY_CPLUSPLUS
      /// Move constructor.
      by_kind (by_kind&& that) YY_NOEXCEPT;
#endif

      /// Copy constructor.
      by_kind (const by_kind& that) YY_NOEXCEPT;

      /// Constructor from (external) token numbers.
      by_kind (kind_type t) YY_NOEXCEPT;



      /// Record that this symbol is empty.
      void clear () YY_NOEXCEPT;

      /// Steal the symbol kind from \a that.
      void move (by_kind& that);

      /// The (internal) type number (corresponding to \a type).
      /// \a empty when empty.
      symbol_kind_type kind () const YY_NOEXCEPT;

      /// Backward compatibility (Bison 3.6).
      symbol_kind_type type_get () const YY_NOEXCEPT;

      /// The symbol kind.
      /// \a S_YYEMPTY when empty.
      symbol_kind_type kind_;
    };

    /// Backward compatibility for a private implementation detail (Bison 3.6).
    typedef by_kind by_type;

    /// "External" symbols: returned by the scanner.
    struct symbol_type : basic_symbol<by_kind>
    {
      /// Superclass.
      typedef basic_symbol<by_kind> super_type;

      /// Empty symbol.
      symbol_type () YY_NOEXCEPT {}

      /// Constructor for valueless symbols, and symbols from each type.
#if 201103L <= YY_CPLUSPLUS
      symbol_type (int tok, location_type l)
        : super_type (token_kind_type (tok), std::move (l))
#else
      symbol_type (int tok, const location_type& l)
        : super_type (token_kind_type (tok), l)
#endif
      {}
#if 201103L <= YY_CPLUSPLUS
      symbol_type (int tok, double v, location_type l)
        : super_type (token_kind_type (tok), std::move (v), std::move (l))
#else
      symbol_type (int tok, const double& v, const location_type& l)
        : super_type (token_kind_type (tok), v, l)
#endif
      {}
#if 201103L <= YY_CPLUSPLUS
      symbol_type (int tok, std::int64_t v, location_type l)
        : super_type (token_kind_type (tok), std::move (v), std::move (l))
#else
      symbol_type (int tok, const std::int64_t& v, const location_type& l)
        : super_type (token_kind_type (tok), v, l)
#endif
      {}
#if 201103L <= YY_CPLUSPLUS
      symbol_type (int tok, std::string v, location_type l)
        : super_type (token_kind_type (tok), std::move (v), std::move (l))
#else
      symbol_type (int tok, const std::string& v, const location_type& l)
        : super_type (token_kind_type (tok), v, l)
#endif
      {}
    };

    /// Build a parser object.
    GrammarParser ();
    virtual ~GrammarParser ();

#if 201103L <= YY_CPLUSPLUS
    /// Non copyable.
    GrammarParser (const GrammarParser&) = delete;
    /// Non copyable.
    GrammarParser& operator= (const GrammarParser&) = delete;
#endif

    /// Parse.  An alias for parse ().
    /// \returns  0 iff parsing succeeded.
    int operator() ();

    /// Parse.
    /// \returns  0 iff parsing succeeded.
    virtual int parse ();

#if YYDEBUG
    /// The current debugging stream.
    std::ostream& debug_stream () const YY_ATTRIBUTE_PURE;
    /// Set the current debugging stream.
    void set_debug_stream (std::ostream &);

    /// Type for debugging levels.
    typedef int debug_level_type;
    /// The current debugging level.
    debug_level_type debug_level () const YY_ATTRIBUTE_PURE;
    /// Set the current debugging level.
    void set_debug_level (debug_level_type l);
#endif

    /// Report a syntax error.
    /// \param loc    where the syntax error is found.
    /// \param msg    a description of the syntax error.
    virtual void error (const location_type& loc, const std::string& msg);

    /// Report a syntax error.
    void error (const syntax_error& err);

#if YYDEBUG || 0
    /// The user-facing name of the symbol whose (internal) number is
    /// YYSYMBOL.  No bounds checking.
    static const char *symbol_name (symbol_kind_type yysymbol);
#endif // #if YYDEBUG || 0


    // Implementation of make_symbol for each token kind.
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_YYEOF (location_type l)
      {
        return symbol_type (token::YYEOF, std::move (l));
      }
#else
      static
      symbol_type
      make_YYEOF (const location_type& l)
      {
        return symbol_type (token::YYEOF, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_YYerror (location_type l)
      {
        return symbol_type (token::YYerror, std::move (l));
      }
#else
      static
      symbol_type
      make_YYerror (const location_type& l)
      {
        return symbol_type (token::YYerror, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_YYUNDEF (location_type l)
      {
        return symbol_type (token::YYUNDEF, std::move (l));
      }
#else
      static
      symbol_type
      make_YYUNDEF (const location_type& l)
      {
        return symbol_type (token::YYUNDEF, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_REAL (double v, location_type l)
      {
        return symbol_type (token::REAL, std::move (v), std::move (l));
      }
#else
      static
      symbol_type
      make_REAL (const double& v, const location_type& l)
      {
        return symbol_type (token::REAL, v, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_INT (std::int64_t v, location_type l)
      {
        return symbol_type (token::INT, std::move (v), std::move (l));
      }
#else
      static
      symbol_type
      make_INT (const std::int64_t& v, const location_type& l)
      {
        return symbol_type (token::INT, v, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_NAME (std::string v, location_type l)
      {
        return symbol_type (token::NAME, std::move (v), std::move (l));
      }
#else
      static
      symbol_type
      make_NAME (const std::string& v, const location_type& l)
      {
        return symbol_type (token::NAME, v, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_STRING (std::string v, location_type l)
      {
        return symbol_type (token::STRING, std::move (v), std::move (l));
      }
#else
      static
      symbol_type
      make_STRING (const std::string& v, const location_type& l)
      {
        return symbol_type (token::STRING, v, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_RBNULL (location_type l)
      {
        return symbol_type (token::RBNULL, std::move (l));
      }
#else
      static
      symbol_type
      make_RBNULL (const location_type& l)
      {
        return symbol_type (token::RBNULL, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_RBTAB (location_type l)
      {
        return symbol_type (token::RBTAB, std::move (l));
      }
#else
      static
      symbol_type
      make_RBTAB (const location_type& l)
      {
        return symbol_type (token::RBTAB, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_FALSE (location_type l)
      {
        return symbol_type (token::FALSE, std::move (l));
      }
#else
      static
      symbol_type
      make_FALSE (const location_type& l)
      {
        return symbol_type (token::FALSE, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_TRUE (location_type l)
      {
        return symbol_type (token::TRUE, std::move (l));
      }
#else
      static
      symbol_type
      make_TRUE (const location_type& l)
      {
        return symbol_type (token::TRUE, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_RBINF (location_type l)
      {
        return symbol_type (token::RBINF, std::move (l));
      }
#else
      static
      symbol_type
      make_RBINF (const location_type& l)
      {
        return symbol_type (token::RBINF, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_FUNCTION (location_type l)
      {
        return symbol_type (token::FUNCTION, std::move (l));
      }
#else
      static
      symbol_type
      make_FUNCTION (const location_type& l)
      {
        return symbol_type (token::FUNCTION, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_PROCEDURE (location_type l)
      {
        return symbol_type (token::PROCEDURE, std::move (l));
      }
#else
      static
      symbol_type
      make_PROCEDURE (const location_type& l)
      {
        return symbol_type (token::PROCEDURE, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_CLASS (location_type l)
      {
        return symbol_type (token::CLASS, std::move (l));
      }
#else
      static
      symbol_type
      make_CLASS (const location_type& l)
      {
        return symbol_type (token::CLASS, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_FOR (location_type l)
      {
        return symbol_type (token::FOR, std::move (l));
      }
#else
      static
      symbol_type
      make_FOR (const location_type& l)
      {
        return symbol_type (token::FOR, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_IN (location_type l)
      {
        return symbol_type (token::IN, std::move (l));
      }
#else
      static
      symbol_type
      make_IN (const location_type& l)
      {
        return symbol_type (token::IN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_IF (location_type l)
      {
        return symbol_type (token::IF, std::move (l));
      }
#else
      static
      symbol_type
      make_IF (const location_type& l)
      {
        return symbol_type (token::IF, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_ELSE (location_type l)
      {
        return symbol_type (token::ELSE, std::move (l));
      }
#else
      static
      symbol_type
      make_ELSE (const location_type& l)
      {
        return symbol_type (token::ELSE, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_WHILE (location_type l)
      {
        return symbol_type (token::WHILE, std::move (l));
      }
#else
      static
      symbol_type
      make_WHILE (const location_type& l)
      {
        return symbol_type (token::WHILE, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_NEXT (location_type l)
      {
        return symbol_type (token::NEXT, std::move (l));
      }
#else
      static
      symbol_type
      make_NEXT (const location_type& l)
      {
        return symbol_type (token::NEXT, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_BREAK (location_type l)
      {
        return symbol_type (token::BREAK, std::move (l));
      }
#else
      static
      symbol_type
      make_BREAK (const location_type& l)
      {
        return symbol_type (token::BREAK, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_RETURN (location_type l)
      {
        return symbol_type (token::RETURN, std::move (l));
      }
#else
      static
      symbol_type
      make_RETURN (const location_type& l)
      {
        return symbol_type (token::RETURN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_MOD_CONST (location_type l)
      {
        return symbol_type (token::MOD_CONST, std::move (l));
      }
#else
      static
      symbol_type
      make_MOD_CONST (const location_type& l)
      {
        return symbol_type (token::MOD_CONST, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_MOD_DYNAMIC (location_type l)
      {
        return symbol_type (token::MOD_DYNAMIC, std::move (l));
      }
#else
      static
      symbol_type
      make_MOD_DYNAMIC (const location_type& l)
      {
        return symbol_type (token::MOD_DYNAMIC, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_MOD_STOCHASTIC (location_type l)
      {
        return symbol_type (token::MOD_STOCHASTIC, std::move (l));
      }
#else
      static
      symbol_type
      make_MOD_STOCHASTIC (const location_type& l)
      {
        return symbol_type (token::MOD_STOCHASTIC, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_MOD_DETERMINISTIC (location_type l)
      {
        return symbol_type (token::MOD_DETERMINISTIC, std::move (l));
      }
#else
      static
      symbol_type
      make_MOD_DETERMINISTIC (const location_type& l)
      {
        return symbol_type (token::MOD_DETERMINISTIC, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_PROTECTED (location_type l)
      {
        return symbol_type (token::PROTECTED, std::move (l));
      }
#else
      static
      symbol_type
      make_PROTECTED (const location_type& l)
      {
        return symbol_type (token::PROTECTED, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_ARROW_ASSIGN (location_type l)
      {
        return symbol_type (token::ARROW_ASSIGN, std::move (l));
      }
#else
      static
      symbol_type
      make_ARROW_ASSIGN (const location_type& l)
      {
        return symbol_type (token::ARROW_ASSIGN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_TILDE_ASSIGN (location_type l)
      {
        return symbol_type (token::TILDE_ASSIGN, std::move (l));
      }
#else
      static
      symbol_type
      make_TILDE_ASSIGN (const location_type& l)
      {
        return symbol_type (token::TILDE_ASSIGN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_EQUATION_ASSIGN (location_type l)
      {
        return symbol_type (token::EQUATION_ASSIGN, std::move (l));
      }
#else
      static
      symbol_type
      make_EQUATION_ASSIGN (const location_type& l)
      {
        return symbol_type (token::EQUATION_ASSIGN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_WORKSPACE_ASSIGN (location_type l)
      {
        return symbol_type (token::WORKSPACE_ASSIGN, std::move (l));
      }
#else
      static
      symbol_type
      make_WORKSPACE_ASSIGN (const location_type& l)
      {
        return symbol_type (token::WORKSPACE_ASSIGN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_REFERENCE_ASSIGN (location_type l)
      {
        return symbol_type (token::REFERENCE_ASSIGN, std::move (l));
      }
#else
      static
      symbol_type
      make_REFERENCE_ASSIGN (const location_type& l)
      {
        return symbol_type (token::REFERENCE_ASSIGN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_ADDITION_ASSIGN (location_type l)
      {
        return symbol_type (token::ADDITION_ASSIGN, std::move (l));
      }
#else
      static
      symbol_type
      make_ADDITION_ASSIGN (const location_type& l)
      {
        return symbol_type (token::ADDITION_ASSIGN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_SUBTRACTION_ASSIGN (location_type l)
      {
        return symbol_type (token::SUBTRACTION_ASSIGN, std::move (l));
      }
#else
      static
      symbol_type
      make_SUBTRACTION_ASSIGN (const location_type& l)
      {
        return symbol_type (token::SUBTRACTION_ASSIGN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_MULTIPLICATION_ASSIGN (location_type l)
      {
        return symbol_type (token::MULTIPLICATION_ASSIGN, std::move (l));
      }
#else
      static
      symbol_type
      make_MULTIPLICATION_ASSIGN (const location_type& l)
      {
        return symbol_type (token::MULTIPLICATION_ASSIGN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_DIVISION_ASSIGN (location_type l)
      {
        return symbol_type (token::DIVISION_ASSIGN, std::move (l));
      }
#else
      static
      symbol_type
      make_DIVISION_ASSIGN (const location_type& l)
      {
        return symbol_type (token::DIVISION_ASSIGN, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_DECREMENT (location_type l)
      {
        return symbol_type (token::DECREMENT, std::move (l));
      }
#else
      static
      symbol_type
      make_DECREMENT (const location_type& l)
      {
        return symbol_type (token::DECREMENT, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_INCREMENT (location_type l)
      {
        return symbol_type (token::INCREMENT, std::move (l));
      }
#else
      static
      symbol_type
      make_INCREMENT (const location_type& l)
      {
        return symbol_type (token::INCREMENT, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_EQUAL (location_type l)
      {
        return symbol_type (token::EQUAL, std::move (l));
      }
#else
      static
      symbol_type
      make_EQUAL (const location_type& l)
      {
        return symbol_type (token::EQUAL, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_AND (location_type l)
      {
        return symbol_type (token::AND, std::move (l));
      }
#else
      static
      symbol_type
      make_AND (const location_type& l)
      {
        return symbol_type (token::AND, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_OR (location_type l)
      {
        return symbol_type (token::OR, std::move (l));
      }
#else
      static
      symbol_type
      make_OR (const location_type& l)
      {
        return symbol_type (token::OR, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_AND2 (location_type l)
      {
        return symbol_type (token::AND2, std::move (l));
      }
#else
      static
      symbol_type
      make_AND2 (const location_type& l)
      {
        return symbol_type (token::AND2, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_OR2 (location_type l)
      {
        return symbol_type (token::OR2, std::move (l));
      }
#else
      static
      symbol_type
      make_OR2 (const location_type& l)
      {
        return symbol_type (token::OR2, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_GT (location_type l)
      {
        return symbol_type (token::GT, std::move (l));
      }
#else
      static
      symbol_type
      make_GT (const location_type& l)
      {
        return symbol_type (token::GT, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_GE (location_type l)
      {
        return symbol_type (token::GE, std::move (l));
      }
#else
      static
      symbol_type
      make_GE (const location_type& l)
      {
        return symbol_type (token::GE, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_LT (location_type l)
      {
        return symbol_type (token::LT, std::move (l));
      }
#else
      static
      symbol_type
      make_LT (const location_type& l)
      {
        return symbol_type (token::LT, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_LE (location_type l)
      {
        return symbol_type (token::LE, std::move (l));
      }
#else
      static
      symbol_type
      make_LE (const location_type& l)
      {
        return symbol_type (token::LE, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_EQ (location_type l)
      {
        return symbol_type (token::EQ, std::move (l));
      }
#else
      static
      symbol_type
      make_EQ (const location_type& l)
      {
        return symbol_type (token::EQ, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_NE (location_type l)
      {
        return symbol_type (token::NE, std::move (l));
      }
#else
      static
      symbol_type
      make_NE (const location_type& l)
      {
        return symbol_type (token::NE, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_PIPE (location_type l)
      {
        return symbol_type (token::PIPE, std::move (l));
      }
#else
      static
      symbol_type
      make_PIPE (const location_type& l)
      {
        return symbol_type (token::PIPE, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_PIPE_PLACEHOLDER (location_type l)
      {
        return symbol_type (token::PIPE_PLACEHOLDER, std::move (l));
      }
#else
      static
      symbol_type
      make_PIPE_PLACEHOLDER (const location_type& l)
      {
        return symbol_type (token::PIPE_PLACEHOLDER, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_END_OF_INPUT (location_type l)
      {
        return symbol_type (token::END_OF_INPUT, std::move (l));
      }
#else
      static
      symbol_type
      make_END_OF_INPUT (const location_type& l)
      {
        return symbol_type (token::END_OF_INPUT, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_UNOT (location_type l)
      {
        return symbol_type (token::UNOT, std::move (l));
      }
#else
      static
      symbol_type
      make_UNOT (const location_type& l)
      {
        return symbol_type (token::UNOT, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_UMINUS (location_type l)
      {
        return symbol_type (token::UMINUS, std::move (l));
      }
#else
      static
      symbol_type
      make_UMINUS (const location_type& l)
      {
        return symbol_type (token::UMINUS, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_UPLUS (location_type l)
      {
        return symbol_type (token::UPLUS, std::move (l));
      }
#else
      static
      symbol_type
      make_UPLUS (const location_type& l)
      {
        return symbol_type (token::UPLUS, l);
      }
#endif
#if 201103L <= YY_CPLUSPLUS
      static
      symbol_type
      make_UAND (location_type l)
      {
        return symbol_type (token::UAND, std::move (l));
      }
#else
      static
      symbol_type
      make_UAND (const location_type& l)
      {
        return symbol_type (token::UAND, l);
      }
#endif


  private:
#if YY_CPLUSPLUS < 201103L
    /// Non copyable.
    GrammarParser (const GrammarParser&);
    /// Non copyable.
    GrammarParser& operator= (const GrammarParser&);
#endif


    /// Stored state numbers (used for stacks).
    typedef short state_type;

    /// Compute post-reduction state.
    /// \param yystate   the current state
    /// \param yysym     the nonterminal to push on the stack
    static state_type yy_lr_goto_state_ (state_type yystate, int yysym);

    /// Whether the given \c yypact_ value indicates a defaulted state.
    /// \param yyvalue   the value to check
    static bool yy_pact_value_is_default_ (int yyvalue) YY_NOEXCEPT;

    /// Whether the given \c yytable_ value indicates a syntax error.
    /// \param yyvalue   the value to check
    static bool yy_table_value_is_error_ (int yyvalue) YY_NOEXCEPT;

    static const short yypact_ninf_;
    static const signed char yytable_ninf_;

    /// Convert a scanner token kind \a t to a symbol kind.
    /// In theory \a t should be a token_kind_type, but character literals
    /// are valid, yet not members of the token_kind_type enum.
    static symbol_kind_type yytranslate_ (int t) YY_NOEXCEPT;

#if YYDEBUG || 0
    /// For a symbol, its name in clear.
    static const char* const yytname_[];
#endif // #if YYDEBUG || 0


    // Tables.
    // YYPACT[STATE-NUM] -- Index in YYTABLE of the portion describing
    // STATE-NUM.
    static const short yypact_[];

    // YYDEFACT[STATE-NUM] -- Default reduction number in state STATE-NUM.
    // Performed when YYTABLE does not specify something else to do.  Zero
    // means the default is an error.
    static const unsigned char yydefact_[];

    // YYPGOTO[NTERM-NUM].
    static const short yypgoto_[];

    // YYDEFGOTO[NTERM-NUM].
    static const short yydefgoto_[];

    // YYTABLE[YYPACT[STATE-NUM]] -- What to do in state STATE-NUM.  If
    // positive, shift that token.  If negative, reduce the rule whose
    // number is the opposite.  If YYTABLE_NINF, syntax error.
    static const short yytable_[];

    static const short yycheck_[];

    // YYSTOS[STATE-NUM] -- The symbol kind of the accessing symbol of
    // state STATE-NUM.
    static const signed char yystos_[];

    // YYR1[RULE-NUM] -- Symbol kind of the left-hand side of rule RULE-NUM.
    static const signed char yyr1_[];

    // YYR2[RULE-NUM] -- Number of symbols on the right-hand side of rule RULE-NUM.
    static const signed char yyr2_[];


#if YYDEBUG
    // YYRLINE[YYN] -- Source line where rule number YYN was defined.
    static const short yyrline_[];
    /// Report on the debug stream that the rule \a r is going to be reduced.
    virtual void yy_reduce_print_ (int r) const;
    /// Print the state stack on the debug stream.
    virtual void yy_stack_print_ () const;

    /// Debugging level.
    int yydebug_;
    /// Debug stream.
    std::ostream* yycdebug_;

    /// \brief Display a symbol kind, value and location.
    /// \param yyo    The output stream.
    /// \param yysym  The symbol.
    template <typename Base>
    void yy_print_ (std::ostream& yyo, const basic_symbol<Base>& yysym) const;
#endif

    /// \brief Reclaim the memory associated to a symbol.
    /// \param yymsg     Why this token is reclaimed.
    ///                  If null, print nothing.
    /// \param yysym     The symbol.
    template <typename Base>
    void yy_destroy_ (const char* yymsg, basic_symbol<Base>& yysym) const;

  private:
    /// Type access provider for state based symbols.
    struct by_state
    {
      /// Default constructor.
      by_state () YY_NOEXCEPT;

      /// The symbol kind as needed by the constructor.
      typedef state_type kind_type;

      /// Constructor.
      by_state (kind_type s) YY_NOEXCEPT;

      /// Copy constructor.
      by_state (const by_state& that) YY_NOEXCEPT;

      /// Record that this symbol is empty.
      void clear () YY_NOEXCEPT;

      /// Steal the symbol kind from \a that.
      void move (by_state& that);

      /// The symbol kind (corresponding to \a state).
      /// \a symbol_kind::S_YYEMPTY when empty.
      symbol_kind_type kind () const YY_NOEXCEPT;

      /// The state number used to denote an empty symbol.
      /// We use the initial state, as it does not have a value.
      enum { empty_state = 0 };

      /// The state.
      /// \a empty when empty.
      state_type state;
    };

    /// "Internal" symbol: element of the stack.
    struct stack_symbol_type : basic_symbol<by_state>
    {
      /// Superclass.
      typedef basic_symbol<by_state> super_type;
      /// Construct an empty symbol.
      stack_symbol_type ();
      /// Move or copy construction.
      stack_symbol_type (YY_RVREF (stack_symbol_type) that);
      /// Steal the contents from \a sym to build this.
      stack_symbol_type (state_type s, YY_MOVE_REF (symbol_type) sym);
#if YY_CPLUSPLUS < 201103L
      /// Assignment, needed by push_back by some old implementations.
      /// Moves the contents of that.
      stack_symbol_type& operator= (stack_symbol_type& that);

      /// Assignment, needed by push_back by other implementations.
      /// Needed by some other old implementations.
      stack_symbol_type& operator= (const stack_symbol_type& that);
#endif
    };

    /// A stack with random access from its top.
    template <typename T, typename S = std::vector<T> >
    class stack
    {
    public:
      // Hide our reversed order.
      typedef typename S::iterator iterator;
      typedef typename S::const_iterator const_iterator;
      typedef typename S::size_type size_type;
      typedef typename std::ptrdiff_t index_type;

      stack (size_type n = 200) YY_NOEXCEPT
        : seq_ (n)
      {}

#if 201103L <= YY_CPLUSPLUS
      /// Non copyable.
      stack (const stack&) = delete;
      /// Non copyable.
      stack& operator= (const stack&) = delete;
#endif

      /// Random access.
      ///
      /// Index 0 returns the topmost element.
      const T&
      operator[] (index_type i) const
      {
        return seq_[size_type (size () - 1 - i)];
      }

      /// Random access.
      ///
      /// Index 0 returns the topmost element.
      T&
      operator[] (index_type i)
      {
        return seq_[size_type (size () - 1 - i)];
      }

      /// Steal the contents of \a t.
      ///
      /// Close to move-semantics.
      void
      push (YY_MOVE_REF (T) t)
      {
        seq_.push_back (T ());
        operator[] (0).move (t);
      }

      /// Pop elements from the stack.
      void
      pop (std::ptrdiff_t n = 1) YY_NOEXCEPT
      {
        for (; 0 < n; --n)
          seq_.pop_back ();
      }

      /// Pop all elements from the stack.
      void
      clear () YY_NOEXCEPT
      {
        seq_.clear ();
      }

      /// Number of elements on the stack.
      index_type
      size () const YY_NOEXCEPT
      {
        return index_type (seq_.size ());
      }

      /// Iterator on top of the stack (going downwards).
      const_iterator
      begin () const YY_NOEXCEPT
      {
        return seq_.begin ();
      }

      /// Bottom of the stack.
      const_iterator
      end () const YY_NOEXCEPT
      {
        return seq_.end ();
      }

      /// Present a slice of the top of a stack.
      class slice
      {
      public:
        slice (const stack& stack, index_type range) YY_NOEXCEPT
          : stack_ (stack)
          , range_ (range)
        {}

        const T&
        operator[] (index_type i) const
        {
          return stack_[range_ - i];
        }

      private:
        const stack& stack_;
        index_type range_;
      };

    private:
#if YY_CPLUSPLUS < 201103L
      /// Non copyable.
      stack (const stack&);
      /// Non copyable.
      stack& operator= (const stack&);
#endif
      /// The wrapped container.
      S seq_;
    };


    /// Stack type.
    typedef stack<stack_symbol_type> stack_type;

    /// The stack.
    stack_type yystack_;

    /// Push a new state on the stack.
    /// \param m    a debug message to display
    ///             if null, no trace is output.
    /// \param sym  the symbol
    /// \warning the contents of \a s.value is stolen.
    void yypush_ (const char* m, YY_MOVE_REF (stack_symbol_type) sym);

    /// Push a new look ahead token on the state on the stack.
    /// \param m    a debug message to display
    ///             if null, no trace is output.
    /// \param s    the state
    /// \param sym  the symbol (for its value and location).
    /// \warning the contents of \a sym.value is stolen.
    void yypush_ (const char* m, state_type s, YY_MOVE_REF (symbol_type) sym);

    /// Pop \a n symbols from the stack.
    void yypop_ (int n = 1) YY_NOEXCEPT;

    /// Constants.
    enum
    {
      yylast_ = 1065,     ///< Last index in yytable_.
      yynnts_ = 48,  ///< Number of nonterminal symbols.
      yyfinal_ = 88 ///< Termination state number.
    };



  };


#line 84 "./grammar.y"
} // RevLanguage
#line 2675 "./grammar.tab.h"


// "%code provides" blocks.
#line 100 "./grammar.y"

int yylex(RevLanguage::GrammarParser::value_type* value, RevLanguage::GrammarParser::location_type* location);

// Diagnostics outlive parser-stack entries, as they did with the C parser's global yylloc.
extern RevLanguage::GrammarParser::location_type last_error_location;

#line 2686 "./grammar.tab.h"


#endif // !YY_YY_GRAMMAR_TAB_H_INCLUDED
