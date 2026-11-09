/* A Bison parser, made by GNU Bison 3.8.2.  */

/* Bison implementation for Yacc-like parsers in C

   Copyright (C) 1984, 1989-1990, 2000-2015, 2018-2021 Free Software Foundation,
   Inc.

   This program is free software: you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program.  If not, see <https://www.gnu.org/licenses/>.  */

/* As a special exception, you may create a larger work that contains
   part or all of the Bison parser skeleton and distribute that work
   under terms of your choice, so long as that work isn't itself a
   parser generator using the skeleton or a modified version thereof
   as a parser skeleton.  Alternatively, if you modify or redistribute
   the parser skeleton itself, you may (at your option) remove this
   special exception, which will cause the skeleton and the resulting
   Bison output files to be licensed under the GNU General Public
   License without this special exception.

   This special exception was added by the Free Software Foundation in
   version 2.2 of Bison.  */

/* C LALR(1) parser skeleton written by Richard Stallman, by
   simplifying the original so-called "semantic" parser.  */

/* DO NOT RELY ON FEATURES THAT ARE NOT DOCUMENTED in the manual,
   especially those whose name start with YY_ or yy_.  They are
   private implementation details that can be changed or removed.  */

/* All symbols defined below should begin with yy or YY, to avoid
   infringing on user name space.  This should be done even for local
   variables, as they might otherwise be expanded by user macros.
   There are some unavoidable exceptions within include files to
   define necessary library symbols; they are noted "INFRINGES ON
   USER NAME SPACE" below.  */

/* Identify Bison output, and Bison version.  */
#define YYBISON 30802

/* Bison version string.  */
#define YYBISON_VERSION "3.8.2"

/* Skeleton name.  */
#define YYSKELETON_NAME "yacc.c"

/* Pure parsers.  */
#define YYPURE 0

/* Push parsers.  */
#define YYPUSH 0

/* Pull parsers.  */
#define YYPULL 1




/* First part of user prologue.  */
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

#line 154 "./grammar.tab.c"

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

#include "grammar.tab.h"
/* Symbol kind.  */
enum yysymbol_kind_t
{
  YYSYMBOL_YYEMPTY = -2,
  YYSYMBOL_YYEOF = 0,                      /* "end of file"  */
  YYSYMBOL_YYerror = 1,                    /* error  */
  YYSYMBOL_YYUNDEF = 2,                    /* "invalid token"  */
  YYSYMBOL_REAL = 3,                       /* REAL  */
  YYSYMBOL_INT = 4,                        /* INT  */
  YYSYMBOL_NAME = 5,                       /* NAME  */
  YYSYMBOL_STRING = 6,                     /* STRING  */
  YYSYMBOL_RBNULL = 7,                     /* RBNULL  */
  YYSYMBOL_RBTAB = 8,                      /* RBTAB  */
  YYSYMBOL_FALSE = 9,                      /* FALSE  */
  YYSYMBOL_TRUE = 10,                      /* TRUE  */
  YYSYMBOL_RBINF = 11,                     /* RBINF  */
  YYSYMBOL_FUNCTION = 12,                  /* FUNCTION  */
  YYSYMBOL_PROCEDURE = 13,                 /* PROCEDURE  */
  YYSYMBOL_CLASS = 14,                     /* CLASS  */
  YYSYMBOL_FOR = 15,                       /* FOR  */
  YYSYMBOL_IN = 16,                        /* IN  */
  YYSYMBOL_IF = 17,                        /* IF  */
  YYSYMBOL_ELSE = 18,                      /* ELSE  */
  YYSYMBOL_WHILE = 19,                     /* WHILE  */
  YYSYMBOL_NEXT = 20,                      /* NEXT  */
  YYSYMBOL_BREAK = 21,                     /* BREAK  */
  YYSYMBOL_RETURN = 22,                    /* RETURN  */
  YYSYMBOL_MOD_CONST = 23,                 /* MOD_CONST  */
  YYSYMBOL_MOD_DYNAMIC = 24,               /* MOD_DYNAMIC  */
  YYSYMBOL_MOD_STOCHASTIC = 25,            /* MOD_STOCHASTIC  */
  YYSYMBOL_MOD_DETERMINISTIC = 26,         /* MOD_DETERMINISTIC  */
  YYSYMBOL_PROTECTED = 27,                 /* PROTECTED  */
  YYSYMBOL_ARROW_ASSIGN = 28,              /* ARROW_ASSIGN  */
  YYSYMBOL_TILDE_ASSIGN = 29,              /* TILDE_ASSIGN  */
  YYSYMBOL_EQUATION_ASSIGN = 30,           /* EQUATION_ASSIGN  */
  YYSYMBOL_WORKSPACE_ASSIGN = 31,          /* WORKSPACE_ASSIGN  */
  YYSYMBOL_REFERENCE_ASSIGN = 32,          /* REFERENCE_ASSIGN  */
  YYSYMBOL_ADDITION_ASSIGN = 33,           /* ADDITION_ASSIGN  */
  YYSYMBOL_SUBTRACTION_ASSIGN = 34,        /* SUBTRACTION_ASSIGN  */
  YYSYMBOL_MULTIPLICATION_ASSIGN = 35,     /* MULTIPLICATION_ASSIGN  */
  YYSYMBOL_DIVISION_ASSIGN = 36,           /* DIVISION_ASSIGN  */
  YYSYMBOL_DECREMENT = 37,                 /* DECREMENT  */
  YYSYMBOL_INCREMENT = 38,                 /* INCREMENT  */
  YYSYMBOL_EQUAL = 39,                     /* EQUAL  */
  YYSYMBOL_AND = 40,                       /* AND  */
  YYSYMBOL_OR = 41,                        /* OR  */
  YYSYMBOL_AND2 = 42,                      /* AND2  */
  YYSYMBOL_OR2 = 43,                       /* OR2  */
  YYSYMBOL_GT = 44,                        /* GT  */
  YYSYMBOL_GE = 45,                        /* GE  */
  YYSYMBOL_LT = 46,                        /* LT  */
  YYSYMBOL_LE = 47,                        /* LE  */
  YYSYMBOL_EQ = 48,                        /* EQ  */
  YYSYMBOL_NE = 49,                        /* NE  */
  YYSYMBOL_PIPE = 50,                      /* PIPE  */
  YYSYMBOL_PIPE_PLACEHOLDER = 51,          /* PIPE_PLACEHOLDER  */
  YYSYMBOL_END_OF_INPUT = 52,              /* END_OF_INPUT  */
  YYSYMBOL_53_ = 53,                       /* '?'  */
  YYSYMBOL_UNOT = 54,                      /* UNOT  */
  YYSYMBOL_55_ = 55,                       /* '+'  */
  YYSYMBOL_56_ = 56,                       /* '-'  */
  YYSYMBOL_57_ = 57,                       /* '*'  */
  YYSYMBOL_58_ = 58,                       /* '/'  */
  YYSYMBOL_59_ = 59,                       /* ':'  */
  YYSYMBOL_60_ = 60,                       /* '%'  */
  YYSYMBOL_UMINUS = 61,                    /* UMINUS  */
  YYSYMBOL_UPLUS = 62,                     /* UPLUS  */
  YYSYMBOL_63_ = 63,                       /* '^'  */
  YYSYMBOL_64_ = 64,                       /* '.'  */
  YYSYMBOL_UAND = 65,                      /* UAND  */
  YYSYMBOL_66_ = 66,                       /* '('  */
  YYSYMBOL_67_ = 67,                       /* '['  */
  YYSYMBOL_68_n_ = 68,                     /* '\n'  */
  YYSYMBOL_69_ = 69,                       /* ';'  */
  YYSYMBOL_70_ = 70,                       /* ')'  */
  YYSYMBOL_71_ = 71,                       /* '!'  */
  YYSYMBOL_72_ = 72,                       /* ']'  */
  YYSYMBOL_73_ = 73,                       /* ','  */
  YYSYMBOL_74_ = 74,                       /* '{'  */
  YYSYMBOL_75_ = 75,                       /* '}'  */
  YYSYMBOL_YYACCEPT = 76,                  /* $accept  */
  YYSYMBOL_prog = 77,                      /* prog  */
  YYSYMBOL_expression = 78,                /* expression  */
  YYSYMBOL_arrowAssign = 79,               /* arrowAssign  */
  YYSYMBOL_tildeAssign = 80,               /* tildeAssign  */
  YYSYMBOL_equationAssign = 81,            /* equationAssign  */
  YYSYMBOL_workspaceAssign = 82,           /* workspaceAssign  */
  YYSYMBOL_referenceAssign = 83,           /* referenceAssign  */
  YYSYMBOL_additionAssign = 84,            /* additionAssign  */
  YYSYMBOL_subtractionAssign = 85,         /* subtractionAssign  */
  YYSYMBOL_multiplicationAssign = 86,      /* multiplicationAssign  */
  YYSYMBOL_divisionAssign = 87,            /* divisionAssign  */
  YYSYMBOL_variable = 88,                  /* variable  */
  YYSYMBOL_optElements = 89,               /* optElements  */
  YYSYMBOL_elementList = 90,               /* elementList  */
  YYSYMBOL_fxnCall = 91,                   /* fxnCall  */
  YYSYMBOL_functionCall = 92,              /* functionCall  */
  YYSYMBOL_optArguments = 93,              /* optArguments  */
  YYSYMBOL_argumentList = 94,              /* argumentList  */
  YYSYMBOL_argument = 95,                  /* argument  */
  YYSYMBOL_functionDef = 96,               /* functionDef  */
  YYSYMBOL_procedureDef = 97,              /* procedureDef  */
  YYSYMBOL_optFormals = 98,                /* optFormals  */
  YYSYMBOL_formalList = 99,                /* formalList  */
  YYSYMBOL_formal = 100,                   /* formal  */
  YYSYMBOL_typeSpec = 101,                 /* typeSpec  */
  YYSYMBOL_optDims = 102,                  /* optDims  */
  YYSYMBOL_dimList = 103,                  /* dimList  */
  YYSYMBOL_stmts = 104,                    /* stmts  */
  YYSYMBOL_stmtList = 105,                 /* stmtList  */
  YYSYMBOL_statement = 106,                /* statement  */
  YYSYMBOL_stmt_or_expr = 107,             /* stmt_or_expr  */
  YYSYMBOL_declaration = 108,              /* declaration  */
  YYSYMBOL_memberDefs = 109,               /* memberDefs  */
  YYSYMBOL_memberDef = 110,                /* memberDef  */
  YYSYMBOL_classDef = 111,                 /* classDef  */
  YYSYMBOL_ifStatement = 112,              /* ifStatement  */
  YYSYMBOL_cond = 113,                     /* cond  */
  YYSYMBOL_forStatement = 114,             /* forStatement  */
  YYSYMBOL_forCond = 115,                  /* forCond  */
  YYSYMBOL_whileStatement = 116,           /* whileStatement  */
  YYSYMBOL_nextStatement = 117,            /* nextStatement  */
  YYSYMBOL_breakStatement = 118,           /* breakStatement  */
  YYSYMBOL_returnStatement = 119,          /* returnStatement  */
  YYSYMBOL_identifier = 120,               /* identifier  */
  YYSYMBOL_vector = 121,                   /* vector  */
  YYSYMBOL_vectorList = 122,               /* vectorList  */
  YYSYMBOL_constant = 123                  /* constant  */
};
typedef enum yysymbol_kind_t yysymbol_kind_t;




#ifdef short
# undef short
#endif

/* On compilers that do not define __PTRDIFF_MAX__ etc., make sure
   <limits.h> and (if available) <stdint.h> are included
   so that the code can choose integer types of a good width.  */

#ifndef __PTRDIFF_MAX__
# include <limits.h> /* INFRINGES ON USER NAME SPACE */
# if defined __STDC_VERSION__ && 199901 <= __STDC_VERSION__
#  include <stdint.h> /* INFRINGES ON USER NAME SPACE */
#  define YY_STDINT_H
# endif
#endif

/* Narrow types that promote to a signed type and that can represent a
   signed or unsigned integer of at least N bits.  In tables they can
   save space and decrease cache pressure.  Promoting to a signed type
   helps avoid bugs in integer arithmetic.  */

#ifdef __INT_LEAST8_MAX__
typedef __INT_LEAST8_TYPE__ yytype_int8;
#elif defined YY_STDINT_H
typedef int_least8_t yytype_int8;
#else
typedef signed char yytype_int8;
#endif

#ifdef __INT_LEAST16_MAX__
typedef __INT_LEAST16_TYPE__ yytype_int16;
#elif defined YY_STDINT_H
typedef int_least16_t yytype_int16;
#else
typedef short yytype_int16;
#endif

/* Work around bug in HP-UX 11.23, which defines these macros
   incorrectly for preprocessor constants.  This workaround can likely
   be removed in 2023, as HPE has promised support for HP-UX 11.23
   (aka HP-UX 11i v2) only through the end of 2022; see Table 2 of
   <https://h20195.www2.hpe.com/V2/getpdf.aspx/4AA4-7673ENW.pdf>.  */
#ifdef __hpux
# undef UINT_LEAST8_MAX
# undef UINT_LEAST16_MAX
# define UINT_LEAST8_MAX 255
# define UINT_LEAST16_MAX 65535
#endif

#if defined __UINT_LEAST8_MAX__ && __UINT_LEAST8_MAX__ <= __INT_MAX__
typedef __UINT_LEAST8_TYPE__ yytype_uint8;
#elif (!defined __UINT_LEAST8_MAX__ && defined YY_STDINT_H \
       && UINT_LEAST8_MAX <= INT_MAX)
typedef uint_least8_t yytype_uint8;
#elif !defined __UINT_LEAST8_MAX__ && UCHAR_MAX <= INT_MAX
typedef unsigned char yytype_uint8;
#else
typedef short yytype_uint8;
#endif

#if defined __UINT_LEAST16_MAX__ && __UINT_LEAST16_MAX__ <= __INT_MAX__
typedef __UINT_LEAST16_TYPE__ yytype_uint16;
#elif (!defined __UINT_LEAST16_MAX__ && defined YY_STDINT_H \
       && UINT_LEAST16_MAX <= INT_MAX)
typedef uint_least16_t yytype_uint16;
#elif !defined __UINT_LEAST16_MAX__ && USHRT_MAX <= INT_MAX
typedef unsigned short yytype_uint16;
#else
typedef int yytype_uint16;
#endif

#ifndef YYPTRDIFF_T
# if defined __PTRDIFF_TYPE__ && defined __PTRDIFF_MAX__
#  define YYPTRDIFF_T __PTRDIFF_TYPE__
#  define YYPTRDIFF_MAXIMUM __PTRDIFF_MAX__
# elif defined PTRDIFF_MAX
#  ifndef ptrdiff_t
#   include <stddef.h> /* INFRINGES ON USER NAME SPACE */
#  endif
#  define YYPTRDIFF_T ptrdiff_t
#  define YYPTRDIFF_MAXIMUM PTRDIFF_MAX
# else
#  define YYPTRDIFF_T long
#  define YYPTRDIFF_MAXIMUM LONG_MAX
# endif
#endif

#ifndef YYSIZE_T
# ifdef __SIZE_TYPE__
#  define YYSIZE_T __SIZE_TYPE__
# elif defined size_t
#  define YYSIZE_T size_t
# elif defined __STDC_VERSION__ && 199901 <= __STDC_VERSION__
#  include <stddef.h> /* INFRINGES ON USER NAME SPACE */
#  define YYSIZE_T size_t
# else
#  define YYSIZE_T unsigned
# endif
#endif

#define YYSIZE_MAXIMUM                                  \
  YY_CAST (YYPTRDIFF_T,                                 \
           (YYPTRDIFF_MAXIMUM < YY_CAST (YYSIZE_T, -1)  \
            ? YYPTRDIFF_MAXIMUM                         \
            : YY_CAST (YYSIZE_T, -1)))

#define YYSIZEOF(X) YY_CAST (YYPTRDIFF_T, sizeof (X))


/* Stored state numbers (used for stacks). */
typedef yytype_int16 yy_state_t;

/* State numbers in computations.  */
typedef int yy_state_fast_t;

#ifndef YY_
# if defined YYENABLE_NLS && YYENABLE_NLS
#  if ENABLE_NLS
#   include <libintl.h> /* INFRINGES ON USER NAME SPACE */
#   define YY_(Msgid) dgettext ("bison-runtime", Msgid)
#  endif
# endif
# ifndef YY_
#  define YY_(Msgid) Msgid
# endif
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


#define YY_ASSERT(E) ((void) (0 && (E)))

#if !defined yyoverflow

/* The parser invokes alloca or malloc; define the necessary symbols.  */

# ifdef YYSTACK_USE_ALLOCA
#  if YYSTACK_USE_ALLOCA
#   ifdef __GNUC__
#    define YYSTACK_ALLOC __builtin_alloca
#   elif defined __BUILTIN_VA_ARG_INCR
#    include <alloca.h> /* INFRINGES ON USER NAME SPACE */
#   elif defined _AIX
#    define YYSTACK_ALLOC __alloca
#   elif defined _MSC_VER
#    include <malloc.h> /* INFRINGES ON USER NAME SPACE */
#    define alloca _alloca
#   else
#    define YYSTACK_ALLOC alloca
#    if ! defined _ALLOCA_H && ! defined EXIT_SUCCESS
#     include <stdlib.h> /* INFRINGES ON USER NAME SPACE */
      /* Use EXIT_SUCCESS as a witness for stdlib.h.  */
#     ifndef EXIT_SUCCESS
#      define EXIT_SUCCESS 0
#     endif
#    endif
#   endif
#  endif
# endif

# ifdef YYSTACK_ALLOC
   /* Pacify GCC's 'empty if-body' warning.  */
#  define YYSTACK_FREE(Ptr) do { /* empty */; } while (0)
#  ifndef YYSTACK_ALLOC_MAXIMUM
    /* The OS might guarantee only one guard page at the bottom of the stack,
       and a page size can be as small as 4096 bytes.  So we cannot safely
       invoke alloca (N) if N exceeds 4096.  Use a slightly smaller number
       to allow for a few compiler-allocated temporary stack slots.  */
#   define YYSTACK_ALLOC_MAXIMUM 4032 /* reasonable circa 2006 */
#  endif
# else
#  define YYSTACK_ALLOC YYMALLOC
#  define YYSTACK_FREE YYFREE
#  ifndef YYSTACK_ALLOC_MAXIMUM
#   define YYSTACK_ALLOC_MAXIMUM YYSIZE_MAXIMUM
#  endif
#  if (defined __cplusplus && ! defined EXIT_SUCCESS \
       && ! ((defined YYMALLOC || defined malloc) \
             && (defined YYFREE || defined free)))
#   include <stdlib.h> /* INFRINGES ON USER NAME SPACE */
#   ifndef EXIT_SUCCESS
#    define EXIT_SUCCESS 0
#   endif
#  endif
#  ifndef YYMALLOC
#   define YYMALLOC malloc
#   if ! defined malloc && ! defined EXIT_SUCCESS
void *malloc (YYSIZE_T); /* INFRINGES ON USER NAME SPACE */
#   endif
#  endif
#  ifndef YYFREE
#   define YYFREE free
#   if ! defined free && ! defined EXIT_SUCCESS
void free (void *); /* INFRINGES ON USER NAME SPACE */
#   endif
#  endif
# endif
#endif /* !defined yyoverflow */

#if (! defined yyoverflow \
     && (! defined __cplusplus \
         || (defined YYLTYPE_IS_TRIVIAL && YYLTYPE_IS_TRIVIAL \
             && defined YYSTYPE_IS_TRIVIAL && YYSTYPE_IS_TRIVIAL)))

/* A type that is properly aligned for any stack member.  */
union yyalloc
{
  yy_state_t yyss_alloc;
  YYSTYPE yyvs_alloc;
  YYLTYPE yyls_alloc;
};

/* The size of the maximum gap between one aligned stack and the next.  */
# define YYSTACK_GAP_MAXIMUM (YYSIZEOF (union yyalloc) - 1)

/* The size of an array large to enough to hold all stacks, each with
   N elements.  */
# define YYSTACK_BYTES(N) \
     ((N) * (YYSIZEOF (yy_state_t) + YYSIZEOF (YYSTYPE) \
             + YYSIZEOF (YYLTYPE)) \
      + 2 * YYSTACK_GAP_MAXIMUM)

# define YYCOPY_NEEDED 1

/* Relocate STACK from its old location to the new one.  The
   local variables YYSIZE and YYSTACKSIZE give the old and new number of
   elements in the stack, and YYPTR gives the new location of the
   stack.  Advance YYPTR to a properly aligned location for the next
   stack.  */
# define YYSTACK_RELOCATE(Stack_alloc, Stack)                           \
    do                                                                  \
      {                                                                 \
        YYPTRDIFF_T yynewbytes;                                         \
        YYCOPY (&yyptr->Stack_alloc, Stack, yysize);                    \
        Stack = &yyptr->Stack_alloc;                                    \
        yynewbytes = yystacksize * YYSIZEOF (*Stack) + YYSTACK_GAP_MAXIMUM; \
        yyptr += yynewbytes / YYSIZEOF (*yyptr);                        \
      }                                                                 \
    while (0)

#endif

#if defined YYCOPY_NEEDED && YYCOPY_NEEDED
/* Copy COUNT objects from SRC to DST.  The source and destination do
   not overlap.  */
# ifndef YYCOPY
#  if defined __GNUC__ && 1 < __GNUC__
#   define YYCOPY(Dst, Src, Count) \
      __builtin_memcpy (Dst, Src, YY_CAST (YYSIZE_T, (Count)) * sizeof (*(Src)))
#  else
#   define YYCOPY(Dst, Src, Count)              \
      do                                        \
        {                                       \
          YYPTRDIFF_T yyi;                      \
          for (yyi = 0; yyi < (Count); yyi++)   \
            (Dst)[yyi] = (Src)[yyi];            \
        }                                       \
      while (0)
#  endif
# endif
#endif /* !YYCOPY_NEEDED */

/* YYFINAL -- State number of the termination state.  */
#define YYFINAL  88
/* YYLAST -- Last index in YYTABLE.  */
#define YYLAST   1065

/* YYNTOKENS -- Number of terminals.  */
#define YYNTOKENS  76
/* YYNNTS -- Number of nonterminals.  */
#define YYNNTS  48
/* YYNRULES -- Number of rules.  */
#define YYNRULES  160
/* YYNSTATES -- Number of states.  */
#define YYNSTATES  280

/* YYMAXUTOK -- Last valid token kind.  */
#define YYMAXUTOK   311


/* YYTRANSLATE(TOKEN-NUM) -- Symbol number corresponding to TOKEN-NUM
   as returned by yylex, with out-of-bounds checking.  */
#define YYTRANSLATE(YYX)                                \
  (0 <= (YYX) && (YYX) <= YYMAXUTOK                     \
   ? YY_CAST (yysymbol_kind_t, yytranslate[YYX])        \
   : YYSYMBOL_YYUNDEF)

/* YYTRANSLATE[TOKEN-NUM] -- Symbol number corresponding to TOKEN-NUM
   as returned by yylex.  */
static const yytype_int8 yytranslate[] =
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

#if YYDEBUG
/* YYRLINE[YYN] -- Source line where rule number YYN was defined.  */
static const yytype_int16 yyrline[] =
{
       0,   247,   247,   254,   261,   269,   277,   285,   293,   302,
     311,   321,   331,   339,   347,   354,   363,   364,   366,   371,
     375,   380,   385,   390,   396,   401,   406,   411,   417,   424,
     430,   436,   442,   448,   454,   461,   467,   473,   479,   485,
     491,   498,   504,   510,   516,   523,   529,   530,   531,   532,
     533,   535,   536,   537,   538,   540,   542,   546,   557,   568,
     579,   590,   601,   612,   623,   634,   645,   657,   668,   679,
     693,   699,   700,   703,   709,   710,   716,   723,   731,   738,
     748,   761,   762,   765,   771,   779,   787,   798,   809,   824,
     835,   850,   851,   854,   860,   868,   876,   885,   894,   906,
     907,   908,   909,   910,   913,   914,   917,   918,   921,   922,
     931,   932,   938,   944,   945,   951,   954,   955,   956,   957,
     958,   959,   962,   963,   966,   967,   968,   969,   981,   982,
     988,   994,   995,  1001,  1004,  1005,  1006,  1007,  1010,  1022,
    1027,  1034,  1037,  1044,  1051,  1058,  1061,  1064,  1065,  1071,
    1075,  1078,  1084,  1093,  1097,  1101,  1105,  1109,  1113,  1122,
    1126
};
#endif

/** Accessing symbol of state STATE.  */
#define YY_ACCESSING_SYMBOL(State) YY_CAST (yysymbol_kind_t, yystos[State])

#if YYDEBUG || 0
/* The user-facing name of the symbol whose (internal) number is
   YYSYMBOL.  No bounds checking.  */
static const char *yysymbol_name (yysymbol_kind_t yysymbol) YY_ATTRIBUTE_UNUSED;

/* YYTNAME[SYMBOL-NUM] -- String name of the symbol SYMBOL-NUM.
   First, the terminals, then, starting at YYNTOKENS, nonterminals.  */
static const char *const yytname[] =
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

static const char *
yysymbol_name (yysymbol_kind_t yysymbol)
{
  return yytname[yysymbol];
}
#endif

#define YYPACT_NINF (-223)

#define yypact_value_is_default(Yyn) \
  ((Yyn) == YYPACT_NINF)

#define YYTABLE_NINF (-105)

#define yytable_value_is_error(Yyn) \
  ((Yyn) == YYTABLE_NINF)

/* YYPACT[STATE-NUM] -- Index in YYTABLE of the portion describing
   STATE-NUM.  */
static const yytype_int16 yypact[] =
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

/* YYDEFACT[STATE-NUM] -- Default reduction number in state STATE-NUM.
   Performed when YYTABLE does not specify something else to do.  Zero
   means the default is an error.  */
static const yytype_uint8 yydefact[] =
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

/* YYPGOTO[NTERM-NUM].  */
static const yytype_int16 yypgoto[] =
{
    -223,  -223,    62,  -223,  -223,  -223,  -223,  -223,  -223,  -223,
    -223,  -223,    87,   125,   -35,   -17,   159,  -223,  -223,   -33,
     187,   189,  -131,  -223,  -222,  -223,   -15,  -223,   -27,  -223,
    -223,     1,  -223,  -223,  -132,  -223,  -223,   175,  -223,  -223,
    -223,  -223,  -223,  -223,     0,  -223,  -223,  -223
};

/* YYDEFGOTO[NTERM-NUM].  */
static const yytype_int16 yydefgoto[] =
{
       0,    32,    33,    34,    35,    36,    37,    38,    39,    40,
      41,    42,    43,   143,   128,    44,    45,   188,   189,   190,
     261,   262,   197,   198,   199,   200,   131,   132,   138,   209,
      48,   139,    50,   264,   265,    51,    52,    69,    53,    67,
      54,    55,    56,    57,    72,    59,    86,    60
};

/* YYTABLE[YYPACT[STATE-NUM]] -- What to do in state STATE-NUM.  If
   positive, shift that token.  If negative, reduce the rule whose
   number is the opposite.  If YYTABLE_NINF, syntax error.  */
static const yytype_int16 yytable[] =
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

static const yytype_int16 yycheck[] =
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

/* YYSTOS[STATE-NUM] -- The symbol kind of the accessing symbol of
   state STATE-NUM.  */
static const yytype_int8 yystos[] =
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

/* YYR1[RULE-NUM] -- Symbol kind of the left-hand side of rule RULE-NUM.  */
static const yytype_int8 yyr1[] =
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

/* YYR2[RULE-NUM] -- Number of symbols on the right-hand side of rule RULE-NUM.  */
static const yytype_int8 yyr2[] =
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


enum { YYENOMEM = -2 };

#define yyerrok         (yyerrstatus = 0)
#define yyclearin       (yychar = YYEMPTY)

#define YYACCEPT        goto yyacceptlab
#define YYABORT         goto yyabortlab
#define YYERROR         goto yyerrorlab
#define YYNOMEM         goto yyexhaustedlab


#define YYRECOVERING()  (!!yyerrstatus)

#define YYBACKUP(Token, Value)                                    \
  do                                                              \
    if (yychar == YYEMPTY)                                        \
      {                                                           \
        yychar = (Token);                                         \
        yylval = (Value);                                         \
        YYPOPSTACK (yylen);                                       \
        yystate = *yyssp;                                         \
        goto yybackup;                                            \
      }                                                           \
    else                                                          \
      {                                                           \
        yyerror (YY_("syntax error: cannot back up")); \
        YYERROR;                                                  \
      }                                                           \
  while (0)

/* Backward compatibility with an undocumented macro.
   Use YYerror or YYUNDEF. */
#define YYERRCODE YYUNDEF

/* YYLLOC_DEFAULT -- Set CURRENT to span from RHS[1] to RHS[N].
   If N is 0, then set CURRENT to the empty location which ends
   the previous symbol: RHS[0] (always defined).  */

#ifndef YYLLOC_DEFAULT
# define YYLLOC_DEFAULT(Current, Rhs, N)                                \
    do                                                                  \
      if (N)                                                            \
        {                                                               \
          (Current).first_line   = YYRHSLOC (Rhs, 1).first_line;        \
          (Current).first_column = YYRHSLOC (Rhs, 1).first_column;      \
          (Current).last_line    = YYRHSLOC (Rhs, N).last_line;         \
          (Current).last_column  = YYRHSLOC (Rhs, N).last_column;       \
        }                                                               \
      else                                                              \
        {                                                               \
          (Current).first_line   = (Current).last_line   =              \
            YYRHSLOC (Rhs, 0).last_line;                                \
          (Current).first_column = (Current).last_column =              \
            YYRHSLOC (Rhs, 0).last_column;                              \
        }                                                               \
    while (0)
#endif

#define YYRHSLOC(Rhs, K) ((Rhs)[K])


/* Enable debugging if requested.  */
#if YYDEBUG

# ifndef YYFPRINTF
#  include <stdio.h> /* INFRINGES ON USER NAME SPACE */
#  define YYFPRINTF fprintf
# endif

# define YYDPRINTF(Args)                        \
do {                                            \
  if (yydebug)                                  \
    YYFPRINTF Args;                             \
} while (0)


/* YYLOCATION_PRINT -- Print the location on the stream.
   This macro was not mandated originally: define only if we know
   we won't break user code: when these are the locations we know.  */

# ifndef YYLOCATION_PRINT

#  if defined YY_LOCATION_PRINT

   /* Temporary convenience wrapper in case some people defined the
      undocumented and private YY_LOCATION_PRINT macros.  */
#   define YYLOCATION_PRINT(File, Loc)  YY_LOCATION_PRINT(File, *(Loc))

#  elif defined YYLTYPE_IS_TRIVIAL && YYLTYPE_IS_TRIVIAL

/* Print *YYLOCP on YYO.  Private, do not rely on its existence. */

YY_ATTRIBUTE_UNUSED
static int
yy_location_print_ (FILE *yyo, YYLTYPE const * const yylocp)
{
  int res = 0;
  int end_col = 0 != yylocp->last_column ? yylocp->last_column - 1 : 0;
  if (0 <= yylocp->first_line)
    {
      res += YYFPRINTF (yyo, "%d", yylocp->first_line);
      if (0 <= yylocp->first_column)
        res += YYFPRINTF (yyo, ".%d", yylocp->first_column);
    }
  if (0 <= yylocp->last_line)
    {
      if (yylocp->first_line < yylocp->last_line)
        {
          res += YYFPRINTF (yyo, "-%d", yylocp->last_line);
          if (0 <= end_col)
            res += YYFPRINTF (yyo, ".%d", end_col);
        }
      else if (0 <= end_col && yylocp->first_column < end_col)
        res += YYFPRINTF (yyo, "-%d", end_col);
    }
  return res;
}

#   define YYLOCATION_PRINT  yy_location_print_

    /* Temporary convenience wrapper in case some people defined the
       undocumented and private YY_LOCATION_PRINT macros.  */
#   define YY_LOCATION_PRINT(File, Loc)  YYLOCATION_PRINT(File, &(Loc))

#  else

#   define YYLOCATION_PRINT(File, Loc) ((void) 0)
    /* Temporary convenience wrapper in case some people defined the
       undocumented and private YY_LOCATION_PRINT macros.  */
#   define YY_LOCATION_PRINT  YYLOCATION_PRINT

#  endif
# endif /* !defined YYLOCATION_PRINT */


# define YY_SYMBOL_PRINT(Title, Kind, Value, Location)                    \
do {                                                                      \
  if (yydebug)                                                            \
    {                                                                     \
      YYFPRINTF (stderr, "%s ", Title);                                   \
      yy_symbol_print (stderr,                                            \
                  Kind, Value, Location); \
      YYFPRINTF (stderr, "\n");                                           \
    }                                                                     \
} while (0)


/*-----------------------------------.
| Print this symbol's value on YYO.  |
`-----------------------------------*/

static void
yy_symbol_value_print (FILE *yyo,
                       yysymbol_kind_t yykind, YYSTYPE const * const yyvaluep, YYLTYPE const * const yylocationp)
{
  FILE *yyoutput = yyo;
  YY_USE (yyoutput);
  YY_USE (yylocationp);
  if (!yyvaluep)
    return;
  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  YY_USE (yykind);
  YY_IGNORE_MAYBE_UNINITIALIZED_END
}


/*---------------------------.
| Print this symbol on YYO.  |
`---------------------------*/

static void
yy_symbol_print (FILE *yyo,
                 yysymbol_kind_t yykind, YYSTYPE const * const yyvaluep, YYLTYPE const * const yylocationp)
{
  YYFPRINTF (yyo, "%s %s (",
             yykind < YYNTOKENS ? "token" : "nterm", yysymbol_name (yykind));

  YYLOCATION_PRINT (yyo, yylocationp);
  YYFPRINTF (yyo, ": ");
  yy_symbol_value_print (yyo, yykind, yyvaluep, yylocationp);
  YYFPRINTF (yyo, ")");
}

/*------------------------------------------------------------------.
| yy_stack_print -- Print the state stack from its BOTTOM up to its |
| TOP (included).                                                   |
`------------------------------------------------------------------*/

static void
yy_stack_print (yy_state_t *yybottom, yy_state_t *yytop)
{
  YYFPRINTF (stderr, "Stack now");
  for (; yybottom <= yytop; yybottom++)
    {
      int yybot = *yybottom;
      YYFPRINTF (stderr, " %d", yybot);
    }
  YYFPRINTF (stderr, "\n");
}

# define YY_STACK_PRINT(Bottom, Top)                            \
do {                                                            \
  if (yydebug)                                                  \
    yy_stack_print ((Bottom), (Top));                           \
} while (0)


/*------------------------------------------------.
| Report that the YYRULE is going to be reduced.  |
`------------------------------------------------*/

static void
yy_reduce_print (yy_state_t *yyssp, YYSTYPE *yyvsp, YYLTYPE *yylsp,
                 int yyrule)
{
  int yylno = yyrline[yyrule];
  int yynrhs = yyr2[yyrule];
  int yyi;
  YYFPRINTF (stderr, "Reducing stack by rule %d (line %d):\n",
             yyrule - 1, yylno);
  /* The symbols being reduced.  */
  for (yyi = 0; yyi < yynrhs; yyi++)
    {
      YYFPRINTF (stderr, "   $%d = ", yyi + 1);
      yy_symbol_print (stderr,
                       YY_ACCESSING_SYMBOL (+yyssp[yyi + 1 - yynrhs]),
                       &yyvsp[(yyi + 1) - (yynrhs)],
                       &(yylsp[(yyi + 1) - (yynrhs)]));
      YYFPRINTF (stderr, "\n");
    }
}

# define YY_REDUCE_PRINT(Rule)          \
do {                                    \
  if (yydebug)                          \
    yy_reduce_print (yyssp, yyvsp, yylsp, Rule); \
} while (0)

/* Nonzero means print parse trace.  It is left uninitialized so that
   multiple parsers can coexist.  */
int yydebug;
#else /* !YYDEBUG */
# define YYDPRINTF(Args) ((void) 0)
# define YY_SYMBOL_PRINT(Title, Kind, Value, Location)
# define YY_STACK_PRINT(Bottom, Top)
# define YY_REDUCE_PRINT(Rule)
#endif /* !YYDEBUG */


/* YYINITDEPTH -- initial size of the parser's stacks.  */
#ifndef YYINITDEPTH
# define YYINITDEPTH 200
#endif

/* YYMAXDEPTH -- maximum size the stacks can grow to (effective only
   if the built-in stack extension method is used).

   Do not make this value too large; the results are undefined if
   YYSTACK_ALLOC_MAXIMUM < YYSTACK_BYTES (YYMAXDEPTH)
   evaluated with infinite-precision integer arithmetic.  */

#ifndef YYMAXDEPTH
# define YYMAXDEPTH 10000
#endif






/*-----------------------------------------------.
| Release the memory associated to this symbol.  |
`-----------------------------------------------*/

static void
yydestruct (const char *yymsg,
            yysymbol_kind_t yykind, YYSTYPE *yyvaluep, YYLTYPE *yylocationp)
{
  YY_USE (yyvaluep);
  YY_USE (yylocationp);
  if (!yymsg)
    yymsg = "Deleting";
  YY_SYMBOL_PRINT (yymsg, yykind, yyvaluep, yylocationp);

  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  switch (yykind)
    {
    case YYSYMBOL_expression: /* expression  */
#line 153 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1457 "./grammar.tab.c"
        break;

    case YYSYMBOL_arrowAssign: /* arrowAssign  */
#line 154 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1463 "./grammar.tab.c"
        break;

    case YYSYMBOL_tildeAssign: /* tildeAssign  */
#line 154 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1469 "./grammar.tab.c"
        break;

    case YYSYMBOL_equationAssign: /* equationAssign  */
#line 154 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1475 "./grammar.tab.c"
        break;

    case YYSYMBOL_workspaceAssign: /* workspaceAssign  */
#line 154 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1481 "./grammar.tab.c"
        break;

    case YYSYMBOL_referenceAssign: /* referenceAssign  */
#line 155 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1487 "./grammar.tab.c"
        break;

    case YYSYMBOL_additionAssign: /* additionAssign  */
#line 156 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1493 "./grammar.tab.c"
        break;

    case YYSYMBOL_subtractionAssign: /* subtractionAssign  */
#line 156 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1499 "./grammar.tab.c"
        break;

    case YYSYMBOL_multiplicationAssign: /* multiplicationAssign  */
#line 156 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1505 "./grammar.tab.c"
        break;

    case YYSYMBOL_divisionAssign: /* divisionAssign  */
#line 156 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1511 "./grammar.tab.c"
        break;

    case YYSYMBOL_variable: /* variable  */
#line 152 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1517 "./grammar.tab.c"
        break;

    case YYSYMBOL_optElements: /* optElements  */
#line 148 "./grammar.y"
            { delete ((*yyvaluep).syntaxElementList); }
#line 1523 "./grammar.tab.c"
        break;

    case YYSYMBOL_elementList: /* elementList  */
#line 148 "./grammar.y"
            { delete ((*yyvaluep).syntaxElementList); }
#line 1529 "./grammar.tab.c"
        break;

    case YYSYMBOL_fxnCall: /* fxnCall  */
#line 152 "./grammar.y"
            { delete (((*yyvaluep).syntaxFunctionCall)); }
#line 1535 "./grammar.tab.c"
        break;

    case YYSYMBOL_functionCall: /* functionCall  */
#line 152 "./grammar.y"
            { delete (((*yyvaluep).syntaxFunctionCall)); }
#line 1541 "./grammar.tab.c"
        break;

    case YYSYMBOL_optArguments: /* optArguments  */
#line 149 "./grammar.y"
            { delete ((*yyvaluep).argumentList); }
#line 1547 "./grammar.tab.c"
        break;

    case YYSYMBOL_argumentList: /* argumentList  */
#line 149 "./grammar.y"
            { delete ((*yyvaluep).argumentList); }
#line 1553 "./grammar.tab.c"
        break;

    case YYSYMBOL_argument: /* argument  */
#line 152 "./grammar.y"
            { delete (((*yyvaluep).syntaxLabeledExpr)); }
#line 1559 "./grammar.tab.c"
        break;

    case YYSYMBOL_functionDef: /* functionDef  */
#line 158 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1565 "./grammar.tab.c"
        break;

    case YYSYMBOL_procedureDef: /* procedureDef  */
#line 158 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1571 "./grammar.tab.c"
        break;

    case YYSYMBOL_optFormals: /* optFormals  */
#line 150 "./grammar.y"
            { delete ((*yyvaluep).formalList); }
#line 1577 "./grammar.tab.c"
        break;

    case YYSYMBOL_formalList: /* formalList  */
#line 150 "./grammar.y"
            { delete ((*yyvaluep).formalList); }
#line 1583 "./grammar.tab.c"
        break;

    case YYSYMBOL_formal: /* formal  */
#line 152 "./grammar.y"
            { delete (((*yyvaluep).syntaxFormal)); }
#line 1589 "./grammar.tab.c"
        break;

    case YYSYMBOL_typeSpec: /* typeSpec  */
#line 151 "./grammar.y"
            { delete (((*yyvaluep).string)); }
#line 1595 "./grammar.tab.c"
        break;

    case YYSYMBOL_optDims: /* optDims  */
#line 151 "./grammar.y"
            { delete (((*yyvaluep).string)); }
#line 1601 "./grammar.tab.c"
        break;

    case YYSYMBOL_dimList: /* dimList  */
#line 151 "./grammar.y"
            { delete (((*yyvaluep).string)); }
#line 1607 "./grammar.tab.c"
        break;

    case YYSYMBOL_stmts: /* stmts  */
#line 148 "./grammar.y"
            { delete ((*yyvaluep).syntaxElementList); }
#line 1613 "./grammar.tab.c"
        break;

    case YYSYMBOL_stmtList: /* stmtList  */
#line 148 "./grammar.y"
            { delete ((*yyvaluep).syntaxElementList); }
#line 1619 "./grammar.tab.c"
        break;

    case YYSYMBOL_statement: /* statement  */
#line 153 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1625 "./grammar.tab.c"
        break;

    case YYSYMBOL_stmt_or_expr: /* stmt_or_expr  */
#line 153 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1631 "./grammar.tab.c"
        break;

    case YYSYMBOL_declaration: /* declaration  */
#line 157 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1637 "./grammar.tab.c"
        break;

    case YYSYMBOL_memberDefs: /* memberDefs  */
#line 148 "./grammar.y"
            { delete ((*yyvaluep).syntaxElementList); }
#line 1643 "./grammar.tab.c"
        break;

    case YYSYMBOL_memberDef: /* memberDef  */
#line 157 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1649 "./grammar.tab.c"
        break;

    case YYSYMBOL_classDef: /* classDef  */
#line 157 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1655 "./grammar.tab.c"
        break;

    case YYSYMBOL_ifStatement: /* ifStatement  */
#line 159 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1661 "./grammar.tab.c"
        break;

    case YYSYMBOL_cond: /* cond  */
#line 160 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1667 "./grammar.tab.c"
        break;

    case YYSYMBOL_forStatement: /* forStatement  */
#line 159 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1673 "./grammar.tab.c"
        break;

    case YYSYMBOL_forCond: /* forCond  */
#line 160 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1679 "./grammar.tab.c"
        break;

    case YYSYMBOL_whileStatement: /* whileStatement  */
#line 159 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1685 "./grammar.tab.c"
        break;

    case YYSYMBOL_nextStatement: /* nextStatement  */
#line 161 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1691 "./grammar.tab.c"
        break;

    case YYSYMBOL_breakStatement: /* breakStatement  */
#line 161 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1697 "./grammar.tab.c"
        break;

    case YYSYMBOL_returnStatement: /* returnStatement  */
#line 160 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1703 "./grammar.tab.c"
        break;

    case YYSYMBOL_identifier: /* identifier  */
#line 151 "./grammar.y"
            { delete (((*yyvaluep).string)); }
#line 1709 "./grammar.tab.c"
        break;

    case YYSYMBOL_vector: /* vector  */
#line 149 "./grammar.y"
            { delete ((*yyvaluep).argumentList); }
#line 1715 "./grammar.tab.c"
        break;

    case YYSYMBOL_vectorList: /* vectorList  */
#line 149 "./grammar.y"
            { delete ((*yyvaluep).argumentList); }
#line 1721 "./grammar.tab.c"
        break;

    case YYSYMBOL_constant: /* constant  */
#line 152 "./grammar.y"
            { delete (((*yyvaluep).syntaxElement)); }
#line 1727 "./grammar.tab.c"
        break;

      default:
        break;
    }
  YY_IGNORE_MAYBE_UNINITIALIZED_END
}


/* Lookahead token kind.  */
int yychar;

/* The semantic value of the lookahead symbol.  */
YYSTYPE yylval;
/* Location data for the lookahead symbol.  */
YYLTYPE yylloc
# if defined YYLTYPE_IS_TRIVIAL && YYLTYPE_IS_TRIVIAL
  = { 1, 1, 1, 1 }
# endif
;
/* Number of syntax errors so far.  */
int yynerrs;




/*----------.
| yyparse.  |
`----------*/

int
yyparse (void)
{
    yy_state_fast_t yystate = 0;
    /* Number of tokens to shift before error messages enabled.  */
    int yyerrstatus = 0;

    /* Refer to the stacks through separate pointers, to allow yyoverflow
       to reallocate them elsewhere.  */

    /* Their size.  */
    YYPTRDIFF_T yystacksize = YYINITDEPTH;

    /* The state stack: array, bottom, top.  */
    yy_state_t yyssa[YYINITDEPTH];
    yy_state_t *yyss = yyssa;
    yy_state_t *yyssp = yyss;

    /* The semantic value stack: array, bottom, top.  */
    YYSTYPE yyvsa[YYINITDEPTH];
    YYSTYPE *yyvs = yyvsa;
    YYSTYPE *yyvsp = yyvs;

    /* The location stack: array, bottom, top.  */
    YYLTYPE yylsa[YYINITDEPTH];
    YYLTYPE *yyls = yylsa;
    YYLTYPE *yylsp = yyls;

  int yyn;
  /* The return value of yyparse.  */
  int yyresult;
  /* Lookahead symbol kind.  */
  yysymbol_kind_t yytoken = YYSYMBOL_YYEMPTY;
  /* The variables used to return semantic value and location from the
     action routines.  */
  YYSTYPE yyval;
  YYLTYPE yyloc;

  /* The locations where the error started and ended.  */
  YYLTYPE yyerror_range[3];



#define YYPOPSTACK(N)   (yyvsp -= (N), yyssp -= (N), yylsp -= (N))

  /* The number of symbols on the RHS of the reduced rule.
     Keep to zero when no symbol should be popped.  */
  int yylen = 0;

  YYDPRINTF ((stderr, "Starting parse\n"));

  yychar = YYEMPTY; /* Cause a token to be read.  */

  yylsp[0] = yylloc;
  goto yysetstate;


/*------------------------------------------------------------.
| yynewstate -- push a new state, which is found in yystate.  |
`------------------------------------------------------------*/
yynewstate:
  /* In all cases, when you get here, the value and location stacks
     have just been pushed.  So pushing a state here evens the stacks.  */
  yyssp++;


/*--------------------------------------------------------------------.
| yysetstate -- set current state (the top of the stack) to yystate.  |
`--------------------------------------------------------------------*/
yysetstate:
  YYDPRINTF ((stderr, "Entering state %d\n", yystate));
  YY_ASSERT (0 <= yystate && yystate < YYNSTATES);
  YY_IGNORE_USELESS_CAST_BEGIN
  *yyssp = YY_CAST (yy_state_t, yystate);
  YY_IGNORE_USELESS_CAST_END
  YY_STACK_PRINT (yyss, yyssp);

  if (yyss + yystacksize - 1 <= yyssp)
#if !defined yyoverflow && !defined YYSTACK_RELOCATE
    YYNOMEM;
#else
    {
      /* Get the current used size of the three stacks, in elements.  */
      YYPTRDIFF_T yysize = yyssp - yyss + 1;

# if defined yyoverflow
      {
        /* Give user a chance to reallocate the stack.  Use copies of
           these so that the &'s don't force the real ones into
           memory.  */
        yy_state_t *yyss1 = yyss;
        YYSTYPE *yyvs1 = yyvs;
        YYLTYPE *yyls1 = yyls;

        /* Each stack pointer address is followed by the size of the
           data in use in that stack, in bytes.  This used to be a
           conditional around just the two extra args, but that might
           be undefined if yyoverflow is a macro.  */
        yyoverflow (YY_("memory exhausted"),
                    &yyss1, yysize * YYSIZEOF (*yyssp),
                    &yyvs1, yysize * YYSIZEOF (*yyvsp),
                    &yyls1, yysize * YYSIZEOF (*yylsp),
                    &yystacksize);
        yyss = yyss1;
        yyvs = yyvs1;
        yyls = yyls1;
      }
# else /* defined YYSTACK_RELOCATE */
      /* Extend the stack our own way.  */
      if (YYMAXDEPTH <= yystacksize)
        YYNOMEM;
      yystacksize *= 2;
      if (YYMAXDEPTH < yystacksize)
        yystacksize = YYMAXDEPTH;

      {
        yy_state_t *yyss1 = yyss;
        union yyalloc *yyptr =
          YY_CAST (union yyalloc *,
                   YYSTACK_ALLOC (YY_CAST (YYSIZE_T, YYSTACK_BYTES (yystacksize))));
        if (! yyptr)
          YYNOMEM;
        YYSTACK_RELOCATE (yyss_alloc, yyss);
        YYSTACK_RELOCATE (yyvs_alloc, yyvs);
        YYSTACK_RELOCATE (yyls_alloc, yyls);
#  undef YYSTACK_RELOCATE
        if (yyss1 != yyssa)
          YYSTACK_FREE (yyss1);
      }
# endif

      yyssp = yyss + yysize - 1;
      yyvsp = yyvs + yysize - 1;
      yylsp = yyls + yysize - 1;

      YY_IGNORE_USELESS_CAST_BEGIN
      YYDPRINTF ((stderr, "Stack size increased to %ld\n",
                  YY_CAST (long, yystacksize)));
      YY_IGNORE_USELESS_CAST_END

      if (yyss + yystacksize - 1 <= yyssp)
        YYABORT;
    }
#endif /* !defined yyoverflow && !defined YYSTACK_RELOCATE */


  if (yystate == YYFINAL)
    YYACCEPT;

  goto yybackup;


/*-----------.
| yybackup.  |
`-----------*/
yybackup:
  /* Do appropriate processing given the current state.  Read a
     lookahead token if we need one and don't already have one.  */

  /* First try to decide what to do without reference to lookahead token.  */
  yyn = yypact[yystate];
  if (yypact_value_is_default (yyn))
    goto yydefault;

  /* Not known => get a lookahead token if don't already have one.  */

  /* YYCHAR is either empty, or end-of-input, or a valid lookahead.  */
  if (yychar == YYEMPTY)
    {
      YYDPRINTF ((stderr, "Reading a token\n"));
      yychar = yylex ();
    }

  if (yychar <= YYEOF)
    {
      yychar = YYEOF;
      yytoken = YYSYMBOL_YYEOF;
      YYDPRINTF ((stderr, "Now at end of input.\n"));
    }
  else if (yychar == YYerror)
    {
      /* The scanner already issued an error message, process directly
         to error recovery.  But do not keep the error token as
         lookahead, it is too special and may lead us to an endless
         loop in error recovery. */
      yychar = YYUNDEF;
      yytoken = YYSYMBOL_YYerror;
      yyerror_range[1] = yylloc;
      goto yyerrlab1;
    }
  else
    {
      yytoken = YYTRANSLATE (yychar);
      YY_SYMBOL_PRINT ("Next token is", yytoken, &yylval, &yylloc);
    }

  /* If the proper action on seeing token YYTOKEN is to reduce or to
     detect an error, take that action.  */
  yyn += yytoken;
  if (yyn < 0 || YYLAST < yyn || yycheck[yyn] != yytoken)
    goto yydefault;
  yyn = yytable[yyn];
  if (yyn <= 0)
    {
      if (yytable_value_is_error (yyn))
        goto yyerrlab;
      yyn = -yyn;
      goto yyreduce;
    }

  /* Count tokens shifted since error; after three, turn off error
     status.  */
  if (yyerrstatus)
    yyerrstatus--;

  /* Shift the lookahead token.  */
  YY_SYMBOL_PRINT ("Shifting", yytoken, &yylval, &yylloc);
  yystate = yyn;
  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  *++yyvsp = yylval;
  YY_IGNORE_MAYBE_UNINITIALIZED_END
  *++yylsp = yylloc;

  /* Discard the shifted token.  */
  yychar = YYEMPTY;
  goto yynewstate;


/*-----------------------------------------------------------.
| yydefault -- do the default action for the current state.  |
`-----------------------------------------------------------*/
yydefault:
  yyn = yydefact[yystate];
  if (yyn == 0)
    goto yyerrlab;
  goto yyreduce;


/*-----------------------------.
| yyreduce -- do a reduction.  |
`-----------------------------*/
yyreduce:
  /* yyn is the number of a rule to reduce with.  */
  yylen = yyr2[yyn];

  /* If YYLEN is nonzero, implement the default value of the action:
     '$$ = $1'.

     Otherwise, the following line sets YYVAL to garbage.
     This behavior is undocumented and Bison
     users should not rely upon it.  Assigning to YYVAL
     unconditionally makes the parser a bit smaller, and it avoids a
     GCC warning that YYVAL may be used uninitialized.  */
  yyval = yyvsp[1-yylen];

  /* Default location. */
  YYLLOC_DEFAULT (yyloc, (yylsp - yylen), yylen);
  yyerror_range[1] = yyloc;
  YY_REDUCE_PRINT (yyn);
  switch (yyn)
    {
  case 2: /* prog: END_OF_INPUT  */
#line 248 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison encountered end_of_input; ignored\n");
#endif
                    return 0;
                }
#line 2027 "./grammar.tab.c"
    break;

  case 3: /* prog: '\n'  */
#line 255 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison encountered newline; ignored\n");
#endif
                    return 0;
                }
#line 2038 "./grammar.tab.c"
    break;

  case 4: /* prog: stmt_or_expr '\n'  */
#line 262 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute statement or expression\n");
#endif
                    std::unique_ptr<SyntaxElement> root(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    return parser.execute(std::move(root), executionEnvironment);
                }
#line 2050 "./grammar.tab.c"
    break;

  case 5: /* prog: stmt_or_expr ';'  */
#line 270 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute statement or expression\n");
#endif
                    std::unique_ptr<SyntaxElement> root(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    return parser.execute(std::move(root), executionEnvironment);
                }
#line 2062 "./grammar.tab.c"
    break;

  case 6: /* prog: declaration '\n'  */
#line 278 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute declaration\n");
#endif
                    std::unique_ptr<SyntaxElement> root(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    return parser.execute(std::move(root), executionEnvironment);
                }
#line 2074 "./grammar.tab.c"
    break;

  case 7: /* prog: declaration ';'  */
#line 286 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to execute declaration\n");
#endif
                    std::unique_ptr<SyntaxElement> root(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    return parser.execute(std::move(root), executionEnvironment);
                }
#line 2086 "./grammar.tab.c"
    break;

  case 8: /* prog: '?' identifier '\n'  */
#line 294 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    int rv =  parser.help(*(yyvsp[-1].string));
                    delete (yyvsp[-1].string);
                    return rv;
                }
#line 2099 "./grammar.tab.c"
    break;

  case 9: /* prog: '?' identifier ';'  */
#line 303 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    int rv =  parser.help(*(yyvsp[-1].string));
                    delete (yyvsp[-1].string);
                    return rv;
                }
#line 2112 "./grammar.tab.c"
    break;

  case 10: /* prog: '?' identifier '.' identifier '\n'  */
#line 312 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for symbol\n");
#endif
                    int rv =  parser.help(*(yyvsp[-3].string), *(yyvsp[-1].string));
                    delete (yyvsp[-3].string);
                    delete (yyvsp[-1].string);
                    return rv;
                }
#line 2126 "./grammar.tab.c"
    break;

  case 11: /* prog: '?' identifier '.' identifier ';'  */
#line 322 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                printf("Bison trying to get help for symbol\n");
#endif
                int rv =  parser.help(*(yyvsp[-3].string), *(yyvsp[-1].string));
                delete (yyvsp[-3].string);
                delete (yyvsp[-1].string);
                return rv;
                }
#line 2140 "./grammar.tab.c"
    break;

  case 12: /* prog: '?' functionCall '\n'  */
#line 332 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for function call\n");
#endif
                    std::unique_ptr<SyntaxFunctionCall> root(std::exchange((yyvsp[-1].syntaxFunctionCall), nullptr));
                    return parser.help(root.get());
                }
#line 2152 "./grammar.tab.c"
    break;

  case 13: /* prog: '?' functionCall ';'  */
#line 340 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison trying to get help for function call\n");
#endif
                    std::unique_ptr<SyntaxFunctionCall> root(std::exchange((yyvsp[-1].syntaxFunctionCall), nullptr));
                    return parser.help(root.get());
                }
#line 2164 "./grammar.tab.c"
    break;

  case 14: /* prog: error '\n'  */
#line 348 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison error when reading line %d position %d to line %d position %d\n", (yyloc).first_line, (yyloc).first_column, (yyloc).last_line, (yyloc).last_column);
#endif
                    YYABORT;
                }
#line 2175 "./grammar.tab.c"
    break;

  case 15: /* prog: error ';'  */
#line 355 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Bison error when reading line %d position %d to line %d position %d\n", (yyloc).first_line, (yyloc).first_column, (yyloc).last_line, (yyloc).last_column);
#endif
                    YYABORT;
                }
#line 2186 "./grammar.tab.c"
    break;

  case 16: /* expression: constant  */
#line 363 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2192 "./grammar.tab.c"
    break;

  case 17: /* expression: PIPE_PLACEHOLDER  */
#line 364 "./grammar.y"
                                            { (yyval.syntaxElement) = new SyntaxPipePlaceholder(); }
#line 2198 "./grammar.tab.c"
    break;

  case 18: /* expression: vector  */
#line 366 "./grammar.y"
                                            {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxLabeledExpr>>> args(std::exchange((yyvsp[0].argumentList), nullptr));
                    (yyval.syntaxElement) = new SyntaxFunctionCall("v", std::move(*args));
                }
#line 2207 "./grammar.tab.c"
    break;

  case 19: /* expression: '(' expression ')'  */
#line 371 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[-1].syntaxElement); }
#line 2213 "./grammar.tab.c"
    break;

  case 20: /* expression: '-' expression  */
#line 376 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxUnaryExpr(SyntaxUnaryExpr::UMinus, std::move(child));
                }
#line 2222 "./grammar.tab.c"
    break;

  case 21: /* expression: '+' expression  */
#line 381 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxUnaryExpr(SyntaxUnaryExpr::UPlus, std::move(child));
                }
#line 2231 "./grammar.tab.c"
    break;

  case 22: /* expression: '!' expression  */
#line 386 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxUnaryExpr(SyntaxUnaryExpr::UNot, std::move(child));
                }
#line 2240 "./grammar.tab.c"
    break;

  case 23: /* expression: AND expression  */
#line 391 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxUnaryExpr(SyntaxUnaryExpr::UAnd, std::move(child));
                }
#line 2249 "./grammar.tab.c"
    break;

  case 24: /* expression: DECREMENT variable  */
#line 397 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxDecrement(std::move(child), false);
                }
#line 2258 "./grammar.tab.c"
    break;

  case 25: /* expression: variable DECREMENT  */
#line 402 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxDecrement(std::move(child), true);
                }
#line 2267 "./grammar.tab.c"
    break;

  case 26: /* expression: INCREMENT variable  */
#line 407 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxIncrement(std::move(child), false);
                }
#line 2276 "./grammar.tab.c"
    break;

  case 27: /* expression: variable INCREMENT  */
#line 412 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> child(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxIncrement(std::move(child), true);
                }
#line 2285 "./grammar.tab.c"
    break;

  case 28: /* expression: expression ':' expression  */
#line 418 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Range, std::move(lhs), std::move(rhs));
                }
#line 2295 "./grammar.tab.c"
    break;

  case 29: /* expression: expression '+' expression  */
#line 425 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Add, std::move(lhs), std::move(rhs));
                }
#line 2305 "./grammar.tab.c"
    break;

  case 30: /* expression: expression '-' expression  */
#line 431 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Sub, std::move(lhs), std::move(rhs));
                }
#line 2315 "./grammar.tab.c"
    break;

  case 31: /* expression: expression '*' expression  */
#line 437 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Mul, std::move(lhs), std::move(rhs));
                }
#line 2325 "./grammar.tab.c"
    break;

  case 32: /* expression: expression '/' expression  */
#line 443 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Div, std::move(lhs), std::move(rhs));
                }
#line 2335 "./grammar.tab.c"
    break;

  case 33: /* expression: expression '^' expression  */
#line 449 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Exp, std::move(lhs), std::move(rhs));
                }
#line 2345 "./grammar.tab.c"
    break;

  case 34: /* expression: expression '%' expression  */
#line 455 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Mod, std::move(lhs), std::move(rhs));
                }
#line 2355 "./grammar.tab.c"
    break;

  case 35: /* expression: expression LT expression  */
#line 462 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Lt, std::move(lhs), std::move(rhs));
                }
#line 2365 "./grammar.tab.c"
    break;

  case 36: /* expression: expression LE expression  */
#line 468 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Le, std::move(lhs), std::move(rhs));
                }
#line 2375 "./grammar.tab.c"
    break;

  case 37: /* expression: expression EQ expression  */
#line 474 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Eq, std::move(lhs), std::move(rhs));
                }
#line 2385 "./grammar.tab.c"
    break;

  case 38: /* expression: expression NE expression  */
#line 480 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Ne, std::move(lhs), std::move(rhs));
                }
#line 2395 "./grammar.tab.c"
    break;

  case 39: /* expression: expression GE expression  */
#line 486 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Ge, std::move(lhs), std::move(rhs));
                }
#line 2405 "./grammar.tab.c"
    break;

  case 40: /* expression: expression GT expression  */
#line 492 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Gt, std::move(lhs), std::move(rhs));
                }
#line 2415 "./grammar.tab.c"
    break;

  case 41: /* expression: expression AND expression  */
#line 499 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::And, std::move(lhs), std::move(rhs));
                }
#line 2425 "./grammar.tab.c"
    break;

  case 42: /* expression: expression OR expression  */
#line 505 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Or, std::move(lhs), std::move(rhs));
                }
#line 2435 "./grammar.tab.c"
    break;

  case 43: /* expression: expression AND2 expression  */
#line 511 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::And2, std::move(lhs), std::move(rhs));
                }
#line 2445 "./grammar.tab.c"
    break;

  case 44: /* expression: expression OR2 expression  */
#line 517 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxBinaryExpr(SyntaxBinaryExpr::Or2, std::move(lhs), std::move(rhs));
                }
#line 2455 "./grammar.tab.c"
    break;

  case 45: /* expression: expression PIPE expression  */
#line 523 "./grammar.y"
                                            {
                    std::unique_ptr<SyntaxElement> arg(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxElement> call(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = xxpipe(std::move(arg), std::move(call)).release();
                }
#line 2465 "./grammar.tab.c"
    break;

  case 46: /* expression: arrowAssign  */
#line 529 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2471 "./grammar.tab.c"
    break;

  case 47: /* expression: equationAssign  */
#line 530 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2477 "./grammar.tab.c"
    break;

  case 48: /* expression: tildeAssign  */
#line 531 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2483 "./grammar.tab.c"
    break;

  case 49: /* expression: workspaceAssign  */
#line 532 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2489 "./grammar.tab.c"
    break;

  case 50: /* expression: referenceAssign  */
#line 533 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2495 "./grammar.tab.c"
    break;

  case 51: /* expression: additionAssign  */
#line 535 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2501 "./grammar.tab.c"
    break;

  case 52: /* expression: subtractionAssign  */
#line 536 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2507 "./grammar.tab.c"
    break;

  case 53: /* expression: multiplicationAssign  */
#line 537 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2513 "./grammar.tab.c"
    break;

  case 54: /* expression: divisionAssign  */
#line 538 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2519 "./grammar.tab.c"
    break;

  case 55: /* expression: functionCall  */
#line 540 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxFunctionCall); }
#line 2525 "./grammar.tab.c"
    break;

  case 56: /* expression: variable  */
#line 542 "./grammar.y"
                                            { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 2531 "./grammar.tab.c"
    break;

  case 57: /* arrowAssign: expression ARROW_ASSIGN expression  */
#line 547 "./grammar.y"
                    { 
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting arrow assignment (ARROW_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                        (yyval.syntaxElement) = new SyntaxConstantAssignment(std::move(lhs), std::move(rhs));
                    }
#line 2544 "./grammar.tab.c"
    break;

  case 58: /* tildeAssign: expression TILDE_ASSIGN expression  */
#line 558 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting tilde assignment (TILDE_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                        (yyval.syntaxElement) = new SyntaxStochasticAssignment(std::move(lhs), std::move(rhs));
                    }
#line 2557 "./grammar.tab.c"
    break;

  case 59: /* equationAssign: expression EQUATION_ASSIGN expression  */
#line 569 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting equation assignment (EQUATION_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                        (yyval.syntaxElement) = new SyntaxDeterministicAssignment(std::move(lhs), std::move(rhs)); 
                    }
#line 2570 "./grammar.tab.c"
    break;

  case 60: /* workspaceAssign: expression EQUAL expression  */
#line 580 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting workspace assignment (WORKSPACE_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                        (yyval.syntaxElement) = new SyntaxWorkspaceVariableAssignment(std::move(lhs), std::move(rhs));
                    }
#line 2583 "./grammar.tab.c"
    break;

  case 61: /* referenceAssign: expression REFERENCE_ASSIGN expression  */
#line 591 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting reference assignment (REFERENCE_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                        (yyval.syntaxElement) = new SyntaxReferenceAssignment(std::move(lhs), std::move(rhs));
                    }
#line 2596 "./grammar.tab.c"
    break;

  case 62: /* additionAssign: expression ADDITION_ASSIGN expression  */
#line 602 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting addition assignment (ADDITION_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                        (yyval.syntaxElement) = new SyntaxAdditionAssignment(std::move(lhs), std::move(rhs)); 
                    }
#line 2609 "./grammar.tab.c"
    break;

  case 63: /* subtractionAssign: expression SUBTRACTION_ASSIGN expression  */
#line 613 "./grammar.y"
                        {
#ifdef DEBUG_BISON_FLEX
                            printf("Parser inserting subtraction assignment (SUBTRACTION_ASSIGN) in syntax tree\n");
#endif
                            std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                            std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                            (yyval.syntaxElement) = new SyntaxSubtractionAssignment(std::move(lhs), std::move(rhs)); 
                        }
#line 2622 "./grammar.tab.c"
    break;

  case 64: /* multiplicationAssign: expression MULTIPLICATION_ASSIGN expression  */
#line 624 "./grammar.y"
                            {
#ifdef DEBUG_BISON_FLEX
                                printf("Parser inserting multiplication assignment (MULTIPLICATION_ASSIGN) in syntax tree\n");
#endif
                                std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                                std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                                (yyval.syntaxElement) = new SyntaxMultiplicationAssignment(std::move(lhs), std::move(rhs)); 
                            }
#line 2635 "./grammar.tab.c"
    break;

  case 65: /* divisionAssign: expression DIVISION_ASSIGN expression  */
#line 635 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting division assignment (DIVISION_ASSIGN) in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> lhs(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                        std::unique_ptr<SyntaxElement> rhs(std::exchange((yyvsp[0].syntaxElement), nullptr));
                        (yyval.syntaxElement) = new SyntaxDivisionAssignment(std::move(lhs), std::move(rhs)); 
                    }
#line 2648 "./grammar.tab.c"
    break;

  case 66: /* variable: identifier optElements  */
#line 646 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (NAMED_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<std::string> name(std::exchange((yyvsp[-1].string), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> indices(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    std::unique_ptr<SyntaxElement> variable = std::make_unique<SyntaxVariable>(*name);
                    for (auto& index : *indices)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    (yyval.syntaxElement) = variable.release();
                }
#line 2664 "./grammar.tab.c"
    break;

  case 67: /* variable: fxnCall elementList  */
#line 658 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (FUNCTION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable(std::exchange((yyvsp[-1].syntaxFunctionCall), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> indices(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    for (auto& index : *indices)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    (yyval.syntaxElement) = variable.release();
                }
#line 2679 "./grammar.tab.c"
    break;

  case 68: /* variable: '(' expression ')' elementList  */
#line 669 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting variable (EXPRESSION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> variable(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> indices(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    for (auto& index : *indices)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    (yyval.syntaxElement) = variable.release();
                }
#line 2694 "./grammar.tab.c"
    break;

  case 69: /* variable: variable '.' fxnCall elementList  */
#line 680 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting member variable (FUNCTION_VAR) in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> receiver(std::exchange((yyvsp[-3].syntaxElement), nullptr));
                    std::unique_ptr<SyntaxFunctionCall> call(std::exchange((yyvsp[-1].syntaxFunctionCall), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> indices(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    call->setBaseVariable(std::move(receiver));
                    std::unique_ptr<SyntaxElement> variable = std::move(call);
                    for (auto& index : *indices)
                        variable = std::make_unique<SyntaxIndexOperation>(std::move(variable), std::move(index));
                    (yyval.syntaxElement) = variable.release();
                }
#line 2712 "./grammar.tab.c"
    break;

  case 70: /* variable: PIPE_PLACEHOLDER  */
#line 694 "./grammar.y"
                {
                    (yyval.syntaxElement) = new SyntaxPipePlaceholder;
                }
#line 2720 "./grammar.tab.c"
    break;

  case 71: /* optElements: %empty  */
#line 699 "./grammar.y"
                                                { (yyval.syntaxElementList) = new std::list<std::unique_ptr<SyntaxElement>>(); }
#line 2726 "./grammar.tab.c"
    break;

  case 72: /* optElements: elementList  */
#line 700 "./grammar.y"
                                                { (yyval.syntaxElementList) = (yyvsp[0].syntaxElementList); }
#line 2732 "./grammar.tab.c"
    break;

  case 73: /* elementList: '[' expression ']'  */
#line 703 "./grammar.y"
                                                {
                    std::unique_ptr<SyntaxElement> element(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    auto elements = std::make_unique<std::list<std::unique_ptr<SyntaxElement>>>();
                    elements->push_back(std::move(element));
                    (yyval.syntaxElementList) = elements.release();
                }
#line 2743 "./grammar.tab.c"
    break;

  case 74: /* elementList: '[' ']'  */
#line 709 "./grammar.y"
                                                { (yyval.syntaxElementList) = new std::list<std::unique_ptr<SyntaxElement>>(); }
#line 2749 "./grammar.tab.c"
    break;

  case 75: /* elementList: elementList '[' expression ']'  */
#line 710 "./grammar.y"
                                                {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange((yyvsp[-3].syntaxElementList), nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    elements->push_back(std::move(element));
                    (yyval.syntaxElementList) = elements.release();
                }
#line 2760 "./grammar.tab.c"
    break;

  case 76: /* elementList: elementList '[' ']'  */
#line 716 "./grammar.y"
                                                {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange((yyvsp[-2].syntaxElementList), nullptr));
                    elements->push_back(nullptr);
                    (yyval.syntaxElementList) = elements.release();
                }
#line 2770 "./grammar.tab.c"
    break;

  case 77: /* fxnCall: identifier '(' optArguments ')'  */
#line 724 "./grammar.y"
                {
                    std::unique_ptr<std::string> name(std::exchange((yyvsp[-3].string), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxLabeledExpr>>> args(std::exchange((yyvsp[-1].argumentList), nullptr));
                    (yyval.syntaxFunctionCall) = new SyntaxFunctionCall(*name, std::move(*args));
                }
#line 2780 "./grammar.tab.c"
    break;

  case 78: /* functionCall: fxnCall  */
#line 732 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting function call in syntax tree\n");
#endif
                        (yyval.syntaxFunctionCall) = (yyvsp[0].syntaxFunctionCall);
                    }
#line 2791 "./grammar.tab.c"
    break;

  case 79: /* functionCall: variable '.' fxnCall  */
#line 739 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting member call in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> receiver(std::exchange((yyvsp[-2].syntaxElement), nullptr));
                        std::unique_ptr<SyntaxFunctionCall> call(std::exchange((yyvsp[0].syntaxFunctionCall), nullptr));
                        call->setBaseVariable(std::move(receiver));
                        (yyval.syntaxFunctionCall) = call.release();
                    }
#line 2805 "./grammar.tab.c"
    break;

  case 80: /* functionCall: functionCall '.' fxnCall  */
#line 749 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting member call in syntax tree\n");
#endif
                        std::unique_ptr<SyntaxElement> receiver(std::exchange((yyvsp[-2].syntaxFunctionCall), nullptr));
                        std::unique_ptr<SyntaxFunctionCall> call(std::exchange((yyvsp[0].syntaxFunctionCall), nullptr));
                        call->setBaseVariable(std::move(receiver));
                        (yyval.syntaxFunctionCall) = call.release();
                    }
#line 2819 "./grammar.tab.c"
    break;

  case 81: /* optArguments: %empty  */
#line 761 "./grammar.y"
                                            { (yyval.argumentList) = new std::list<std::unique_ptr<SyntaxLabeledExpr>>(); }
#line 2825 "./grammar.tab.c"
    break;

  case 82: /* optArguments: argumentList  */
#line 762 "./grammar.y"
                                            { (yyval.argumentList) = (yyvsp[0].argumentList); }
#line 2831 "./grammar.tab.c"
    break;

  case 83: /* argumentList: argument  */
#line 765 "./grammar.y"
                                                {
                    std::unique_ptr<SyntaxLabeledExpr> argument(std::exchange((yyvsp[0].syntaxLabeledExpr), nullptr));
                    auto args = std::make_unique<std::list<std::unique_ptr<SyntaxLabeledExpr>>>();
                    args->push_back(std::move(argument));
                    (yyval.argumentList) = args.release();
                }
#line 2842 "./grammar.tab.c"
    break;

  case 84: /* argumentList: argumentList ',' argument  */
#line 771 "./grammar.y"
                                                {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxLabeledExpr>>> args(std::exchange((yyvsp[-2].argumentList), nullptr));
                    std::unique_ptr<SyntaxLabeledExpr> argument(std::exchange((yyvsp[0].syntaxLabeledExpr), nullptr));
                    args->push_back(std::move(argument));
                    (yyval.argumentList) = args.release();
                }
#line 2853 "./grammar.tab.c"
    break;

  case 85: /* argument: expression  */
#line 780 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting unlabeled argument in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxLabeledExpr) = new SyntaxLabeledExpr("", std::move(expression));
                }
#line 2865 "./grammar.tab.c"
    break;

  case 86: /* argument: identifier EQUAL expression  */
#line 788 "./grammar.y"
                { 
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting labeled argument in syntax tree\n");
#endif
                    std::unique_ptr<std::string> label(std::exchange((yyvsp[-2].string), nullptr));
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxLabeledExpr) = new SyntaxLabeledExpr(*label, std::move(expression));
                }
#line 2878 "./grammar.tab.c"
    break;

  case 87: /* functionDef: FUNCTION identifier '(' optFormals ')' stmts  */
#line 799 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting function definition in syntax tree\n");
#endif
                    std::unique_ptr<std::string> name(std::exchange((yyvsp[-4].string), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> formals(std::exchange((yyvsp[-2].formalList), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    (yyval.syntaxElement) = new SyntaxFunctionDef("", *name, std::move(*formals), std::move(*stmts));
                }
#line 2892 "./grammar.tab.c"
    break;

  case 88: /* functionDef: FUNCTION identifier optDims identifier '(' optFormals ')' stmts  */
#line 810 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting typed function definition in syntax tree\n");
#endif
                    std::unique_ptr<std::string> type(std::exchange((yyvsp[-6].string), nullptr));
                    std::unique_ptr<std::string> dims(std::exchange((yyvsp[-5].string), nullptr));
                    std::unique_ptr<std::string> name(std::exchange((yyvsp[-4].string), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> formals(std::exchange((yyvsp[-2].formalList), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    type->append(*dims);
                    (yyval.syntaxElement) = new SyntaxFunctionDef(*type, *name, std::move(*formals), std::move(*stmts));
                }
#line 2909 "./grammar.tab.c"
    break;

  case 89: /* procedureDef: PROCEDURE identifier '(' optFormals ')' stmts  */
#line 825 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting procedure definition in syntax tree\n");
#endif
                    std::unique_ptr<std::string> name(std::exchange((yyvsp[-4].string), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> formals(std::exchange((yyvsp[-2].formalList), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    (yyval.syntaxElement) = new SyntaxFunctionDef("", *name, std::move(*formals), std::move(*stmts), true);
                }
#line 2923 "./grammar.tab.c"
    break;

  case 90: /* procedureDef: PROCEDURE identifier optDims identifier '(' optFormals ')' stmts  */
#line 836 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Parser inserting typed procedure definition in syntax tree\n");
#endif
                    std::unique_ptr<std::string> type(std::exchange((yyvsp[-6].string), nullptr));
                    std::unique_ptr<std::string> dims(std::exchange((yyvsp[-5].string), nullptr));
                    std::unique_ptr<std::string> name(std::exchange((yyvsp[-4].string), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> formals(std::exchange((yyvsp[-2].formalList), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    type->append(*dims);
                    (yyval.syntaxElement) = new SyntaxFunctionDef(*type, *name, std::move(*formals), std::move(*stmts), true);
                }
#line 2940 "./grammar.tab.c"
    break;

  case 91: /* optFormals: %empty  */
#line 850 "./grammar.y"
                                        { (yyval.formalList) = new std::list<std::unique_ptr<SyntaxFormal>>(); }
#line 2946 "./grammar.tab.c"
    break;

  case 92: /* optFormals: formalList  */
#line 851 "./grammar.y"
                                        { (yyval.formalList) = (yyvsp[0].formalList); }
#line 2952 "./grammar.tab.c"
    break;

  case 93: /* formalList: formal  */
#line 854 "./grammar.y"
                                        {
                    std::unique_ptr<SyntaxFormal> element(std::exchange((yyvsp[0].syntaxFormal), nullptr));
                    auto elements = std::make_unique<std::list<std::unique_ptr<SyntaxFormal>>>();
                    elements->push_back(std::move(element));
                    (yyval.formalList) = elements.release();
                }
#line 2963 "./grammar.tab.c"
    break;

  case 94: /* formalList: formalList ',' formal  */
#line 860 "./grammar.y"
                                        {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxFormal>>> elements(std::exchange((yyvsp[-2].formalList), nullptr));
                    std::unique_ptr<SyntaxFormal> element(std::exchange((yyvsp[0].syntaxFormal), nullptr));
                    elements->push_back(std::move(element));
                    (yyval.formalList) = elements.release();
                }
#line 2974 "./grammar.tab.c"
    break;

  case 95: /* formal: identifier  */
#line 869 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting labeled formal argument without default in syntax tree\n");
#endif
                    (yyval.syntaxFormal) = new SyntaxFormal(*(yyvsp[0].string), nullptr );
                    delete (yyvsp[0].string);
                }
#line 2986 "./grammar.tab.c"
    break;

  case 96: /* formal: identifier EQUAL expression  */
#line 877 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting labeled formal argument with default in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> default_value(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxFormal) = new SyntaxFormal(*(yyvsp[-2].string), std::move(default_value));
                    delete (yyvsp[-2].string);
                }
#line 2999 "./grammar.tab.c"
    break;

  case 97: /* formal: typeSpec identifier  */
#line 886 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting typed labeled formal argument without default in syntax tree\n");
#endif
                    (yyval.syntaxFormal) = new SyntaxFormal(*(yyvsp[-1].string), *(yyvsp[0].string), nullptr);
                    delete (yyvsp[-1].string);
                    delete (yyvsp[0].string);
                }
#line 3012 "./grammar.tab.c"
    break;

  case 98: /* formal: typeSpec identifier EQUAL expression  */
#line 895 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                    printf("Inserting typed labeled formal argument with default in syntax tree\n");
#endif
                    std::unique_ptr<SyntaxElement> default_value(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxFormal) = new SyntaxFormal(*(yyvsp[-3].string), *(yyvsp[-2].string), std::move(default_value));
                    delete (yyvsp[-3].string);
                    delete (yyvsp[-2].string);
                }
#line 3026 "./grammar.tab.c"
    break;

  case 99: /* typeSpec: identifier optDims  */
#line 906 "./grammar.y"
                                                        { (yyvsp[-1].string)->append(*((yyvsp[0].string))); delete (yyvsp[0].string); (yyval.string) = (yyvsp[-1].string); }
#line 3032 "./grammar.tab.c"
    break;

  case 100: /* typeSpec: MOD_CONST identifier optDims  */
#line 907 "./grammar.y"
                                                        { (yyvsp[-1].string)->append(*((yyvsp[0].string))); (yyvsp[-1].string)->insert(0, "const ");           delete (yyvsp[0].string); (yyval.string) = (yyvsp[-1].string); }
#line 3038 "./grammar.tab.c"
    break;

  case 101: /* typeSpec: MOD_DYNAMIC identifier optDims  */
#line 908 "./grammar.y"
                                                        { (yyvsp[-1].string)->append(*((yyvsp[0].string))); (yyvsp[-1].string)->insert(0, "dynamic ");         delete (yyvsp[0].string); (yyval.string) = (yyvsp[-1].string); }
#line 3044 "./grammar.tab.c"
    break;

  case 102: /* typeSpec: MOD_STOCHASTIC identifier optDims  */
#line 909 "./grammar.y"
                                                        { (yyvsp[-1].string)->append(*((yyvsp[0].string))); (yyvsp[-1].string)->insert(0, "stochastic ");      delete (yyvsp[0].string); (yyval.string) = (yyvsp[-1].string); }
#line 3050 "./grammar.tab.c"
    break;

  case 103: /* typeSpec: MOD_DETERMINISTIC identifier optDims  */
#line 910 "./grammar.y"
                                                        { (yyvsp[-1].string)->append(*((yyvsp[0].string))); (yyvsp[-1].string)->insert(0, "deterministic ");   delete (yyvsp[0].string); (yyval.string) = (yyvsp[-1].string); }
#line 3056 "./grammar.tab.c"
    break;

  case 104: /* optDims: %empty  */
#line 913 "./grammar.y"
                                            { (yyval.string) = new std::string(""); }
#line 3062 "./grammar.tab.c"
    break;

  case 105: /* optDims: dimList  */
#line 914 "./grammar.y"
                                            { (yyval.string) = (yyvsp[0].string); }
#line 3068 "./grammar.tab.c"
    break;

  case 106: /* dimList: '[' ']'  */
#line 917 "./grammar.y"
                                            { (yyval.string) = new std::string("[]"); }
#line 3074 "./grammar.tab.c"
    break;

  case 107: /* dimList: dimList '[' ']'  */
#line 918 "./grammar.y"
                                            { (yyvsp[-2].string)->append("[]"); (yyval.string) = (yyvsp[-2].string); }
#line 3080 "./grammar.tab.c"
    break;

  case 108: /* stmts: '{' stmtList '}'  */
#line 921 "./grammar.y"
                                                { (yyval.syntaxElementList) = (yyvsp[-1].syntaxElementList); }
#line 3086 "./grammar.tab.c"
    break;

  case 109: /* stmts: stmt_or_expr  */
#line 923 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> statement(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    auto stmts = std::make_unique<std::list<std::unique_ptr<SyntaxElement>>>();
                    stmts->push_back(std::move(statement));
                    (yyval.syntaxElementList) = stmts.release();
                }
#line 3097 "./grammar.tab.c"
    break;

  case 110: /* stmtList: %empty  */
#line 931 "./grammar.y"
                                            { (yyval.syntaxElementList) = new std::list<std::unique_ptr<SyntaxElement>>(); }
#line 3103 "./grammar.tab.c"
    break;

  case 111: /* stmtList: stmt_or_expr  */
#line 932 "./grammar.y"
                                            {
                    std::unique_ptr<SyntaxElement> element(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    auto elements = std::make_unique<std::list<std::unique_ptr<SyntaxElement>>>();
                    elements->push_back(std::move(element));
                    (yyval.syntaxElementList) = elements.release();
                }
#line 3114 "./grammar.tab.c"
    break;

  case 112: /* stmtList: stmtList ';' stmt_or_expr  */
#line 938 "./grammar.y"
                                            {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange((yyvsp[-2].syntaxElementList), nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    elements->push_back(std::move(element));
                    (yyval.syntaxElementList) = elements.release();
                }
#line 3125 "./grammar.tab.c"
    break;

  case 113: /* stmtList: stmtList ';'  */
#line 944 "./grammar.y"
                                            { (yyval.syntaxElementList) = (yyvsp[-1].syntaxElementList); }
#line 3131 "./grammar.tab.c"
    break;

  case 114: /* stmtList: stmtList '\n' stmt_or_expr  */
#line 945 "./grammar.y"
                                            {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange((yyvsp[-2].syntaxElementList), nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    elements->push_back(std::move(element));
                    (yyval.syntaxElementList) = elements.release();
                }
#line 3142 "./grammar.tab.c"
    break;

  case 115: /* stmtList: stmtList '\n'  */
#line 951 "./grammar.y"
                                            { (yyval.syntaxElementList) = (yyvsp[-1].syntaxElementList); }
#line 3148 "./grammar.tab.c"
    break;

  case 116: /* statement: ifStatement  */
#line 954 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3154 "./grammar.tab.c"
    break;

  case 117: /* statement: forStatement  */
#line 955 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3160 "./grammar.tab.c"
    break;

  case 118: /* statement: whileStatement  */
#line 956 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3166 "./grammar.tab.c"
    break;

  case 119: /* statement: nextStatement  */
#line 957 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3172 "./grammar.tab.c"
    break;

  case 120: /* statement: breakStatement  */
#line 958 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3178 "./grammar.tab.c"
    break;

  case 121: /* statement: returnStatement  */
#line 959 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3184 "./grammar.tab.c"
    break;

  case 122: /* stmt_or_expr: statement  */
#line 962 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3190 "./grammar.tab.c"
    break;

  case 123: /* stmt_or_expr: expression  */
#line 963 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3196 "./grammar.tab.c"
    break;

  case 124: /* declaration: classDef  */
#line 966 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3202 "./grammar.tab.c"
    break;

  case 125: /* declaration: functionDef  */
#line 967 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3208 "./grammar.tab.c"
    break;

  case 126: /* declaration: procedureDef  */
#line 968 "./grammar.y"
                                        { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3214 "./grammar.tab.c"
    break;

  case 127: /* declaration: identifier optElements identifier  */
#line 970 "./grammar.y"
                    {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting variable declaration in syntax tree\n");
#endif
                        std::unique_ptr<std::string> type(std::exchange((yyvsp[-2].string), nullptr));
                        std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> lengths(std::exchange((yyvsp[-1].syntaxElementList), nullptr));
                        std::unique_ptr<std::string> name(std::exchange((yyvsp[0].string), nullptr));
                        (yyval.syntaxElement) = new SyntaxVariableDecl(*type, std::move(*lengths), *name);
                    }
#line 3228 "./grammar.tab.c"
    break;

  case 128: /* memberDefs: %empty  */
#line 981 "./grammar.y"
                                                { (yyval.syntaxElementList) = new std::list<std::unique_ptr<SyntaxElement>>(); }
#line 3234 "./grammar.tab.c"
    break;

  case 129: /* memberDefs: memberDef  */
#line 982 "./grammar.y"
                                                {
                    std::unique_ptr<SyntaxElement> element(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    auto elements = std::make_unique<std::list<std::unique_ptr<SyntaxElement>>>();
                    elements->push_back(std::move(element));
                    (yyval.syntaxElementList) = elements.release();
                }
#line 3245 "./grammar.tab.c"
    break;

  case 130: /* memberDefs: memberDefs ';' memberDef  */
#line 988 "./grammar.y"
                                                {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange((yyvsp[-2].syntaxElementList), nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    elements->push_back(std::move(element));
                    (yyval.syntaxElementList) = elements.release();
                }
#line 3256 "./grammar.tab.c"
    break;

  case 131: /* memberDefs: memberDefs ';'  */
#line 994 "./grammar.y"
                                                { (yyval.syntaxElementList) = (yyvsp[-1].syntaxElementList); }
#line 3262 "./grammar.tab.c"
    break;

  case 132: /* memberDefs: memberDefs '\n' memberDef  */
#line 995 "./grammar.y"
                                                {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> elements(std::exchange((yyvsp[-2].syntaxElementList), nullptr));
                    std::unique_ptr<SyntaxElement> element(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    elements->push_back(std::move(element));
                    (yyval.syntaxElementList) = elements.release();
                }
#line 3273 "./grammar.tab.c"
    break;

  case 133: /* memberDefs: memberDefs '\n'  */
#line 1001 "./grammar.y"
                                                { (yyval.syntaxElementList) = (yyvsp[-1].syntaxElementList); }
#line 3279 "./grammar.tab.c"
    break;

  case 134: /* memberDef: formal  */
#line 1004 "./grammar.y"
                                    { (yyval.syntaxElement) = (yyvsp[0].syntaxFormal); }
#line 3285 "./grammar.tab.c"
    break;

  case 135: /* memberDef: PROTECTED formal  */
#line 1005 "./grammar.y"
                                    { (yyvsp[0].syntaxFormal)->setIsProtected(); (yyval.syntaxElement) = (yyvsp[0].syntaxFormal); }
#line 3291 "./grammar.tab.c"
    break;

  case 136: /* memberDef: functionDef  */
#line 1006 "./grammar.y"
                                    { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3297 "./grammar.tab.c"
    break;

  case 137: /* memberDef: procedureDef  */
#line 1007 "./grammar.y"
                                    { (yyval.syntaxElement) = (yyvsp[0].syntaxElement); }
#line 3303 "./grammar.tab.c"
    break;

  case 138: /* classDef: CLASS identifier ':' identifier '{' memberDefs '}'  */
#line 1011 "./grammar.y"
                {
#ifdef DEBUG_BISON_FLEX
                printf("Parser inserting class definition (CLASS_DEF) in syntax tree\n");
#endif
                    std::unique_ptr<std::string> name(std::exchange((yyvsp[-5].string), nullptr));
                    std::unique_ptr<std::string> base(std::exchange((yyvsp[-3].string), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> definitions(std::exchange((yyvsp[-1].syntaxElementList), nullptr));
                    (yyval.syntaxElement) = new SyntaxClassDef(*name, *base, std::move(*definitions));
                }
#line 3317 "./grammar.tab.c"
    break;

  case 139: /* ifStatement: IF cond stmts  */
#line 1022 "./grammar.y"
                                            {
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    (yyval.syntaxElement) = new SyntaxStatement(SyntaxStatement::If, std::move(expression), std::move(*stmts));
                }
#line 3327 "./grammar.tab.c"
    break;

  case 140: /* ifStatement: IF cond stmts ELSE stmts  */
#line 1027 "./grammar.y"
                                            {
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[-3].syntaxElement), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange((yyvsp[-2].syntaxElementList), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> else_stmts(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    (yyval.syntaxElement) = new SyntaxStatement(SyntaxStatement::IfElse, std::move(expression), std::move(*stmts), std::move(*else_stmts));
                }
#line 3338 "./grammar.tab.c"
    break;

  case 141: /* cond: '(' expression ')'  */
#line 1034 "./grammar.y"
                                  { (yyval.syntaxElement) = (yyvsp[-1].syntaxElement); }
#line 3344 "./grammar.tab.c"
    break;

  case 142: /* forStatement: FOR forCond stmts  */
#line 1037 "./grammar.y"
                                        {
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    (yyval.syntaxElement) = new SyntaxStatement(SyntaxStatement::For, std::move(expression), std::move(*stmts));
                }
#line 3354 "./grammar.tab.c"
    break;

  case 143: /* forCond: '(' identifier IN expression ')'  */
#line 1044 "./grammar.y"
                                                    {
                    std::unique_ptr<std::string> name(std::exchange((yyvsp[-3].string), nullptr));
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxForLoop(*name, std::move(expression));
                }
#line 3364 "./grammar.tab.c"
    break;

  case 144: /* whileStatement: WHILE cond stmts  */
#line 1051 "./grammar.y"
                                        {
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[-1].syntaxElement), nullptr));
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxElement>>> stmts(std::exchange((yyvsp[0].syntaxElementList), nullptr));
                    (yyval.syntaxElement) = new SyntaxStatement(SyntaxStatement::While, std::move(expression), std::move(*stmts));
                }
#line 3374 "./grammar.tab.c"
    break;

  case 145: /* nextStatement: NEXT  */
#line 1058 "./grammar.y"
                            { (yyval.syntaxElement) = new SyntaxStatement(SyntaxStatement::Next); }
#line 3380 "./grammar.tab.c"
    break;

  case 146: /* breakStatement: BREAK  */
#line 1061 "./grammar.y"
                            { (yyval.syntaxElement) = new SyntaxStatement(SyntaxStatement::Break); }
#line 3386 "./grammar.tab.c"
    break;

  case 147: /* returnStatement: RETURN  */
#line 1064 "./grammar.y"
                                        { (yyval.syntaxElement) = new SyntaxStatement(SyntaxStatement::Return); }
#line 3392 "./grammar.tab.c"
    break;

  case 148: /* returnStatement: RETURN expression  */
#line 1065 "./grammar.y"
                                        {
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    (yyval.syntaxElement) = new SyntaxStatement(SyntaxStatement::Return, std::move(expression));
                }
#line 3401 "./grammar.tab.c"
    break;

  case 149: /* identifier: NAME  */
#line 1071 "./grammar.y"
                        { (yyval.string) = new std::string((yyvsp[0].c_string)); }
#line 3407 "./grammar.tab.c"
    break;

  case 150: /* vector: '[' vectorList ']'  */
#line 1075 "./grammar.y"
                                        { (yyval.argumentList) = (yyvsp[-1].argumentList); }
#line 3413 "./grammar.tab.c"
    break;

  case 151: /* vectorList: vectorList ',' expression  */
#line 1078 "./grammar.y"
                                            {
                    std::unique_ptr<std::list<std::unique_ptr<SyntaxLabeledExpr>>> args(std::exchange((yyvsp[-2].argumentList), nullptr));
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    args->push_back(std::make_unique<SyntaxLabeledExpr>("", std::move(expression)));
                    (yyval.argumentList) = args.release();
                }
#line 3424 "./grammar.tab.c"
    break;

  case 152: /* vectorList: expression  */
#line 1085 "./grammar.y"
                {
                    std::unique_ptr<SyntaxElement> expression(std::exchange((yyvsp[0].syntaxElement), nullptr));
                    auto args = std::make_unique<std::list<std::unique_ptr<SyntaxLabeledExpr>>>();
                    args->push_back(std::make_unique<SyntaxLabeledExpr>("", std::move(expression)));
                    (yyval.argumentList) = args.release();
                }
#line 3435 "./grammar.tab.c"
    break;

  case 153: /* constant: FALSE  */
#line 1094 "./grammar.y"
                {
                    (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<RlBoolean>(false) );
                }
#line 3443 "./grammar.tab.c"
    break;

  case 154: /* constant: TRUE  */
#line 1098 "./grammar.y"
                {
                    (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<RlBoolean>(true) );
                }
#line 3451 "./grammar.tab.c"
    break;

  case 155: /* constant: RBNULL  */
#line 1102 "./grammar.y"
                {
                    (yyval.syntaxElement) = new SyntaxConstant( nullptr );
                }
#line 3459 "./grammar.tab.c"
    break;

  case 156: /* constant: RBTAB  */
#line 1106 "./grammar.y"
                {
                    (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<RlString>("\t") );
                }
#line 3467 "./grammar.tab.c"
    break;

  case 157: /* constant: RBINF  */
#line 1110 "./grammar.y"
                {
                    (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<RealPos>( RbConstants::Double::inf ) );
                }
#line 3475 "./grammar.tab.c"
    break;

  case 158: /* constant: INT  */
#line 1114 "./grammar.y"
                {
                    if ( (yyvsp[0].longIntValue) < 0 ) {
                        (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<Integer>((yyvsp[0].longIntValue)) );
                    }
                    else { 
                        (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<Natural>((yyvsp[0].longIntValue)) );
                    }
                }
#line 3488 "./grammar.tab.c"
    break;

  case 159: /* constant: STRING  */
#line 1123 "./grammar.y"
                {
                    (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<RlString>((yyvsp[0].c_string)) );
                }
#line 3496 "./grammar.tab.c"
    break;

  case 160: /* constant: REAL  */
#line 1127 "./grammar.y"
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
                    
                    if ((yyvsp[0].realValue) >= 0.0 && (yyvsp[0].realValue) <= 1.0) {
                        #ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting RealPos constant in syntax tree \n");
                        #endif
                        (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<Probability>((yyvsp[0].realValue)) );
                    }
                    else if ((yyvsp[0].realValue) >= 0.0) {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting RealPos constant in syntax tree \n");
#endif
                        (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<RealPos>((yyvsp[0].realValue)) );
                    }
                    else {
#ifdef DEBUG_BISON_FLEX
                        printf("Parser inserting Real constant in syntax tree \n");
#endif
                        (yyval.syntaxElement) = new SyntaxConstant( std::make_unique<Real>((yyvsp[0].realValue)) );
                    }
                }
#line 3559 "./grammar.tab.c"
    break;


#line 3563 "./grammar.tab.c"

      default: break;
    }
  /* User semantic actions sometimes alter yychar, and that requires
     that yytoken be updated with the new translation.  We take the
     approach of translating immediately before every use of yytoken.
     One alternative is translating here after every semantic action,
     but that translation would be missed if the semantic action invokes
     YYABORT, YYACCEPT, or YYERROR immediately after altering yychar or
     if it invokes YYBACKUP.  In the case of YYABORT or YYACCEPT, an
     incorrect destructor might then be invoked immediately.  In the
     case of YYERROR or YYBACKUP, subsequent parser actions might lead
     to an incorrect destructor call or verbose syntax error message
     before the lookahead is translated.  */
  YY_SYMBOL_PRINT ("-> $$ =", YY_CAST (yysymbol_kind_t, yyr1[yyn]), &yyval, &yyloc);

  YYPOPSTACK (yylen);
  yylen = 0;

  *++yyvsp = yyval;
  *++yylsp = yyloc;

  /* Now 'shift' the result of the reduction.  Determine what state
     that goes to, based on the state we popped back to and the rule
     number reduced by.  */
  {
    const int yylhs = yyr1[yyn] - YYNTOKENS;
    const int yyi = yypgoto[yylhs] + *yyssp;
    yystate = (0 <= yyi && yyi <= YYLAST && yycheck[yyi] == *yyssp
               ? yytable[yyi]
               : yydefgoto[yylhs]);
  }

  goto yynewstate;


/*--------------------------------------.
| yyerrlab -- here on detecting error.  |
`--------------------------------------*/
yyerrlab:
  /* Make sure we have latest lookahead translation.  See comments at
     user semantic actions for why this is necessary.  */
  yytoken = yychar == YYEMPTY ? YYSYMBOL_YYEMPTY : YYTRANSLATE (yychar);
  /* If not already recovering from an error, report this error.  */
  if (!yyerrstatus)
    {
      ++yynerrs;
      yyerror (YY_("syntax error"));
    }

  yyerror_range[1] = yylloc;
  if (yyerrstatus == 3)
    {
      /* If just tried and failed to reuse lookahead token after an
         error, discard it.  */

      if (yychar <= YYEOF)
        {
          /* Return failure if at end of input.  */
          if (yychar == YYEOF)
            YYABORT;
        }
      else
        {
          yydestruct ("Error: discarding",
                      yytoken, &yylval, &yylloc);
          yychar = YYEMPTY;
        }
    }

  /* Else will try to reuse lookahead token after shifting the error
     token.  */
  goto yyerrlab1;


/*---------------------------------------------------.
| yyerrorlab -- error raised explicitly by YYERROR.  |
`---------------------------------------------------*/
yyerrorlab:
  /* Pacify compilers when the user code never invokes YYERROR and the
     label yyerrorlab therefore never appears in user code.  */
  if (0)
    YYERROR;
  ++yynerrs;

  /* Do not reclaim the symbols of the rule whose action triggered
     this YYERROR.  */
  YYPOPSTACK (yylen);
  yylen = 0;
  YY_STACK_PRINT (yyss, yyssp);
  yystate = *yyssp;
  goto yyerrlab1;


/*-------------------------------------------------------------.
| yyerrlab1 -- common code for both syntax error and YYERROR.  |
`-------------------------------------------------------------*/
yyerrlab1:
  yyerrstatus = 3;      /* Each real token shifted decrements this.  */

  /* Pop stack until we find a state that shifts the error token.  */
  for (;;)
    {
      yyn = yypact[yystate];
      if (!yypact_value_is_default (yyn))
        {
          yyn += YYSYMBOL_YYerror;
          if (0 <= yyn && yyn <= YYLAST && yycheck[yyn] == YYSYMBOL_YYerror)
            {
              yyn = yytable[yyn];
              if (0 < yyn)
                break;
            }
        }

      /* Pop the current state because it cannot handle the error token.  */
      if (yyssp == yyss)
        YYABORT;

      yyerror_range[1] = *yylsp;
      yydestruct ("Error: popping",
                  YY_ACCESSING_SYMBOL (yystate), yyvsp, yylsp);
      YYPOPSTACK (1);
      yystate = *yyssp;
      YY_STACK_PRINT (yyss, yyssp);
    }

  YY_IGNORE_MAYBE_UNINITIALIZED_BEGIN
  *++yyvsp = yylval;
  YY_IGNORE_MAYBE_UNINITIALIZED_END

  yyerror_range[2] = yylloc;
  ++yylsp;
  YYLLOC_DEFAULT (*yylsp, yyerror_range, 2);

  /* Shift the error token.  */
  YY_SYMBOL_PRINT ("Shifting", YY_ACCESSING_SYMBOL (yyn), yyvsp, yylsp);

  yystate = yyn;
  goto yynewstate;


/*-------------------------------------.
| yyacceptlab -- YYACCEPT comes here.  |
`-------------------------------------*/
yyacceptlab:
  yyresult = 0;
  goto yyreturnlab;


/*-----------------------------------.
| yyabortlab -- YYABORT comes here.  |
`-----------------------------------*/
yyabortlab:
  yyresult = 1;
  goto yyreturnlab;


/*-----------------------------------------------------------.
| yyexhaustedlab -- YYNOMEM (memory exhaustion) comes here.  |
`-----------------------------------------------------------*/
yyexhaustedlab:
  yyerror (YY_("memory exhausted"));
  yyresult = 2;
  goto yyreturnlab;


/*----------------------------------------------------------.
| yyreturnlab -- parsing is finished, clean up and return.  |
`----------------------------------------------------------*/
yyreturnlab:
  if (yychar != YYEMPTY)
    {
      /* Make sure we have latest lookahead translation.  See comments at
         user semantic actions for why this is necessary.  */
      yytoken = YYTRANSLATE (yychar);
      yydestruct ("Cleanup: discarding lookahead",
                  yytoken, &yylval, &yylloc);
    }
  /* Do not reclaim the symbols of the rule whose action triggered
     this YYABORT or YYACCEPT.  */
  YYPOPSTACK (yylen);
  YY_STACK_PRINT (yyss, yyssp);
  while (yyssp != yyss)
    {
      yydestruct ("Cleanup: popping",
                  YY_ACCESSING_SYMBOL (+*yyssp), yyvsp, yylsp);
      YYPOPSTACK (1);
    }
#ifndef yyoverflow
  if (yyss != yyssa)
    YYSTACK_FREE (yyss);
#endif

  return yyresult;
}

#line 1187 "./grammar.y"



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
