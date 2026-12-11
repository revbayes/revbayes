#include <memory>
/**
 * @file
 * This file contains the Workspace function that adds types and functions
 * to the global workspace, registering them with the interpreter/compiler
 * during the process.
 *
 * @brief Function registering language objects
 *
 * Instructions
 *
 * This is the central registry of Rev objects. It is a large file and needs
 * to be properly organized to facilitate maintenance. Follow these simple
 * guidelines to ensure that your additions follow the existing structure.
 *
 * 1. All headers are added in groups corresponding to directories in the
 *    revlanguage code base.
 * 2. All objects (types, distributions, and functions) are registered in
 *    groups corresponding to directories in the revlanguage code base.
 * 3. All entries in each group are listed in alphabetical order.
 *
 * Some explanation of the directory structure is provided in the comments
 * in this file. Consult these comments if you are uncertain about where
 * to add your objects in the code.
 */

#include <sstream>
#include <vector>
#include <cstdlib>
#include <cstdio>
#include <string>

/* Files including helper classes */
#include "RbException.h"
#include "RlUserInterface.h"
#include "Workspace.h"

/// Miscellaneous types ///

#include "BinaryAddition.h"                               // for BinaryAddition
#include "BinaryDivision.h"                               // for BinaryDivision
#include "BinaryMultiplication.h"                         // for BinaryMulti...
#include "BinarySubtraction.h"                            // for BinarySubtr...
#include "ConstantNode.h"                                 // for ConstantNode
#include "DagNode.h"                                      // for DagNode
#include "DeterministicNode.h"                            // for Determinist...
#include "DynamicNode.h"                                  // for DynamicNode
#include "EquationFunction.h"                             // for EquationFun...
#include "Func__conversion.h"                             // for Func__conve...
#include "GreaterEqualFunction.h"                         // for GreaterEqua...
#include "GreaterThanFunction.h"                          // for GreaterThan...
#include "IfElseFunction.h"                               // for IfElseFunction
#include "IndirectReferenceFunction.h"                    // for IndirectRef...
#include "LessEqualFunction.h"                            // for LessEqualFu...
#include "LessThanFunction.h"                             // for LessThanFun...
#include "MatrixReal.h"                                   // for MatrixReal
#include "ModelObject.h"                                  // for ModelObject
#include "NotEqualFunction.h"                             // for NotEqualFun...
#include "RbBoolean.h"                                    // for Boolean
#include "RbUtil.h"                                       // for operator*
#include "RbVector.h"                                     // for RbVector
#include "RbVectorImpl.h"                                 // for RbVectorImpl
#include "ReplicateFunction.h"                            // for ReplicateFu...
#include "ReplicateEventsFunction.h"                      // for ReplicateFu...
#include "RevPtr.h"                                       // for RevPtr
#include "RlBranchLengthTree.h"                           // for BranchLengt...
#include "RlConstantNode.h"                               // for ConstantNode
#include "RlDeterministicNode.h"                          // for Determinist...
#include "RlRateGenerator.h"                              // for RateGenerator
#include "RlSiteMixtureModel.h"                               // for MixtureModel
#include "RlTimeTree.h"                                   // for TimeTree
#include "RlTypedFunction.h"                              // for TypedFunction
#include "ScalarMatrixMultiplication.h"                   // for ScalarMatri...
#include "ScalarVectorAddition.h"                         // for ScalarVecto...
#include "ScalarVectorDivision.h"                         // for ScalarVecto...
#include "ScalarVectorMultiplication.h"                   // for ScalarVecto...
#include "ScalarVectorSubtraction.h"                      // for ScalarVecto...
#include "TypeConversionFunction.h"                       // for TypeConvers...
#include "TypedDagNode.h"                                 // for TypedDagNode
#include "TypedFunction.h"                                // for TypedFunction
#include "UnaryMinus.h"                                   // for UnaryMinus
#include "UserFunctionNode.h"                             // for UserFunctio...
#include "VectorAppendElement.h"                          // for VectorAppen...
#include "VectorAppendVector.h"                           // for VectorAppen...
#include "VectorReverse.h"                                // for VectorRever...
#include "VectorScalarDivision.h"                         // for VectorScala...
#include "VectorScalarSubtraction.h"                      // for VectorScala...

/* Base types (in folder "datatypes") */

/* Primitive types (in folder "datatypes/basic") */
#include "Integer.h"
#include "IntegerPos.h"
#include "Natural.h"
#include "Probability.h"
#include "RlBoolean.h"
#include "RlString.h"
#include "Real.h"
#include "RealPos.h"

/* Container types (in folder "datatypes/container") */
#include "ModelVector.h"

/* Evolution types (in folder "datatypes/evolution") */

/* Character state types (in folder "datatypes/evolution/character") */
#include "RlDiscreteCharacterState.h"

/* Character data types (in folder "datatypes/evolution/datamatrix") */

/* Tree types (in folder "datatypes/evolution/trees") */

/* Taxon types (in folder "datatypes/evolution") */

/* Math types (in folder "datatypes/math") */
#include "RlMatrixReal.h"
#include "RlMatrixRealSymmetric.h"
#include "RlSimplex.h"


/// Distributions ///

/* Distribution types (in folder "distributions") */

/* Character evolution models (in folder "distributions/evolution/character") */

/* Argument rules (in folder "functions/argumentrules") */

/* Basic functions (in folder "functions/basic"). */

/* These are core functions for the Rev environment, providing user help
   and other essential services. */

#include "Func_append.h"
#include "Func_appendVector.h"
#include "Func_clear.h"
#include "Func_exists.h"
#include "Func_getNumProcesses.h"
#include "Func_getOption.h"
#include "Func_getwd.h"
#include "Func_help.h"
#include "Func_ifelse.h"
#include "Func_license.h"
#include "Func_listOptions.h"
#include "Func_ls.h"
#include "Func_printSeed.h"
#include "Func_profile.h"
#include "Func_quit.h"
#include "Func_stop.h"
#include "Func_range.h"
#include "Func_replicate.h"
#include "Func_reverse.h"
#include "Func_replicateEvents.h"
#include "Func_seed.h"
#include "Func_seq.h"
#include "Func_setOption.h"
#include "Func_setwd.h"
#include "Func_structure.h"
#include "Func_system.h"
#include "Func_time.h"
#include "Func_type.h"


/* Internal functions (in folder ("functions/internal") */

/* These are functions that are typically not called explicitly but implicitly
   through parsing of a Rev statement. Examples include a statement like '1 + 2',
   which results in the builtin '_add' function being called.

   Exceptions include Func_range and Func_vector, which are both used for implicit
   and explicit calls. They are therefore considered basic functions instead of
   internal functions.

   All internal functions have function calls that start with an underscore character,
   and therefore their class names have two underscore characters. They are typically
   templated. */

#include "Func__add.h"
#include "Func__and.h"
#include "Func__div.h"
#include "Func__eq.h"
#include "Func__ge.h"
#include "Func__gt.h"
#include "Func__le.h"
#include "Func__lt.h"
#include "Func__mult.h"
#include "Func__mod.h"
#include "Func__ne.h"
#include "Func__or.h"
#include "Func__unot.h"
#include "Func__scalarMatrixMult.h"
#include "Func__scalarVectorAdd.h"
#include "Func__scalarVectorDiv.h"
#include "Func__scalarVectorMult.h"
#include "Func__scalarVectorSub.h"
#include "Func__sub.h"
#include "Func__uminus.h"
#include "Func__vectorIndexOperator.h"
#include "Func__simplexIndexOperator.h"
#include "Func__vectorScalarDiv.h"
#include "Func__vectorScalarSub.h"


/* Input/output functions (in folder "functions/io") */
#include "Func_ancestralStateTree.h"
#include "Func_annotateTree.h"
#include "Func_characterMapTree.h"
#include "Func_consensusTree.h"
#include "Func_convertToPhylowood.h"
#include "Func_fileExists.h"
#include "Func_listFiles.h"
#include "Func_loadPlugin.h"
#include "Func_readRegionalFeatures.h"
#include "Func_maxdiff.h"
#include "Func_mapTree.h"
#include "Func_mccTree.h"
#include "Func_module.h"
#include "Func_readAncestralStateTreeTrace.h"
#include "Func_readAncestralStateTrace.h"
#include "Func_readAtlas.h"
#include "Func_readBranchLengthTrees.h"
#include "Func_readCharacterHistory.h"
#include "Func_readDelimitedCharacterData.h"
#include "Func_readCharacterData.h"
#include "Func_readContinuousCharacterData.h"
#include "Func_readDelimitedDataFile.h"
#include "Func_readDiscreteCharacterData.h"
#include "Func_readDistanceMatrix.h"
#include "Func_readMatrix.h"
#include "Func_readRelativeNodeAgeConstraints.h"
#include "Func_readRelativeNodeAgeWeightedConstraints.h"
#include "Func_readStochasticVariableTrace.h"
#include "Func_readTrace.h"
#include "Func_readTrees.h"
#include "Func_readTreeTrace.h"
#include "Func_readVCF.h"
#include "Func_source.h"
#include "Func_summarizeCharacterMaps.h"
#include "Func_TaxonReader.h"
#include "Func_treeTrace.h"
#include "Func_write.h"
#include "Func_writeDelimitedCharacterData.h"
#include "Func_writeFasta.h"
#include "Func_writeNexus.h"
#include "Func_writePhylip.h"


/* Math functions (in folder "functions/math") */
//#include "Func_abs.h"
//#include "Func_ceil.h"
//#include "Func_diagonalMatrix.h"
//#include "Func_exp.h"
//#include "Func_floor.h"
//#include "Func_lnProbability.h"
//#include "Func_hyperbolicTangent.h"
//#include "Func_ln.h"
//#include "Func_log.h"
//#include "Func_max.h"
//#include "Func_mean.h"
//#include "Func_min.h"
//#include "Func_normalize.h"
#include "Func_power.h"
#include "Func_powerVector.h"
//#include "Func_round.h"
//#include "Func_simplex.h"
//#include "Func_simplexFromVector.h"
//#include "Func_sum.h"
//#include "Func_sumPositive.h"
//#include "Func_standardDeviation.h"
//#include "Func_sqrt.h"
//#include "Func_trunc.h"
//#include "Func_variance.h"


/* Statistics functions (in folder "functions/statistics") */
/* These are functions related to statistical distributions */
//#include "Func_discretizeBeta.h"
//#include "Func_discretizeBetaQuadrature.h"
//#include "Func_discretizeGamma.h"
//#include "Func_discretizeGammaQuadrature.h"
//#include "Func_discretizeLognormalQuadrature.h"
//#include "Func_discretizeDistribution.h"
//#include "Func_discretizePositiveDistribution.h"
//#include "Func_dppConcFromMean.h"
//#include "Func_dppMeanFromConc.h"
//#include "Func_fnNormalizedQuantile.h"
//#include "Func_numUniqueInVector.h"
//#include "Func_stirling.h"
//#include "Func_varianceCovarianceMatrix.h"
//#include "Func_decomposedVarianceCovarianceMatrix.h"


/** Initialize global workspace */
void RevLanguage::Workspace::initializeBasicGlobalWorkspace(void)
{

    try
    {
        ///////////////////////////////////////////
        /* Add functions (in "functions" folder) */
        ///////////////////////////////////////////

        /* Basic functions (in folder "functions/basic") */

        // regular functions
        addFunction( std::make_unique<Func_append<Integer>>() );
        addFunction( std::make_unique<Func_append<Real>>() );
        addFunction( std::make_unique<Func_append<Natural>>() );
        addFunction( std::make_unique<Func_append<RealPos>>() );
        addFunction( std::make_unique<Func_append<RlString>>() );
        addFunction( std::make_unique<Func_append<RlBoolean>>() );
        addFunction( std::make_unique<Func_appendVector<Integer>>() );
        addFunction( std::make_unique<Func_appendVector<Real>>() );
        addFunction( std::make_unique<Func_appendVector<Natural>>() );
        addFunction( std::make_unique<Func_appendVector<RealPos>>() );
        addFunction( std::make_unique<Func_appendVector<RlString>>() );
        addFunction( std::make_unique<Func_appendVector<RlBoolean>>() );
        addFunction( std::make_unique<Func_reverse<Integer>>() );
        addFunction( std::make_unique<Func_reverse<Real>>() );
        addFunction( std::make_unique<Func_reverse<Natural>>() );
        addFunction( std::make_unique<Func_reverse<RealPos>>() );
        addFunction( std::make_unique<Func_reverse<Probability>>() );
        addFunction( std::make_unique<Func_reverse<RlString>>() );
        addFunction( std::make_unique<Func_reverse<RlBoolean>>() );
        addFunction( std::make_unique<Func_clear>() );
        addFunction( std::make_unique<Func_exists>() );
        addFunction( std::make_unique<Func_getwd>() );
        addFunction( std::make_unique<Func_getNumProcesses>() );
        addFunction( std::make_unique<Func_getOption>() );
        addFunction( std::make_unique<Func_help>() );
        addFunction( std::make_unique<Func_ifelse<Natural>>() );
        addFunction( std::make_unique<Func_ifelse<Integer>>() );
        addFunction( std::make_unique<Func_ifelse<Real>>() );
        addFunction( std::make_unique<Func_ifelse<RealPos>>() );
        addFunction( std::make_unique<Func_ifelse<RlString>>() );
        addFunction( std::make_unique<Func_license>() );
        addFunction( std::make_unique<Func_listOptions>() );
        addFunction( std::make_unique<Func_ls>() );
        addFunction( std::make_unique<Func_printSeed>() );
        addFunction( std::make_unique<Func_profile>() );
        addFunction( std::make_unique<Func_quit>() );
        addFunction( std::make_unique<Func_stop>() );
        addFunction( std::make_unique<Func_replicate<Integer>>() );
        addFunction( std::make_unique<Func_replicate<Real>>() );
        addFunction( std::make_unique<Func_replicate<Natural>>() );
        addFunction( std::make_unique<Func_replicate<Probability>>() );
        addFunction( std::make_unique<Func_replicate<RealPos>>() );
        addFunction( std::make_unique<Func_replicate<RlString>>() );
        addFunction( std::make_unique<Func_replicate<RlBoolean>>() );
        addFunction( std::make_unique<Func_replicate<SiteMixtureModel>>() );
        addFunction( std::make_unique<Func_seed>() );
        addFunction( std::make_unique<Func_replicateEvents<Real>>() );
        addFunction( std::make_unique<Func_replicateEvents<RealPos>>() );
        addFunction( std::make_unique<Func_replicateEvents<Probability>>() );
        addFunction( std::make_unique<Func_seq<Integer>>() );
        addFunction( std::make_unique<Func_seq<Real>>() );
        addFunction( std::make_unique<Func_setOption>() );
        addFunction( std::make_unique<Func_setwd>() );
        addFunction( std::make_unique<Func_structure>() );
        addFunction( std::make_unique<Func_system>() );
        addFunction( std::make_unique<Func_time>() );
        addFunction( std::make_unique<Func_type>() );

        /* Internal functions (in folder "functions/internal") */
        /* Note: These are functions that are called implicitly, and the name of which, if
         called explicitly, starts with an underscore character. */

        // not templated logical functions
        addFunction( std::make_unique<Func__and>() );
        addFunction( std::make_unique<Func__or>() );
        addFunction( std::make_unique<Func__unot>() );

        // range function (x:y)
        addFunction( std::make_unique<Func_range>() );

        // logical templated functions
        addFunction( std::make_unique<Func__eq<             Integer,          Integer >>() );
        addFunction( std::make_unique<Func__eq<                Real,             Real >>() );
        addFunction( std::make_unique<Func__eq<             Integer,             Real >>() );
        addFunction( std::make_unique<Func__eq<                Real,          Integer >>() );
        addFunction( std::make_unique<Func__eq<           RlBoolean,        RlBoolean >>() );
        addFunction( std::make_unique<Func__eq<            RlString,         RlString >>() );
        addFunction( std::make_unique<Func__eq<             Simplex,          Simplex >>() );
        addFunction( std::make_unique<Func__eq<       RateGenerator,    RateGenerator >>() );
        addFunction( std::make_unique<Func__eq<            TimeTree,         TimeTree >>() );
        addFunction( std::make_unique<Func__eq<    BranchLengthTree, BranchLengthTree >>() );
        addFunction( std::make_unique<Func__eq<DiscreteCharacterState, DiscreteCharacterState >>() );
        addFunction( std::make_unique<Func__ge<             Integer,          Integer >>() );
        addFunction( std::make_unique<Func__ge<                Real,             Real >>() );
        addFunction( std::make_unique<Func__ge<             Integer,             Real >>() );
        addFunction( std::make_unique<Func__ge<                Real,          Integer >>() );
        addFunction( std::make_unique<Func__ge<           RlBoolean,        RlBoolean >>() );
        addFunction( std::make_unique<Func__gt<             Integer,          Integer >>() );
        addFunction( std::make_unique<Func__gt<                Real,             Real >>() );
        addFunction( std::make_unique<Func__gt<           RlBoolean,        RlBoolean >>() );
        addFunction( std::make_unique<Func__le<             Integer,          Integer >>() );
        addFunction( std::make_unique<Func__le<                Real,             Real >>() );
        addFunction( std::make_unique<Func__le<             Integer,             Real >>() );
        addFunction( std::make_unique<Func__le<                Real,          Integer >>() );
        addFunction( std::make_unique<Func__le<           RlBoolean,        RlBoolean >>() );
        addFunction( std::make_unique<Func__lt<             Integer,          Integer >>() );
        addFunction( std::make_unique<Func__lt<                Real,             Real >>() );
        addFunction( std::make_unique<Func__lt<           RlBoolean,        RlBoolean >>() );
        addFunction( std::make_unique<Func__ne<             Integer,          Integer >>() );
        addFunction( std::make_unique<Func__ne<                Real,             Real >>() );
        addFunction( std::make_unique<Func__ne<             Integer,             Real >>() );
        addFunction( std::make_unique<Func__ne<                Real,          Integer >>() );
        addFunction( std::make_unique<Func__ne<           RlBoolean,        RlBoolean >>() );
        addFunction( std::make_unique<Func__ne<            RlString,         RlString >>() );
        addFunction( std::make_unique<Func__ne<       RateGenerator,    RateGenerator >>() );
        addFunction( std::make_unique<Func__ne<             Simplex,          Simplex >>() );
        addFunction( std::make_unique<Func__ne<            TimeTree,         TimeTree >>() );
        addFunction( std::make_unique<Func__ne<    BranchLengthTree, BranchLengthTree >>() );

        // unary minus (e.g. -a)
        addFunction( std::make_unique<Func__uminus<Integer,             Integer>>() );
        addFunction( std::make_unique<Func__uminus<Natural,             Integer>>() );
        addFunction( std::make_unique<Func__uminus<Real,                Real>>() );
        addFunction( std::make_unique<Func__uminus<RealPos,             Real>>() );
        addFunction( std::make_unique<Func__uminus<MatrixReal,          MatrixReal>>() );
        addFunction( std::make_unique<Func__uminus<MatrixRealSymmetric, MatrixRealSymmetric>>() );

        // addition (e.g. a+b )
        addFunction( std::make_unique<Func__add< Natural                , Natural                          , Natural                            >>() );
        addFunction( std::make_unique<Func__add< Integer                , Integer                          , Integer                            >>() );
        addFunction( std::make_unique<Func__add< Real                   , Real                             , Real                               >>() );
        addFunction( std::make_unique<Func__add< RealPos                , RealPos                          , RealPos                            >>() );
        addFunction( std::make_unique<Func__add< RlString               , RlString                         , RlString                           >>() );
        addFunction( std::make_unique<Func__add< RlString               , Real                             , RlString                           >>() );
        addFunction( std::make_unique<Func__add< RlString               , Integer                          , RlString                           >>() );
        addFunction( std::make_unique<Func__add< RlString               , ModelVector<Natural>             , RlString                           >>() );
        addFunction( std::make_unique<Func__add< RlString               , ModelVector<Integer>             , RlString                           >>() );
        addFunction( std::make_unique<Func__add< RlString               , ModelVector<RealPos>             , RlString                           >>() );
        addFunction( std::make_unique<Func__add< RlString               , ModelVector<Real>                , RlString                           >>() );
        addFunction( std::make_unique<Func__add< MatrixReal             , MatrixReal                       , MatrixReal                         >>() );
        addFunction( std::make_unique<Func__add< MatrixRealSymmetric    , MatrixRealSymmetric              , MatrixRealSymmetric                >>() );
        addFunction( std::make_unique<Func__add< ModelVector<Natural>   , ModelVector<Natural>             , ModelVector<Natural>               >>() );
        addFunction( std::make_unique<Func__add< ModelVector<Integer>   , ModelVector<Integer>             , ModelVector<Integer>               >>() );
        addFunction( std::make_unique<Func__add< ModelVector<RealPos>   , ModelVector<RealPos>             , ModelVector<RealPos>               >>() );
        addFunction( std::make_unique<Func__add< ModelVector<Real>      , ModelVector<Real>                , ModelVector<Real>                  >>() );
        addFunction( std::make_unique<Func__scalarVectorAdd<Natural     , ModelVector<Natural>             , ModelVector<Natural>               >>() );
        addFunction( std::make_unique<Func__scalarVectorAdd<Integer     , ModelVector<Integer>             , ModelVector<Integer>               >>() );
        addFunction( std::make_unique<Func__scalarVectorAdd<Real        , ModelVector<Real>                , ModelVector<Real>                  >>() );
        addFunction( std::make_unique<Func__scalarVectorAdd<RealPos     , ModelVector<RealPos>             , ModelVector<RealPos>               >>() );

        // division
        addFunction( std::make_unique<Func__div< RealPos                            , Natural               , RealPos                   >>() );
        addFunction( std::make_unique<Func__div< Real                               , Integer               , Real                      >>() );
        addFunction( std::make_unique<Func__div< Real                               , Real                  , Real                      >>() );
        addFunction( std::make_unique<Func__div< RealPos                            , RealPos               , RealPos                   >>() );
        addFunction( std::make_unique<Func__div< ModelVector<RealPos>               , ModelVector<Natural>  , ModelVector<RealPos>      >>() );
        addFunction( std::make_unique<Func__div< ModelVector<Real>                  , ModelVector<Integer>  , ModelVector<Real>         >>() );
        addFunction( std::make_unique<Func__div< ModelVector<RealPos>               , ModelVector<RealPos>  , ModelVector<RealPos>      >>() );
        addFunction( std::make_unique<Func__div< ModelVector<Real>                  , ModelVector<Real>     , ModelVector<RealPos>      >>() );
        addFunction( std::make_unique<Func__vectorScalarDiv<Natural                 , RealPos               , RealPos                   >>() );
        addFunction( std::make_unique<Func__vectorScalarDiv<RealPos                 , Natural               , RealPos                   >>() );
        addFunction( std::make_unique<Func__vectorScalarDiv<Integer                 , Real                  , Real                      >>() );
        addFunction( std::make_unique<Func__vectorScalarDiv<Real                    , Integer               , Real                      >>() );
        addFunction( std::make_unique<Func__vectorScalarDiv<Real                    , Real                  , Real                      >>() );
        addFunction( std::make_unique<Func__vectorScalarDiv<RealPos                 , RealPos               , RealPos                   >>() );
        addFunction( std::make_unique<Func__scalarVectorDiv<RealPos                 , Natural               , RealPos                   >>() );
        addFunction( std::make_unique<Func__scalarVectorDiv<Natural                 , RealPos               , RealPos                   >>() );
        addFunction( std::make_unique<Func__scalarVectorDiv<Real                    , Integer               , Real                      >>() );
        addFunction( std::make_unique<Func__scalarVectorDiv<Integer                 , Real                  , Real                      >>() );
        addFunction( std::make_unique<Func__scalarVectorDiv<Real                    , Real                  , Real                      >>() );
        addFunction( std::make_unique<Func__scalarVectorDiv<RealPos                 , RealPos               , RealPos                   >>() );

        // multiplication
        addFunction( std::make_unique<Func__mult< Natural               , Natural               , Natural               >>() );
        addFunction( std::make_unique<Func__mult< Integer               , Integer               , Integer               >>() );
        addFunction( std::make_unique<Func__mult< Real                  , Real                  , Real                  >>() );
        addFunction( std::make_unique<Func__mult< RealPos               , RealPos               , RealPos               >>() );
        addFunction( std::make_unique<Func__mult< Simplex               , RealPos               , ModelVector<RealPos>  >>() );
        addFunction( std::make_unique<Func__mult< Simplex               , Real                  , ModelVector<Real>     >>() );
        addFunction( std::make_unique<Func__mult< ModelVector<Natural>  , ModelVector<Natural>  , ModelVector<Natural>  >>() );
        addFunction( std::make_unique<Func__mult< ModelVector<Integer>  , ModelVector<Integer>  , ModelVector<Integer>  >>() );
        addFunction( std::make_unique<Func__mult< ModelVector<RealPos>  , ModelVector<RealPos>  , ModelVector<RealPos>  >>() );
        addFunction( std::make_unique<Func__mult< ModelVector<Real>     , ModelVector<Real>     , ModelVector<Real>     >>() );
        addFunction( std::make_unique<Func__scalarVectorMult<Natural    , ModelVector<Natural>  , ModelVector<Natural>  >>() );
        addFunction( std::make_unique<Func__scalarVectorMult<Integer    , ModelVector<Integer>  , ModelVector<Integer>  >>() );
        addFunction( std::make_unique<Func__scalarVectorMult<Real       , ModelVector<Real>     , ModelVector<Real>     >>() );
        addFunction( std::make_unique<Func__scalarVectorMult<RealPos    , ModelVector<RealPos>  , ModelVector<RealPos>  >>() );
        addFunction( std::make_unique<Func__scalarMatrixMult<Natural    , MatrixReal  , MatrixReal  >>() );
        addFunction( std::make_unique<Func__scalarMatrixMult<Integer    , MatrixReal  , MatrixReal  >>() );
        addFunction( std::make_unique<Func__scalarMatrixMult<Real       , MatrixReal  , MatrixReal  >>() );
        addFunction( std::make_unique<Func__scalarMatrixMult<RealPos    , MatrixReal  , MatrixReal  >>() );
        addFunction( std::make_unique<Func__scalarMatrixMult<Natural    , MatrixRealSymmetric  , MatrixRealSymmetric  >>() );
        addFunction( std::make_unique<Func__scalarMatrixMult<Integer    , MatrixRealSymmetric  , MatrixRealSymmetric  >>() );
        addFunction( std::make_unique<Func__scalarMatrixMult<Real       , MatrixRealSymmetric  , MatrixRealSymmetric  >>() );
        addFunction( std::make_unique<Func__scalarMatrixMult<RealPos    , MatrixRealSymmetric  , MatrixRealSymmetric  >>() );

        // subtraction
        addFunction( std::make_unique<Func__sub< Integer                            , Integer               , Integer               >>() );
        addFunction( std::make_unique<Func__sub< Real                               , Real                  , Real                  >>() );
        addFunction( std::make_unique<Func__sub< MatrixReal                         , MatrixReal            , MatrixReal            >>() );
        addFunction( std::make_unique<Func__sub< MatrixRealSymmetric                , MatrixRealSymmetric   , MatrixRealSymmetric     >>() );
        addFunction( std::make_unique<Func__sub< ModelVector<Integer>               , ModelVector<Integer>  , ModelVector<Integer>  >>() );
        addFunction( std::make_unique<Func__sub< ModelVector<Real>                  , ModelVector<Real>     , ModelVector<Real>     >>() );
        addFunction( std::make_unique<Func__vectorScalarSub<Integer                 , Integer               , Integer                   >>() );
        addFunction( std::make_unique<Func__vectorScalarSub<Real                    , Real                  , Real                      >>() );
        addFunction( std::make_unique<Func__scalarVectorSub<Integer                 , Integer               , Integer                   >>() );
        addFunction( std::make_unique<Func__scalarVectorSub<Real                    , Real                  , Real                      >>() );

        // modulo
        addFunction( std::make_unique<Func__mod>() );

        // exponentiation
        addFunction( std::make_unique<Func_power>() );
        addFunction( std::make_unique<Func_powerVector>() );


        // type conversion
//        addFunction( "_Natural2Integer",            new Func__conversion<Natural, Integer>()        );
        addFunction( std::make_unique<Func__conversion<Natural, Real>>() );
        addFunction( std::make_unique<Func__conversion<Natural, RealPos>>() );
        addFunction( std::make_unique<Func__conversion<Integer, Real>>() );
//        addFunction( "_Probability2RealPos",        new Func__conversion<Probability, RealPos>()    );
//        addFunction( "_Probability2Real",           new Func__conversion<Probability, Real>()       );
//        addFunction( "_RealPos2Real",               new Func__conversion<RealPos, Real>()           );


        addFunction( std::make_unique<Func__conversion<ModelVector<Natural>, ModelVector<Integer> >>() );
        addFunction( std::make_unique<Func__conversion<ModelVector<Natural>, ModelVector<Real> >>() );
        addFunction( std::make_unique<Func__conversion<ModelVector<Natural>, ModelVector<RealPos> >>() );
        addFunction( std::make_unique<Func__conversion<ModelVector<Integer>, ModelVector<Real> >>() );
        addFunction( std::make_unique<Func__conversion<ModelVector<RealPos>, ModelVector<Real> >>() );
        addFunction( std::make_unique<Func__conversion<ModelVector<Probability>, ModelVector<RealPos> >>() );
        addFunction( std::make_unique<Func__conversion<ModelVector<Probability>, ModelVector<Real> >>() );
        addFunction( std::make_unique<Func__conversion<Simplex, ModelVector<Real> >>() );
        addFunction( std::make_unique<Func__conversion<Simplex, ModelVector<RealPos> >>() );
        addFunction( std::make_unique<Func__conversion<ModelVector<ModelVector<Natural> >, ModelVector<ModelVector<Integer> > >>() );
//        addFunction( new Func__conversion<ModelVector<ModelVector<Natural> >, ModelVector<ModelVector<Real> > >()            );
//        addFunction( new Func__conversion<ModelVector<ModelVector<Natural> >, ModelVector<ModelVector<RealPos> > >()         );
//        addFunction( new Func__conversion<ModelVector<ModelVector<Integer> >, ModelVector<ModelVector<Real> > >()            );
        addFunction( std::make_unique<Func__conversion<ModelVector<ModelVector<RealPos> >, ModelVector<ModelVector<Real> > >>() );
        addFunction( std::make_unique<Func__conversion<ModelVector<ModelVector<Probability> >, ModelVector<ModelVector<RealPos> > >>() );
        addFunction( std::make_unique<Func__conversion<ModelVector<ModelVector<Probability> >, ModelVector<ModelVector<Real> > >>() );


        // index operation
        addFunction( std::make_unique<Func__simplexIndexOperator>() );



        /* Input/output functions (in folder "functions/io") */
        addFunction( std::make_unique<Func_ancestralStateTree>() );
        addFunction( std::make_unique<Func_annotateTree>() );
		addFunction( std::make_unique<Func_characterMapTree>() );
        addFunction( std::make_unique<Func_consensusTree>() );
        addFunction( std::make_unique<Func_convertToPhylowood>() );
        addFunction( std::make_unique<Func_fileExists>() );
        addFunction( std::make_unique<Func_listFiles>() );
        addFunction( std::make_unique<Func_readRegionalFeatures>() );
        addFunction( std::make_unique<Func_maxdiff>() );
        addFunction( std::make_unique<Func_mapTree>() );
        addFunction( std::make_unique<Func_mccTree>() );
        addFunction( std::make_unique<Func_loadPlugin>() );
        addFunction( std::make_unique<Func_module>() );
        addFunction( std::make_unique<Func_readAncestralStateTreeTrace>() );
		addFunction( std::make_unique<Func_readAncestralStateTrace>() );
        addFunction( std::make_unique<Func_readAtlas>() );
		addFunction( std::make_unique<Func_readBranchLengthTrees>() );
        addFunction( std::make_unique<Func_readCharacterHistory>() );
        addFunction( std::make_unique<Func_readContinuousCharacterData>() );
        addFunction( std::make_unique<Func_readDelimitedCharacterData>() );
        addFunction( std::make_unique<Func_readDelimitedDataFile>() );
        addFunction( std::make_unique<Func_readDiscreteCharacterData>() );
		addFunction( std::make_unique<Func_readDistanceMatrix>() );
        addFunction( std::make_unique<Func_readCharacterData>() );
        addFunction( std::make_unique<Func_readMatrix>() );
        addFunction( std::make_unique<Func_readRelativeNodeAgeConstraints>() );
        addFunction( std::make_unique<Func_readRelativeNodeAgeWeightedConstraints>() );
        addFunction( std::make_unique<Func_TaxonReader>() );
        addFunction( std::make_unique<Func_readStochasticVariableTrace>() );
        addFunction( std::make_unique<Func_readTrace>() );
        addFunction( std::make_unique<Func_readTrees>() );
        addFunction( std::make_unique<Func_readTreeTrace>() );
		addFunction( std::make_unique<Func_readVCF>() );
        addFunction( std::make_unique<Func_source>() );
        addFunction( std::make_unique<Func_summarizeCharacterMaps>() );
        addFunction( std::make_unique<Func_treeTrace>() );
        addFunction( std::make_unique<Func_write>() );
        addFunction( std::make_unique<Func_writeDelimitedCharacterData>() );
        addFunction( std::make_unique<Func_writeFasta>() );
        addFunction( std::make_unique<Func_writeNexus>() );
        addFunction( std::make_unique<Func_writePhylip>() );

    }
    catch(RbException& rbException)
    {

        RBOUT("Caught an exception while initializing the workspace\n");
        std::ostringstream msg;
        rbException.print(msg);
        msg << std::endl;
        RBOUT(msg.str());

        RBOUT("Please report this bug to the RevBayes Development Core Team");

        RBOUT("Press any character to exit the program.");
        getchar();
        exit(1);
    }

}
