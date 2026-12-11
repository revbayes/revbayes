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

/* Files including helper classes */
#include "RbException.h"
#include "RlUserInterface.h"
#include "Workspace.h"

/// Miscellaneous types ///

#include "ConstantNode.h"
#include "DagNode.h"
#include "DeterministicNode.h"
#include "DynamicNode.h"
#include "IndirectReferenceFunction.h"
#include "ModelObject.h"
//#include "NumUniqueInVector.h" //suggested by IWYU but breaks the build
#include "RbVector.h"
#include "RevPtr.h"
#include "RlConstantNode.h"
#include "RlDeterministicNode.h"
#include "RlTypedDistribution.h"
#include "RlTypedFunction.h"
#include "TypedDagNode.h"
#include "TypedDistribution.h"
#include "TypedFunction.h"
#include "UserFunctionNode.h"

/* Base types (in folder "datatypes") */

/* Primitive types (in folder "datatypes/basic") */
#include "Integer.h"
#include "IntegerPos.h"
#include "Natural.h"
#include "Probability.h"
#include "Real.h"
#include "RealPos.h"

/* Container types (in folder "datatypes/container") */
#include "ModelVector.h"

/* Taxon types (in folder "datatypes/evolution") */

/* Math types (in folder "datatypes/math") */
#include "RlSimplex.h"

/* Argument rules (in folder "functions/argumentrules") */

/* Basic functions (in folder "functions/basic"). */
#include "Func_BSPInterval.h"

/* These are core functions for the Rev environment, providing user help
   and other essential services. */


/* Functions related to evolution (in folder "functions/phylogenetics") */
#include "Func_avgDistanceMatrix.h"
#include "Func_BirthDeathSimulator.h"
#include "Func_branchScoreDistance.h"
#include "Func_checkNodeOrderConstraints.h"
#include "Func_chronoToPhylo.h"
#include "Func_computeWeightedNodeOrderConstraintsScore.h"
#include "Func_combineCharacter.h"
#include "Func_concatenate.h"
#include "Func_concatenateContinuousCharacterData.h"
#include "Func_CladeSpecificHierarchicalBranchRate.h"
#include "Func_concatenateFromVector.h"
#include "Func_constructRootedTripletDistribution.h"
#include "Func_earlyBurstRates.h"
#include "Func_extantTree.h"
#include "Func_formatDiscreteCharacterData.h"
#include "Func_inferAncestralPopSize.h"
#include "Func_maximumTree.h"
#include "Func_MinBLTimeScaling.h"
#include "Func_mrcaIndex.h"
#include "Func_nodeAgeByID.h"
#include "Func_phyloDiversity.h"
#include "Func_PhylogeneticIndependentContrasts.h"
#include "Func_PhylogeneticIndependentContrastsMultiSample.h"
#include "Func_pomoState4Converter.h"
#include "Func_pomoRootFrequencies.h"
#include "Func_pruneTree.h"
#include "Func_collapseSA.h"
#include "Func_featureInformedRates.h"
#include "Func_simStartingTree.h"
#include "Func_simTree.h"
#include "Func_simCompleteTree.h"
#include "Func_stitchTree.h"
#include "Func_symmetricDifference.h"
#include "Func_tmrca.h"
#include "Func_treeAssembly.h"
#include "Func_treePairwiseDistances.h"
#include "Func_treePairwiseNodalDistances.h"
#include "Func_treeScale.h"
#include "Func_UPGMA.h"

#include "Func_FlowT2Populations.h"

/* Frequency functions (in folder "functions/phylogenetics/frequencies") */
#include "Func_F1x4.h"
#include "Func_F3x4.h"
#include "Func_F2x4.h"

/* Rate matrix functions (in folder "functions/phylogenetics/ratematrix") */
#include "Func_BinaryMutationCoalescentRateMatrix.h"
#include "Func_blosum62.h"
#include "Func_biogeographyRateMatrix.h"
#include "Func_chromosomes.h"
#include "Func_chromosomesPloidy.h"

#include "Func_GammaRateModel.h"
#include "Func_InvModel.h"
#include "Func_MixtureModel.h"
#include "Func_ScaleSiteMixtureModel.h"
#include "Func_ScaleVectorSiteMixtureModel.h"
#include "Func_UnitMixture.h"
#include "Func_ConvertRateMatrix.h"
#include "Func_ConvertVectorRateMatrix.h"

#include "Func_codonSynonymousNonsynonymousRateMatrix.h"
#include "Func_codonSynonymousNonsynonymousHKYRateMatrix.h"
#include "Func_GoldmanYang94RateMatrix.h"
#include "Func_MuseGaut94RateMatrix.h"
#include "Func_MuseGaut94KRateMatrix.h"
#include "Func_X3RateMatrix.h"
#include "Func_dNdSRateMatrix.h"
#include "Func_FMutSelRateMatrix.h"
#include "Func_FMutSel0RateMatrix.h"
#include "Func_MutSelRateMatrix.h"
#include "Func_MutSelAARateMatrix.h"

#include "Func_X2RateMatrix.h"

#include "Func_covarionRateMatrix.h"
#include "Func_covarion.h"
#include "Func_cpRev.h"
#include "Func_dayhoff.h"
#include "Func_DECRateMatrix.h"
#include "Func_epoch.h"
#include "Func_f81.h"
#include "Func_FreeBinary.h"
#include "Func_FreeK.h"
#include "Func_freeSymmetricRateMatrix.h"
#include "Func_gtr.h"
#include "Func_hky.h"
#include "Func_hiddenStateRateMatrix.h"
#include "Func_InfiniteSitesRateMatrix.h"
#include "Func_jc.h"
#include "Func_jones.h"
#include "Func_k80.h"
#include "Func_Kimura81.h"
#include "Func_lg.h"
#include "Func_mtRev.h"
#include "Func_mtMam.h"
#include "Func_orderedRateMatrix.h"
#include "Func_pomo.h"
#include "Func_reversiblePoMo.h"
#include "Func_PoMoKN.h"
#include "Func_PoMo4N.h"
#include "Func_PoMo2N.h"
#include "Func_revPoMoKN.h"
#include "Func_revPoMo4N.h"
#include "Func_revPoMo2N.h"
#include "Func_revPoMoBalance4N.h"
#include "Func_revPoMoTwo4N.h"
#include "Func_revPoMoThree4N.h"
#include "Func_revPoMoThree4.h"
#include "Func_revPoMoNeutralM4N.h"
#include "Func_rtRev.h"
#include "Func_vt.h"
#include "Func_t92.h"
#include "Func_TamuraNei.h"
#include "Func_TIM.h"
#include "Func_TVM.h"
#include "Func_wag.h"

/* Functions related to evolution (in folder "functions/popgen") */
#include "Func_foldSFS.h"
#include "Func_PattersonsD.h"
#include "Func_SegregatingSites.h"
#include "Func_TajimasD.h"
#include "Func_TajimasPi.h"
#include "Func_WattersonTheta.h"


/* Rate map functions (in folder "functions/evolution/ratemap") */
#include "Func_adjacentRateModifier.h"
#include "Func_biogeo_de.h"
#include "Func_distanceRateModifier.h"
#include "Func_generalRateGeneratorSequence.h"
#include "Func_rangeEvolutionRateModifier.h"
#include "Func_stateCountRateModifier.h"
#include "Func_siteRateModifier.h"
#include "Func_hostSwitchRateModifier.h"


/* Cladogeneic state prob function */
#include "Func_biogeographyCladoEventsBD.h"
#include "Func_DECCladoProbs.h"
#include "Func_DECRates.h"
#include "Func_DECRoot.h"
#include "Func_EpochCladoProbs.h"
#include "Func_chromosomesCladoProbs.h"
#include "Func_chromosomesCladoEventsBD.h"
#include "Func_chromosomesPloidyCladoEventsBD.h"
#include "Func_cladogeneticSpeciationRateMatrix.h"
#include "Func_cladogeneticProbabilityMatrix.h"
#include "Func_MixtureCladoProbs.h"
#include "Func_SampledCladogenesisRootFrequencies.h"


/* Input/output functions (in folder "functions/io") */
#include "Func_readPoMoCountFile.h"
#include "Func_convertCountFileToNaturalNumbers.h"
#include "Func_convertFastaFileToNaturalNumbers.h"

/* Math functions (in folder "functions/math") */
#include "Func_abs.h"
#include "Func_absInt.h"
#include "Func_absVector.h"
#include "Func_absVectorInt.h"
#include "Func_ceil.h"
#include "Func_choose.h"
#include "Func_coala.h"
#include "Func_diagonalMatrix.h"
#include "Func_empiricalQuantile.h"
#include "Func_exp.h"
#include "Func_expVector.h"
#include "Func_factorial.h"
#include "Func_floor.h"
#include "Func_gamma.h"
#include "Func_lnProbability.h"
#include "Func_geographicalDistance.h"
#include "Func_geometricMean.h"
#include "Func_cos.h"
#include "Func_hyperbolicTangent.h"
#include "Func_hyperbolicSine.h"
#include "Func_ln.h"
#include "Func_lnVector.h"
#include "Func_log.h"
#include "Func_logVector.h"
#include "Func_logit.h"
#include "Func_logistic.h"
#include "Func_matrix.h"
#include "Func_max.h"
#include "Func_maxMatrix.h"
#include "Func_mean.h"
#include "Func_meanPositive.h"
#include "Func_meanSimplex.h"
#include "Func_median.h"
#include "Func_min.h"
#include "Func_minMatrix.h"
#include "Func_normalize.h"
#include "Func_posteriorPredictiveProbability.h"
//#include "Func_power.h"
//#include "Func_powerVector.h"
#include "Func_round.h"
#include "Func_shortestDistance.h"
#include "Func_sigmoid.h"
#include "Func_sigmoidVector.h"
#include "Func_SmoothTimeLine.h"
#include "Func_sort.h"
#include "Func_sum.h"
#include "Func_sumMatrix.h"
#include "Func_standardDeviation.h"
#include "Func_sqrt.h"
#include "Func_sin.h"
#include "Func_trunc.h"
#include "Func_upperTriangle.h"
#include "Func_variance.h"
#include "Func_vectorFlatten.h"


/* Statistics functions (in folder "functions/statistics") */
/* These are functions related to statistical distributions */
#include "Func_assembleContinuousMRF.h"
#include "Func_betaBrokenStick.h"
#include "Func_discretizeBeta.h"
#include "Func_discretizeBetaQuadrature.h"
#include "Func_discretizeGamma.h"
#include "Func_discretizeGammaFromBetaQuantiles.h"
#include "Func_discretizeGammaQuadrature.h"
#include "Func_discretizeLognormalQuadrature.h"
#include "Func_discretizeDistribution.h"
#include "Func_discretizePositiveDistribution.h"
#include "Func_discretizeProbabilityDistribution.h"
#include "Func_dppConcFromMean.h"
#include "Func_dppMeanFromConc.h"
#include "Func_fnNormalizedQuantile.h"
#include "Func_numUniqueInVector.h"
#include "Func_rateShifts.h"
#include "Func_stirling.h"
#include "Func_varianceCovarianceMatrix.h"
#include "Func_decomposedVarianceCovarianceMatrix.h"
#include "Func_partialToCorrelationMatrix.h"

/* Type conversions */
#include "Proc_StringToInt.h"


/** Initialize global workspace */
void RevLanguage::Workspace::initializeFuncGlobalWorkspace(void)
{
    try
    {
        ///////////////////////////////////////////
        /* Add functions (in "functions" folder) */
        ///////////////////////////////////////////

        addFunction( std::make_unique<Func_FlowT2Populations>() );


        /* Rate matrix generator functions (in folder "functions/evolution/ratematrix") */
        addFunction( std::make_unique<Func_BinaryMutationCoalescentRateMatrix>() );
        addFunction( std::make_unique<Func_blosum62>() );
        addFunction( std::make_unique<Func_biogeographyRateMatrix>() );
        addFunction( std::make_unique<Func_chromosomes>() );
        addFunction( std::make_unique<Func_chromosomesPloidy>() );

        addFunction( std::make_unique<Func_ConvertRateMatrix>() );
        addFunction( std::make_unique<Func_ConvertVectorRateMatrix>() );

        addFunction( std::make_unique<Func_GammaRateModel>() );
        addFunction( std::make_unique<Func_InvModel>() );
        addFunction( std::make_unique<Func_MixtureModel>() );
        addFunction( std::make_unique<Func_UnitMixture>() );
        addFunction( std::make_unique<Func_ScaleSiteMixtureModel>() );
        addFunction( std::make_unique<Func_ScaleVectorSiteMixtureModel>() );

        addFunction( std::make_unique<Func_codonSynonymousNonsynonymousRateMatrix>() );
        addFunction( std::make_unique<Func_codonSynonymousNonsynonymousHKYRateMatrix>() );
        addFunction( std::make_unique<Func_GoldmanYang94RateMatrix>() );
        addFunction( std::make_unique<Func_MuseGaut94RateMatrix>() );
        addFunction( std::make_unique<Func_MuseGaut94KRateMatrix>() );
        addFunction( std::make_unique<Func_X3RateMatrix>() );
        addFunction( std::make_unique<Func_dNdSRateMatrix>() );
        addFunction( std::make_unique<Func_FMutSelRateMatrix>() );
        addFunction( std::make_unique<Func_FMutSel0RateMatrix>() );
        addFunction( std::make_unique<Func_MutSelRateMatrix>() );
        addFunction( std::make_unique<Func_MutSelAARateMatrix>() );

        addFunction( std::make_unique<Func_X2RateMatrix>() );

        addFunction( std::make_unique<Func_covarionRateMatrix>() );
        addFunction( std::make_unique<Func_covarion>() );
        addFunction( std::make_unique<Func_cpRev>() );
        addFunction( std::make_unique<Func_dayhoff>() );
        addFunction( std::make_unique<Func_DECRateMatrix>() );
        addFunction( std::make_unique<Func_epoch>() );
        addFunction( std::make_unique<Func_f81>() );
        addFunction( std::make_unique<Func_FreeBinary>() );
        addFunction( std::make_unique<Func_FreeK>() );
        addFunction( std::make_unique<Func_freeSymmetricRateMatrix>() );
        addFunction( std::make_unique<Func_gtr>() );
        addFunction( std::make_unique<Func_hky>() );
        addFunction( std::make_unique<Func_hiddenStateRateMatrix>() );
        addFunction( std::make_unique<Func_InfiniteSitesRateMatrix>() );
        addFunction( std::make_unique<Func_jc>() );
        addFunction( std::make_unique<Func_jones>() );
        addFunction( std::make_unique<Func_k80>() );
        addFunction( std::make_unique<Func_Kimura81>() );
        addFunction( std::make_unique<Func_lg>() );
        addFunction( std::make_unique<Func_mtMam>() );
        addFunction( std::make_unique<Func_mtRev>() );
        addFunction( std::make_unique<Func_orderedRateMatrix>() );
        addFunction( std::make_unique<Func_pomo>() );
        addFunction( std::make_unique<Func_reversiblePoMo>() );
        addFunction( std::make_unique<Func_PoMoKN>() );
        addFunction( std::make_unique<Func_PoMo4N>() );
        addFunction( std::make_unique<Func_PoMo2N>() );
        addFunction( std::make_unique<Func_revPoMoKN>() );
        addFunction( std::make_unique<Func_revPoMo4N>() );
        addFunction( std::make_unique<Func_revPoMo2N>() );
        addFunction( std::make_unique<Func_revPoMoBalance4N>() );
        addFunction( std::make_unique<Func_revPoMoTwo4N>() );
        addFunction( std::make_unique<Func_revPoMoThree4N>() );
        addFunction( std::make_unique<Func_revPoMoThree4>() );
        addFunction( std::make_unique<Func_revPoMoNeutralM4N>() );
        addFunction( std::make_unique<Func_rtRev>() );
        addFunction( std::make_unique<Func_t92>() );
        addFunction( std::make_unique<Func_TamuraNei>() );
        addFunction( std::make_unique<Func_TIM>() );
        addFunction( std::make_unique<Func_TVM>() );
        addFunction( std::make_unique<Func_vt>() );
        addFunction( std::make_unique<Func_wag>() );

        /* frequency functions (in folder "function/phylogenetics/frequencies" */
        addFunction( std::make_unique<Func_F1x4>() );
        addFunction( std::make_unique<Func_F3x4>() );
        addFunction( std::make_unique<Func_F2x4>() );

        /* rate maps used for data augmentation (in folder "functions/evolution/ratemap") */
        addFunction( std::make_unique<Func_adjacentRateModifier>() );
        addFunction( std::make_unique<Func_biogeo_de>() );
        addFunction( std::make_unique<Func_distanceRateModifier>() );
        addFunction( std::make_unique<Func_generalRateGeneratorSequence>() );
        addFunction( std::make_unique<Func_hostSwitchRateModifier>() );
        addFunction( std::make_unique<Func_rangeEvolutionRateModifier>() );
        addFunction( std::make_unique<Func_stateCountRateModifier>() );
        addFunction( std::make_unique<Func_siteRateModifier>() );

        /* cladogenic probs used for e.g. DEC models (in folder "functions/phylogenetics") */
        addFunction( std::make_unique<Func_avgDistanceMatrix>() );
        addFunction( std::make_unique<Func_DECCladoProbs>() );
        addFunction( std::make_unique<Func_DECRates>() );
        addFunction( std::make_unique<Func_DECRoot>() );
        addFunction( std::make_unique<Func_EpochCladoProbs>() );
        addFunction( std::make_unique<Func_biogeographyCladoEventsBD>() );
        addFunction( std::make_unique<Func_chromosomesCladoProbs>() );
        addFunction( std::make_unique<Func_chromosomesCladoEventsBD>() );
        addFunction( std::make_unique<Func_chromosomesPloidyCladoEventsBD>() );
        addFunction( std::make_unique<Func_CladeSpecificHierarchicalBranchRate>() );
        addFunction( std::make_unique<Func_cladogeneticSpeciationRateMatrix>() );
        addFunction( std::make_unique<Func_cladogeneticProbabilityMatrix>() );
        addFunction( std::make_unique<Func_MixtureCladoProbs>() );
        addFunction( std::make_unique<Func_SampledCladogenesisRootFrequencies>() );

		/* Functions related to phylogenetic trees (in folder "functions/phylogenetics/tree") */
        addFunction( std::make_unique<Func_BirthDeathSimulator>() );
        addFunction( std::make_unique<Func_branchScoreDistance>() );
        addFunction( std::make_unique<Func_checkNodeOrderConstraints>() );
        addFunction( std::make_unique<Func_chronoToPhylo>() );
        addFunction( std::make_unique<Func_computeWeightedNodeOrderConstraintsScore>() );
        addFunction( std::make_unique<Func_combineCharacter>() );
        addFunction( std::make_unique<Func_concatenate>() );
        addFunction( std::make_unique<Func_concatenateContinuousCharacterData>() );
        addFunction( std::make_unique<Func_concatenateFromVector>() );
        addFunction( std::make_unique<Func_constructRootedTripletDistribution>() );
        addFunction( std::make_unique<Func_formatDiscreteCharacterData>() );
        addFunction( std::make_unique<Func_EarlyBurstRates>() );
        addFunction( std::make_unique<Func_extantTree>() );
        addFunction( std::make_unique<Func_inferAncestralPopSize>() );
        addFunction( std::make_unique<Func_maximumTree>() );
        addFunction( std::make_unique<Func_MinBLTimeScaling>() );
        addFunction( std::make_unique<Func_mrcaIndex>() );
        addFunction( std::make_unique<Func_nodeAgeByID>() );
        addFunction( std::make_unique<Func_phyloDiversity>() );
        addFunction( std::make_unique<Func_PhylogeneticIndependentContrasts>() );
        addFunction( std::make_unique<Func_PhylogeneticIndependentContrastsMultiSample>() );
        addFunction( std::make_unique<Func_pomoState4Converter>() );
        addFunction( std::make_unique<Func_pomoRootFrequencies>() );
        addFunction( std::make_unique<Func_pruneTree>() );
        addFunction( std::make_unique<Func_collapseSA<Tree>>() );
        addFunction( std::make_unique<Func_collapseSA<BranchLengthTree>>() );
        addFunction( std::make_unique<Func_collapseSA<TimeTree>>() );
        addFunction( std::make_unique<Func_featureInformedRates>() );
        addFunction( std::make_unique<Func_readPoMoCountFile>() );
        addFunction( std::make_unique<Func_convertCountFileToNaturalNumbers>() );
        addFunction( std::make_unique<Func_convertFastaFileToNaturalNumbers>() );
        addFunction( std::make_unique<Func_simStartingTree>() );
        addFunction( std::make_unique<Func_simTree>() );
        addFunction( std::make_unique<Func_simCompleteTree>() );
        addFunction( std::make_unique<Func_stitchTree>() );
        addFunction( std::make_unique<Func_symmetricDifference>() );
        addFunction( std::make_unique<Func_tmrca>() );
        addFunction( std::make_unique<Func_treePairwiseDistances>() );
        addFunction( std::make_unique<Func_treePairwiseNodalDistances>() );
        addFunction( std::make_unique<Func_treeAssembly>() );
        addFunction( std::make_unique<Func_treeScale>() );
        addFunction( std::make_unique<Func_UPGMA>() );

        /* Population genetics functions (in folder "functions/popgen") */
        addFunction( std::make_unique<Func_foldSFS>() );
        addFunction( std::make_unique<Func_PattersonsD>() );
        addFunction( std::make_unique<Func_SegregatingSites>() );
        addFunction( std::make_unique<Func_TajimasD>() );
        addFunction( std::make_unique<Func_TajimasPi>() );
        addFunction( std::make_unique<Func_WattersonTheta>() );


        /* Math functions (in folder "functions/math") */

		// absolute function
        addFunction( std::make_unique<Func_abs>() );
        addFunction( std::make_unique<Func_absVector>() );
        addFunction( std::make_unique<Func_absInt>() );
        addFunction( std::make_unique<Func_absVectorInt>() );

		// ceil function
        addFunction( std::make_unique<Func_ceil<Real,Integer>>() );
        addFunction( std::make_unique<Func_ceil<RealPos,Natural>>() );

        // choose function
        addFunction( std::make_unique<Func_choose>() );

        // coala function
        addFunction( std::make_unique<Func_coala>() );

        // diagonal matrix
        addFunction( std::make_unique<Func_diagonalMatrix>() );

        // empirical quantile function
        addFunction( std::make_unique<Func_empiricalQuantile>() );

        // exponential function
        addFunction( std::make_unique<Func_exp>() );
        addFunction( std::make_unique<Func_expVector>() );

        // factorial function
        addFunction( std::make_unique<Func_factorial>() );

		// floor function
        addFunction( std::make_unique<Func_floor<Real,Integer>>() );
        addFunction( std::make_unique<Func_floor<RealPos,Natural>>() );

        // gamma function
        addFunction( std::make_unique<Func_gamma>() );

        // geometric mean function
        addFunction( std::make_unique<Func_geometricMean>() );

        // logistic function
        addFunction( std::make_unique<Func_logistic>() );

        // natural log function
        addFunction( std::make_unique<Func_ln>() );
        addFunction( std::make_unique<Func_lnVector>() );

        // log function
        addFunction( std::make_unique<Func_log>() );
        addFunction( std::make_unique<Func_logVector>() );

        // logit function
        addFunction( std::make_unique<Func_logit>() );

        // matrix function (converts into MatrixReal)
        addFunction( std::make_unique<Func_matrix>() );

        // max function
        addFunction( std::make_unique<Func_maxMatrix>() ); // Non-templated version for MatrixReal
        addFunction( std::make_unique<Func_max<Integer,Integer>>() );
        addFunction( std::make_unique<Func_max<IntegerPos,IntegerPos>>() );
        addFunction( std::make_unique<Func_max<Natural,Natural>>() );
        addFunction( std::make_unique<Func_max<Probability,Probability>>() );
        addFunction( std::make_unique<Func_max<RealPos,RealPos>>() );
        addFunction( std::make_unique<Func_max<Real,Real>>() );

        // mean function
        addFunction( std::make_unique<Func_mean>() );
        addFunction( std::make_unique<Func_meanPositive>() );
        addFunction( std::make_unique<Func_meanSimplex>() );

        // median function
        addFunction( std::make_unique<Func_median<Integer,Real>>() );
        addFunction( std::make_unique<Func_median<IntegerPos,RealPos>>() );
        addFunction( std::make_unique<Func_median<Natural,RealPos>>() );
        addFunction( std::make_unique<Func_median<Probability,Probability>>() );
        addFunction( std::make_unique<Func_median<Real,Real>>() );
        addFunction( std::make_unique<Func_median<RealPos,RealPos>>() );

        // min function
        addFunction( std::make_unique<Func_minMatrix>() ); // Non-templated version for MatrixReal
		addFunction( std::make_unique<Func_min<Integer,Integer>>() );
        addFunction( std::make_unique<Func_min<IntegerPos,IntegerPos>>() );
        addFunction( std::make_unique<Func_min<Natural,Natural>>() );
        addFunction( std::make_unique<Func_min<Probability,Probability>>() );
        addFunction( std::make_unique<Func_min<RealPos,RealPos>>() );
        addFunction( std::make_unique<Func_min<Real,Real>>() );

        // normalize vector function
		addFunction( std::make_unique<Func_normalize>() );

        // round function
        addFunction( std::make_unique<Func_round<Real,Integer>>() );
        addFunction( std::make_unique<Func_round<RealPos,Natural>>() );

        // sort vector function
        addFunction( std::make_unique<Func_sort>() );

        // sigmoid function
        addFunction( std::make_unique<Func_sigmoid>() );
        addFunction( std::make_unique<Func_sigmoidVector>() );

        // rate shift function
        addFunction( std::make_unique<Func_shiftEvents<RealPos>>() );
        addFunction( std::make_unique<Func_shiftEvents<ModelVector<RealPos>>>() );

		// square root function
        addFunction( std::make_unique<Func_sqrt>() );

        // sum function
        addFunction( std::make_unique<Func_sumMatrix>() ); // Non-templated version for MatrixReal
        addFunction( std::make_unique<Func_sum<Integer,Integer>>() );
        addFunction( std::make_unique<Func_sum<IntegerPos,IntegerPos>>() );
        addFunction( std::make_unique<Func_sum<Natural,Natural>>() );
        addFunction( std::make_unique<Func_sum<Probability,RealPos>>() );
        addFunction( std::make_unique<Func_sum<RealPos,RealPos>>() );
        addFunction( std::make_unique<Func_sum<Real,Real>>() );

        // standard deviation function
        addFunction( std::make_unique<Func_standardDeviation>() );

        // geographical distance function
        addFunction( std::make_unique<Func_geographicalDistance>() );
        addFunction( std::make_unique<Func_shortestDistance>() );

        // trigonometric functions
        addFunction( std::make_unique<Func_sin>() );
        addFunction( std::make_unique<Func_cos>() );

        // hyperbolic tangent function
        addFunction( std::make_unique<Func_hyperbolicTangent>() );

        // hyperbolic sine function
        addFunction( std::make_unique<Func_hyperbolicSine>() );

		// truncate function
        addFunction( std::make_unique<Func_trunc<Real,Integer>>() );
        addFunction( std::make_unique<Func_trunc<RealPos,Natural>>() );

        // upper triangle of a matrix function
        addFunction( std::make_unique<Func_upperTriangle>() );

        // variance function
        addFunction( std::make_unique<Func_variance>() );

        // vector flatten
        addFunction( std::make_unique<Func_vectorFlatten<Real>>() );
        addFunction( std::make_unique<Func_vectorFlatten<RealPos>>() );
        addFunction( std::make_unique<Func_vectorFlatten<Probability>>() );
        addFunction( std::make_unique<Func_vectorFlatten<Integer>>() );
        addFunction( std::make_unique<Func_vectorFlatten<Natural>>() );

        // get ln Probability function
        addFunction( std::make_unique<Func_lnProbability>() );

        // empirical cummulative probability function
        addFunction( std::make_unique<Func_posteriorPredictiveProbability>() );


        /* Statistics functions (in folder "functions/statistics") */

        // helpers for Markov Random Field models
        addFunction( std::make_unique<Func_assembleContinuousMRF>() );
        addFunction( std::make_unique<Func_SmoothTimeLine>() );

		// some helper statistics for the DPP distribution
        addFunction( std::make_unique<Func_dppConcFromMean>() );
        addFunction( std::make_unique<Func_dppMeanFromConc>() );
        addFunction( std::make_unique<Func_stirling>() );

		// count the number of unique elements in vector
        addFunction( std::make_unique<Func_numUniqueInVector<Real>>() );
        addFunction( std::make_unique<Func_numUniqueInVector<RealPos>>() );
        addFunction( std::make_unique<Func_numUniqueInVector<Integer>>() );
        addFunction( std::make_unique<Func_numUniqueInVector<Natural>>() );
        addFunction( std::make_unique<Func_numUniqueInVector<Probability>>() );
        addFunction( std::make_unique<Func_numUniqueInVector<Simplex>>() );

        // return a distcretized (by quantile) and normalized vector from a continuous distribution
        addFunction( std::make_unique<Func_fnNormalizedQuantile<Real>>() );
        addFunction( std::make_unique<Func_fnNormalizedQuantile<RealPos>>() );
        addFunction( std::make_unique<Func_discretizeDistribution>() );
        addFunction( std::make_unique<Func_discretizePositiveDistribution>() );
        addFunction( std::make_unique<Func_discretizeProbabilityDistribution>() );

        // return a discretized gamma distribution (for gamma-dist rates)
        addFunction( std::make_unique<Func_discretizeBeta>() );
        addFunction( std::make_unique<Func_discretizeBetaQuadrature>() );
        addFunction( std::make_unique<Func_discretizeGamma>() );
        addFunction( std::make_unique<Func_discretizeGammaFromBetaQuantiles>() );
        addFunction( std::make_unique<Func_discretizeGammaQuadrature>() );
        addFunction( std::make_unique<Func_discretizeLognormalQuadrature>() );

        addFunction( std::make_unique<Func_betaBrokenStick>() );

        addFunction( std::make_unique<Func_varianceCovarianceMatrix>() );
        addFunction( std::make_unique<Func_decomposedVarianceCovarianceMatrix>() );
        addFunction( std::make_unique<Func_partialToCorrelationMatrix>() );
        
        addFunction( std::make_unique<Func_BSPInterval<RealPos>>() );


        // Type conversion
        addFunction( std::make_unique<Proc_StringToInt>() );

    }
    catch(RbException& rbException)
    {

        RBOUT("Caught an exception while initializing functions in the workspace\n");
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
