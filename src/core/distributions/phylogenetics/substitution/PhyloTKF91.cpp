#include "PhyloTKF91.h"

#include <cmath>
#include <cstddef>
#include <vector>

#include "AbstractDiscreteTaxonData.h"
#include "DiscreteCharacterState.h"
#include "RandomNumberFactory.h"
#include "RandomNumberGenerator.h"
#include "RateGenerator.h"
#include "RateMatrix.h"
#include "RbException.h"
#include "TKF91StochasticMapper.h"
#include "TopologyNode.h"
#include "Tree.h"

using namespace RevBayesCore;


/**
 * Constructor.
 *
 * @param t     The tree.
 * @param q     The rate matrix of the substitution process; it must be time reversible.
 * @param l     The insertion rate, lambda.
 * @param m     The deletion rate, mu.
 * @param v     An empty alignment of the right data type. The distribution takes ownership of it.
 * @param r     A row of the same data type with one character, which has the number of states of
 *              the rate matrix. The characters of an alignment that is drawn are copies of it.
 *              The distribution takes ownership of it.
 */
PhyloTKF91::PhyloTKF91(const TypedDagNode<Tree>* t, const TypedDagNode<RateGenerator>* q, const TypedDagNode<double>* l, const TypedDagNode<double>* m, AbstractHomologousDiscreteCharacterData* v, AbstractDiscreteTaxonData* r) :
    AbstractPhyloIndelProcess( t, q, l, m, v, r )
{

    redrawValue();
}


/**
 * Create an independent clone of the distribution.
 */
PhyloTKF91* PhyloTKF91::clone(void) const
{

    return new PhyloTKF91( *this );
}


/**
 * The log probability of the alignment, from what loadModel has put in place.
 * A job of the thread pool can call this function (see loadModel).
 */
double PhyloTKF91::computeLoaded(void)
{

    return chain.computeLnProbability();
}


/**
 * Draw the states of an alignment from the model, for the tree of the
 * alignment that buildTree has made and the current values of the parameters
 * (see redrawValue).
 *
 * @param new_states        On return, by row (in the order of taxon_names): a state, or -1 for a gap.
 * @param new_num_columns   On return, the number of columns.
 */
void PhyloTKF91::drawStates(std::vector<int>& new_states, size_t& new_num_columns)
{

    chain.setTree( word_tree );
    chain.setIndelRates( insertion_rate->getValue(), deletion_rate->getValue() );
    setSubstitutionModel();
    chain.drawAlignment( *GLOBAL_RNG, new_states, new_num_columns );
}


/**
 * Draw a history of the alignment: the insertions, deletions and
 * substitutions on the branches of the tree that led to the sequences, drawn
 * from their distribution given the alignment and the current values of the
 * tree and the parameters (see TKF91StochasticMapper).
 *
 * The history is given on the tree as RevBayes holds it. It starts at the
 * most recent common ancestor of the taxa that have a sequence, with the
 * links that are present there, and runs down the branches from there. The
 * mapper works on the tree of the alignment, which is rooted at a tip, so
 * part of that tree is run through against the direction of the RevBayes
 * tree. The model is the same in both directions of time: on those branches
 * an insertion of the mapper is a deletion, a deletion is an insertion, and a
 * substitution goes the other way.
 *
 * The parts of the tree that lead only to taxa without a sequence, and the
 * part above the common ancestor, have no events.
 *
 * @param rows  On return, the links at the start, in their order, and then the events by node and time.
 */
void PhyloTKF91::drawStochasticMap(std::vector<MappedEvent>& rows)
{

    rows.clear();

    // bring the chain to the current state, as computeLnProbability does
    const bool had_stored_matrices = has_stored_matrices;
    double ln_probability = 0.0;
    if ( prepareTree(ln_probability) == false )
    {
        return;                                 // no taxon has a sequence
    }
    TreePaths paths;
    buildTree(&paths);
    prepareModel();
    if ( had_stored_matrices == false )
    {
        // this is not a step of the analysis: keep nothing for a restore
        stored_matrices.clear();
        has_stored_matrices = false;
    }

    std::vector<double> rates;
    readSubstitutionModel(rates);

    TKF91StochasticMapper mapper;
    mapper.setIndelRates(read_insertion_rate, read_deletion_rate);
    mapper.setRateMatrix(matrix_store->getNumberOfStates(), matrix_store->getRates(), matrix_store->getFrequencies(), rates);

    TKF91History history;
    mapper.drawHistory(chain, *GLOBAL_RNG, history);

    historyToRows(history, paths, true, rows);
}


/**
 * Give the chain the tree of the alignment, the insertion and deletion rates,
 * the transition probabilities and the alignment, as prepareModel does, from
 * what prepareTree and fetchMatrices have read. A job of the thread pool can
 * call this function: it reads no DAG node, it does not call the store, and it
 * changes only the chain of this distribution. (It reads the stationary
 * frequencies of the store and the matrices, which nothing changes while the
 * jobs run.)
 */
void PhyloTKF91::loadModel(void)
{

    chain.setTree( word_tree );
    chain.setIndelRates( read_insertion_rate, read_deletion_rate );
    chain.setSubstitutionModel(matrix_store->getNumberOfStates(), num_fetched_categories, matrix_store->getFrequencies());

    size_t m = 0;
    for (size_t i=0; i<word_tree.size(); i++)
    {
        if ( word_tree.parent[i] < 0 )
        {
            continue;                           // no branch above the root
        }
        for (size_t k=0; k<num_fetched_categories; k++)
        {
            chain.setTransitionProbabilities(i, k, held_matrices[m++]->probabilities.data());
        }
    }

    chain.setAlignment( taxon_names.size(), num_columns, states, state_sets );
}


/**
 * Does the model have a distribution of alignments for these rates? Under
 * TKF91 the length of a sequence has a stationary distribution only when
 * 0 < lambda < mu.
 */
bool PhyloTKF91::ratesAreAllowed(double lambda, double mu) const
{

    return lambda > 0.0 && mu > lambda && std::isfinite(mu) == true;
}


/**
 * Give the chain the stationary frequencies and the transition probabilities
 * of the branches of the tree of the alignment, one matrix for each branch and
 * rate category. The matrices come from the store that the distributions with
 * the same rate matrix share; this distribution holds them until its next
 * computation.
 */
void PhyloTKF91::setSubstitutionModel(void)
{

    std::vector<double> rates;
    const RateMatrix& rm = readSubstitutionModel(rates);

    chain.setSubstitutionModel(matrix_store->getNumberOfStates(), rates.size(), matrix_store->getFrequencies());

    std::vector<TKF91MatrixStore::MatrixPointer> matrices;
    matrices.reserve(word_tree.size() * rates.size());
    for (size_t i=0; i<word_tree.size(); i++)
    {
        if ( word_tree.parent[i] < 0 )
        {
            continue;                           // no branch above the root
        }
        for (size_t k=0; k<rates.size(); k++)
        {
            matrices.push_back( matrix_store->getTransitionProbabilities(rm, word_tree.branch_length[i], rates[k]) );
            chain.setTransitionProbabilities(i, k, matrices.back()->probabilities.data());
        }
    }

    // The matrices of the state before the changes that are not yet accepted
    // or rejected are kept on the side: if the changes are rejected, they are
    // the matrices of the next computation (see restoreSpecialization).
    if ( has_stored_matrices == false )
    {
        stored_matrices.swap(held_matrices);
        has_stored_matrices = true;
    }
    held_matrices.swap(matrices);
}
