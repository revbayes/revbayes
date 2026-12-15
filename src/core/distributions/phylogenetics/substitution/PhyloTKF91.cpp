#include "PhyloTKF91.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <set>
#include <utility>

#include "AbstractDiscreteTaxonData.h"
#include "DiscreteCharacterState.h"
#include "RandomNumberFactory.h"
#include "RandomNumberGenerator.h"
#include "RateGenerator.h"
#include "RateMatrix.h"
#include "RbConstants.h"
#include "RbException.h"
#include "StochasticNode.h"
#include "TKF91StochasticMapper.h"
#include "Taxon.h"
#include "ThreadPool.h"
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
    TypedDistribution< AbstractHomologousDiscreteCharacterData >( v ),
    tau( t ),
    rate_matrix( q ),
    insertion_rate( l ),
    deletion_rate( m ),
    homogeneous_clock_rate( NULL ),
    heterogeneous_clock_rates( NULL ),
    site_rates( NULL ),
    empty_alignment( v->clone() ),
    template_row( r ),
    num_columns( 0 ),
    read_insertion_rate( 0.0 ),
    read_deletion_rate( 0.0 ),
    num_fetched_categories( 1 ),
    has_stored_matrices( false ),
    rate_matrix_touched( false ),
    stored_num_columns( 0 ),
    has_stored_alignment( false )
{

    // add the parameters to our set (in the base class)
    // in that way other classes can easily access the set of our parameters
    // this will also ensure that the parameters are not getting deleted before we do
    addParameter( tau );
    addParameter( rate_matrix );
    addParameter( insertion_rate );
    addParameter( deletion_rate );

    if ( template_row == NULL || template_row->getNumberOfCharacters() != 1 )
    {
        throw RbException("TKF91: the row that new alignments are made of must have one character.");
    }

    redrawValue();
}


PhyloTKF91::~PhyloTKF91(void)
{
    // We don't delete the parameters, because they might be used somewhere else too. The model needs to do that!
}


/** The length of the branch above a node of the RevBayes tree: its branch length times its rate. */
double PhyloTKF91::branchLength(const TopologyNode& node) const
{

    double rate = 1.0;
    if ( heterogeneous_clock_rates != NULL )
    {
        const RbVector<double>& rates = heterogeneous_clock_rates->getValue();
        if ( node.getIndex() >= rates.size() )
        {
            throw RbException("TKF91: the number of branch rates does not match the number of branches.");
        }
        rate = rates[node.getIndex()];
    }
    else if ( homogeneous_clock_rate != NULL )
    {
        rate = homogeneous_clock_rate->getValue();
    }

    return node.getBranchLength() * rate;
}


/**
 * Make the tree of the alignment from the RevBayes tree: rooted at the taxon
 * with a sequence whose name comes first, without the taxa that have no
 * sequence, and with the descendants of every node in the standard order (see
 * the description of the class).
 */
void PhyloTKF91::buildTree(TreePaths* paths)
{

    const Tree& the_tree = tau->getValue();

    std::map<std::string,int> rows;
    for (size_t i=0; i<taxon_names.size(); i++)
    {
        rows[ taxon_names[i] ] = (int)i;
    }

    // find the tip to root at, and make sure every taxon with a sequence is in the tree
    const TopologyNode* root_tip = NULL;
    size_t num_found = 0;
    const std::vector<TopologyNode*>& tree_nodes = the_tree.getNodes();
    for (size_t i=0; i<tree_nodes.size(); i++)
    {
        if ( tree_nodes[i]->isTip() == false )
        {
            continue;
        }
        std::map<std::string,int>::const_iterator it = rows.find( tree_nodes[i]->getName() );
        if ( it == rows.end() )
        {
            continue;
        }
        num_found++;
        if ( it->second == 0 )
        {
            root_tip = tree_nodes[i];
        }
    }
    if ( num_found != taxon_names.size() || root_tip == NULL )
    {
        throw RbException("TKF91: the alignment has a taxon that is not in the tree.");
    }

    std::vector<WordNode> nodes;
    std::vector< std::vector<PathStep> > node_paths;
    std::vector<int> word_nodes;
    int below = -1;
    if ( root_tip->isRoot() == false )
    {
        below = reduceSubtree(root_tip->getParent(), root_tip, branchLength(*root_tip), rows, nodes, (paths != NULL) ? &node_paths : NULL);
    }

    word_tree = TKF91Tree();
    const int descendant = (below >= 0) ? placeInPostOrder(below, nodes, word_tree, (paths != NULL) ? &word_nodes : NULL) : -1;

    if ( paths != NULL )
    {
        paths->root_tip = root_tip->getIndex();
        paths->steps.clear();
        for (size_t i=0; i<word_nodes.size(); i++)
        {
            paths->steps.push_back( node_paths[ (size_t)word_nodes[i] ] );
        }
        paths->steps.push_back( std::vector<PathStep>() );        // the root has no branch above it
    }

    // the root: a tip with one descendant (or none, when it is the only taxon with a sequence)
    const int root = (int)word_tree.size();
    word_tree.left.push_back( descendant );
    word_tree.right.push_back( -1 );
    word_tree.parent.push_back( -1 );
    word_tree.sequence_row.push_back( 0 );
    word_tree.branch_length.push_back( 0.0 );
    if ( descendant >= 0 )
    {
        word_tree.parent[descendant] = root;
    }
}


/**
 * Create an independent clone of the distribution.
 */
PhyloTKF91* PhyloTKF91::clone(void) const
{

    return new PhyloTKF91( *this );
}


/**
 * The log probability of the alignment that is the value of the distribution.
 *
 * The tree of the alignment, the branch factors and the transition probabilities
 * are computed again in every call.
 *
 * With one thread (the option numThreads, see ThreadPool) that is all. With
 * more threads, the distribution also looks for the other distributions that
 * use its store of matrices and were touched since their last computation: a
 * change of a parameter touches all the alignments that depend on it, and each
 * of them is then asked for its probability. The probabilities of all of them
 * are computed here, each alignment by one job of the thread pool, and each of
 * the others keeps its number until it is asked for it. A number that was
 * computed in this way is given out only if the distribution was not touched
 * or restored in the meantime, so it is the number the distribution would
 * compute itself.
 *
 * Everything that reads the model (the values of the parameters, the tree, the
 * alignments) and everything that uses the store of matrices is done here, by
 * the thread that asks, before the jobs start. A job runs the chain of one
 * distribution, which uses only memory of that distribution and reads the
 * matrices. An error in the computation for another distribution is left for
 * that distribution to meet when it is asked.
 */
double PhyloTKF91::computeLnProbability(void)
{

    // the number that was computed together with that of another alignment
    if ( computation.is_ready == true )
    {
        computation.is_ready = false;
        return computation.ln_probability;
    }
    computation.is_needed = false;

    double ln_probability = 0.0;
    const bool needs_chain = prepareTree(ln_probability);

    ThreadPool& pool = ThreadPool::global();
    if ( pool.getNumThreads() < 2 )
    {
        if ( needs_chain == false )
        {
            return ln_probability;
        }
        prepareChain();

        return chain.computeLnProbability();
    }

    // the other alignments that have to be computed
    std::vector<PhyloTKF91*> others;
    if ( matrix_store.isSet() == true )
    {
        const std::vector<PhyloTKF91*>& users = matrix_store->getUsers();
        for (size_t i=0; i<users.size(); i++)
        {
            PhyloTKF91* u = users[i];
            if ( u == this || u->computation.is_needed == false || u->computation.is_ready == true )
            {
                continue;
            }
            try
            {
                double p = 0.0;
                if ( u->prepareTree(p) == true )
                {
                    others.push_back( u );
                }
                else
                {
                    u->computation.ln_probability = p;
                    u->computation.is_ready       = true;
                    u->computation.is_needed      = false;
                }
            }
            catch (...)
            {
                // this alignment is computed when it is asked for, and the error is met there
            }
        }
    }

    // the matrices that the store does not have are made together
    std::vector<TKF91MatrixStore::MatrixPointer> made;
    try
    {
        std::vector< std::pair<double,double> > wanted;
        const RateMatrix* rm = ( needs_chain == true ) ? wantedMatrices(wanted) : NULL;
        for (size_t i=0; i<others.size(); i++)
        {
            const RateMatrix* r = others[i]->wantedMatrices(wanted);
            rm = ( rm == NULL ) ? r : rm;
        }
        if ( rm != NULL && matrix_store.isSet() == true )
        {
            matrix_store->computeTogether(*rm, wanted, made);
        }
    }
    catch (...)
    {
        // the matrices are made one by one below, and the error is met there
    }

    if ( needs_chain == true )
    {
        prepareChain();
    }
    std::vector<PhyloTKF91*> ready;
    for (size_t i=0; i<others.size(); i++)
    {
        try
        {
            others[i]->fetchMatrices();
            ready.push_back( others[i] );
        }
        catch (...)
        {
            // as above
        }
    }
    made.clear();

    if ( ready.empty() == true )
    {
        return ( needs_chain == true ) ? chain.computeLnProbability() : ln_probability;
    }

    // one job for each alignment; a job writes one element of each vector
    const size_t num_jobs = ready.size() + ( needs_chain == true ? 1 : 0 );
    std::vector<double>             results( num_jobs, 0.0 );
    std::vector<std::exception_ptr> errors( num_jobs );
    pool.parallelFor(0, num_jobs, [&](size_t i)
    {
        PhyloTKF91* d = ( i < ready.size() ) ? ready[i] : this;
        try
        {
            if ( d != this )
            {
                d->loadChain();
            }
            results[i] = d->chain.computeLnProbability();
        }
        catch (...)
        {
            errors[i] = std::current_exception();
        }
    });

    for (size_t i=0; i<ready.size(); i++)
    {
        if ( errors[i] == nullptr )
        {
            ready[i]->computation.ln_probability = results[i];
            ready[i]->computation.is_ready       = true;
            ready[i]->computation.is_needed      = false;
        }
    }

    if ( needs_chain == true )
    {
        if ( errors[ready.size()] != nullptr )
        {
            std::rethrow_exception( errors[ready.size()] );
        }
        ln_probability = results[ready.size()];
    }

    return ln_probability;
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
    prepareChain();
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

    // the character of the value for each column of the chain (see readAlignment)
    const AbstractHomologousDiscreteCharacterData& data = *this->value;
    std::vector<int> characters;
    for (size_t c=0; c<data.getNumberOfCharacters(); c++)
    {
        if ( data.isCharacterExcluded(c) == true )
        {
            continue;
        }
        for (size_t r=0; r<data_rows.size(); r++)
        {
            if ( data.getCharacter(data_rows[r], c).isGapState() == false )
            {
                characters.push_back((int)c);
                break;
            }
        }
    }
    if ( characters.size() != num_columns )
    {
        throw RbException("TKF91: the columns of a history do not match the alignment.");
    }

    // The columns of the history. A column of the alignment of the chain is
    // one event of the chain, and an event can have more than one link: on a
    // branch a link can be deleted while a link of its family, inserted to
    // its right, is at the lower end and stands in its place (the factor N of
    // Lunter et al. 2003). The two are not homologous. In the history every
    // link that is at a tip has a column of its own: the columns of the
    // alignment in their order, and the links of one column in the order in
    // which they come about (links are numbered in that order, see
    // TKF91StochasticMapper::drawHistory).
    std::vector< std::pair<int,int> > links_at_tips;
    for (size_t link=0; link<history.column.size(); link++)
    {
        if ( history.column[link] >= 0 )
        {
            links_at_tips.push_back( std::make_pair(history.column[link], (int)link) );
        }
    }
    std::sort(links_at_tips.begin(), links_at_tips.end());
    std::vector<int> link_column(history.column.size(), -1);
    for (size_t i=0; i<links_at_tips.size(); i++)
    {
        link_column[ (size_t)links_at_tips[i].second ] = (int)i;
    }

    const Tree& the_tree = tau->getValue();
    const size_t num_nodes = word_tree.size();
    const size_t root = num_nodes - 1;

    // Where the history starts. From the tip at which the tree of the
    // alignment is rooted, go up the RevBayes tree as far as that tree goes
    // up: to a point on a branch of the tree of the alignment, or to one of
    // its nodes.
    std::vector<TKF91History::Residue> start;
    size_t start_node = paths.root_tip;
    if ( num_nodes == 1 )
    {
        start = history.sequences[root];
    }
    else
    {
        size_t at = (size_t)word_tree.left[root];
        while ( true )
        {
            const std::vector<PathStep>& steps = paths.steps[at];
            size_t num_up = 0;
            double up_length = 0.0;
            while ( num_up < steps.size() && steps[num_up].down == false )
            {
                up_length += steps[num_up].length;
                num_up++;
            }
            if ( num_up == 0 )
            {
                throw RbException("TKF91: failed to find the start of a history on the tree.");
            }
            start_node = the_tree.getNode( steps[num_up - 1].node ).getParent().getIndex();

            if ( num_up < steps.size() )
            {
                // the branch turns down again: the start is on it
                history.sequenceAt(at, up_length, start);
                break;
            }

            size_t next = num_nodes;
            for (int pass=0; pass<2; pass++)
            {
                const int c = (pass == 0) ? word_tree.left[at] : word_tree.right[at];
                if ( c >= 0 && paths.steps[(size_t)c].empty() == false && paths.steps[(size_t)c][0].down == false )
                {
                    next = (size_t)c;
                }
            }
            if ( next == num_nodes )
            {
                start = history.sequences[at];
                break;
            }
            at = next;
        }
    }

    for (size_t i=0; i<start.size(); i++)
    {
        MappedEvent row;
        row.kind   = MappedEvent::START;
        row.node   = start_node;
        row.time   = -1.0;
        row.link   = start[i].link;
        row.after  = ( i > 0 ) ? start[i - 1].link : -1;
        row.column = link_column[(size_t)start[i].link];
        row.from   = -1;
        row.to     = start[i].state;
        rows.push_back(row);
    }
    const size_t num_start = rows.size();

    // the events, each on its branch of the RevBayes tree
    for (size_t v=0; v<root; v++)
    {
        const std::vector<PathStep>& steps = paths.steps[v];
        const std::vector<TKF91History::Event>& events = history.events[v];

        size_t step = 0;
        double offset = 0.0;
        for (size_t i=0; i<events.size(); i++)
        {
            const TKF91History::Event& e = events[i];
            while ( step + 1 < steps.size() && e.time >= offset + steps[step].length )
            {
                offset += steps[step].length;
                step++;
            }
            const PathStep& s = steps[step];
            double part = ( s.length > 0.0 ) ? (e.time - offset) / s.length : 0.0;
            part = std::min( std::max(part, 0.0), 1.0 );

            MappedEvent row;
            row.node   = s.node;
            row.link   = e.link;
            row.column = link_column[(size_t)e.link];
            row.after  = -1;
            row.from   = -1;
            row.to     = -1;

            const double branch_length = the_tree.getNode(s.node).getBranchLength();
            row.time = ( s.down == true ) ? part * branch_length : (1.0 - part) * branch_length;

            // against the direction of the tree, an insertion is a deletion and a deletion an insertion
            const bool inserted = ( e.kind == TKF91History::INSERTION ) == s.down;
            if ( e.kind == TKF91History::SUBSTITUTION )
            {
                row.kind = MappedEvent::SUBSTITUTION;
                row.from = ( s.down == true ) ? e.from : e.to;
                row.to   = ( s.down == true ) ? e.to : e.from;
            }
            else if ( inserted == true )
            {
                row.kind  = MappedEvent::INSERTION;
                row.to    = ( e.kind == TKF91History::INSERTION ) ? e.to : e.from;
                row.after = e.left;
            }
            else
            {
                row.kind = MappedEvent::DELETION;
                row.from = ( e.kind == TKF91History::INSERTION ) ? e.to : e.from;
            }
            rows.push_back(row);
        }
    }

    std::stable_sort(rows.begin() + (std::ptrdiff_t)num_start, rows.end(), [](const MappedEvent& x, const MappedEvent& y) { return x.node < y.node || ( x.node == y.node && x.time < y.time ); });
}


/**
 * Take the transition probability matrices of the branches of the tree of the
 * alignment from the store, one for each branch and rate category, for
 * loadChain. This is the part of setSubstitutionModel that reads the model and
 * uses the store. prepareTree must have returned true.
 */
void PhyloTKF91::fetchMatrices(void)
{

    std::vector<double> rates;
    const RateMatrix& rm = readSubstitutionModel(rates);
    num_fetched_categories = rates.size();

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
        }
    }

    // as in setSubstitutionModel
    if ( has_stored_matrices == false )
    {
        stored_matrices.swap(held_matrices);
        has_stored_matrices = true;
    }
    held_matrices.swap(matrices);
}


/**
 * The alignment of the sequences of a clamped variable, as it goes into a
 * checkpoint file. Only the arrangement is written, not the residues, which
 * are the data: for each taxon, the length of its name, a colon, the name, and
 * then one character for each column, "-" for a gap, "x" for a residue and "?"
 * for a taxon without the sequence. The taxa are separated by "/".
 *
 * The string is empty, so that nothing is written, when the variable is not
 * clamped, when the alignment has no columns, and when it has excluded
 * characters (it cannot have been changed then).
 */
std::string PhyloTKF91::getHiddenStateString(void) const
{

    if ( this->dag_node == NULL || this->dag_node->isClamped() == false )
    {
        return "";
    }

    const AbstractHomologousDiscreteCharacterData& data = *this->value;
    const size_t nc = data.getNumberOfCharacters();
    if ( nc == 0 || data.getNumberOfIncludedCharacters() != nc )
    {
        return "";
    }

    std::string s;
    for (size_t r=0; r<data.getNumberOfTaxa(); r++)
    {
        // a taxon whose row is all missing data does not have the sequence
        bool has_sequence = false;
        for (size_t c=0; c<nc && has_sequence==false; c++)
        {
            has_sequence = ( data.getCharacter(r, c).isMissingState() == false );
        }

        const std::string& name = data.getTaxonNameWithIndex(r);
        if ( r > 0 )
        {
            s += "/";
        }
        s += std::to_string(name.size()) + ":" + name;
        for (size_t c=0; c<nc; c++)
        {
            s += ( has_sequence == false ) ? '?' : ( data.getCharacter(r, c).isGapState() == true ? '-' : 'x' );
        }
    }

    return s;
}


/** The symbol of each state of the data type of the alignment, as it is written in a file. */
std::vector<std::string> PhyloTKF91::getStateLabels(void) const
{

    std::vector<std::string> labels;

    // the states of the substitution model; a data type can have more
    DiscreteCharacterState* state = template_row->getCharacter(0).clone();
    const size_t num_states = std::min( rate_matrix->getValue().getNumberOfStates(), state->getNumberOfStates() );
    for (size_t i=0; i<num_states; i++)
    {
        state->setStateByIndex(i);
        labels.push_back( state->getStringValue() );
    }
    delete state;

    return labels;
}


/**
 * The changes since the last call of keep or restore were accepted. The
 * matrices from before them are no longer needed.
 */
void PhyloTKF91::keepSpecialization(const DagNode* affecter)
{

    stored_matrices.clear();
    has_stored_matrices = false;
    rate_matrix_touched = false;
}


/**
 * Give the chain the tree of the alignment, the insertion and deletion rates,
 * the transition probabilities and the alignment, as prepareChain does, from
 * what prepareTree and fetchMatrices have read. A job of the thread pool can
 * call this function: it reads no DAG node, it does not call the store, and it
 * changes only the chain of this distribution. (It reads the stationary
 * frequencies of the store and the matrices, which nothing changes while the
 * jobs run.)
 */
void PhyloTKF91::loadChain(void)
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
 * Leave the store of matrices.
 */
void PhyloTKF91::StoreUse::release(void)
{

    if ( store != NULL && owner != NULL )
    {
        store->removeUser( owner );
    }
    store.reset();
    owner = NULL;
}


/**
 * Become a user of the store of a rate matrix node.
 */
void PhyloTKF91::StoreUse::take(PhyloTKF91* o, const DagNode* rate_matrix_node)
{

    release();
    store = TKF91MatrixStore::getStore(rate_matrix_node);
    owner = o;
    store->addUser( owner );
}


/**
 * Number the nodes of the tree of the alignment in post-order: the descendants
 * of a node first, the one with the smaller first row before the other.
 *
 * @return The post-order position of the node w.
 */
int PhyloTKF91::placeInPostOrder(int w, const std::vector<WordNode>& nodes, TKF91Tree& t, std::vector<int>* word_nodes) const
{

    const WordNode& node = nodes[w];

    int l = -1;
    int r = -1;
    if ( node.left >= 0 )
    {
        const bool left_first = nodes[node.left].first_row < nodes[node.right].first_row;
        l = placeInPostOrder( left_first ? node.left : node.right, nodes, t, word_nodes );
        r = placeInPostOrder( left_first ? node.right : node.left, nodes, t, word_nodes );
    }

    const int position = (int)t.size();
    if ( word_nodes != NULL )
    {
        word_nodes->push_back(w);
    }
    t.left.push_back( l );
    t.right.push_back( r );
    t.parent.push_back( -1 );
    t.sequence_row.push_back( node.row );
    t.branch_length.push_back( node.length );
    if ( l >= 0 )
    {
        t.parent[l] = position;
        t.parent[r] = position;
    }

    return position;
}


/**
 * The second part of what comes before the chain computes: give the chain the
 * tree of the alignment, the insertion and deletion rates, the transition
 * probabilities and the alignment. prepareTree must have returned true.
 */
void PhyloTKF91::prepareChain(void)
{

    chain.setTree( word_tree );
    chain.setIndelRates( insertion_rate->getValue(), deletion_rate->getValue() );
    setSubstitutionModel();
    chain.setAlignment( taxon_names.size(), num_columns, states, state_sets );
}


/**
 * The first part of what comes before the chain computes: check the insertion
 * and deletion rates, read the alignment and make its tree.
 *
 * @param ln_probability    Set to the log probability when the function returns false.
 * @return                  False if the probability is known without the chain.
 */
bool PhyloTKF91::prepareTree(double& ln_probability)
{

    // The model has a stationary distribution of sequence lengths only when
    // lambda < mu. Outside that region the probability of any alignment is 0.
    const double lambda = insertion_rate->getValue();
    const double mu     = deletion_rate->getValue();
    read_insertion_rate = lambda;
    read_deletion_rate  = mu;
    if ( !(lambda > 0.0) || !(mu > lambda) || std::isfinite(mu) == false )
    {
        ln_probability = RbConstants::Double::neginf;
        return false;
    }

    // with no taxon that has a sequence there is nothing to observe
    if ( readAlignment() == false )
    {
        ln_probability = 0.0;
        return false;
    }

    buildTree();

    return true;
}


/**
 * Read the alignment from the value: which taxa have a sequence, and their
 * states. The rows are put in the alphabetical order of the taxon names, and
 * the columns without a residue are left out.
 *
 * @return False if no taxon has a sequence.
 */
bool PhyloTKF91::readAlignment(void)
{

    const AbstractHomologousDiscreteCharacterData& data = *this->value;

    std::vector<size_t> columns;
    for (size_t c=0; c<data.getNumberOfCharacters(); c++)
    {
        if ( data.isCharacterExcluded(c) == false )
        {
            columns.push_back(c);
        }
    }

    // A taxon whose row is all missing data does not have the sequence. (With
    // no columns at all, every taxon of the matrix has an empty sequence.)
    std::vector< std::pair<std::string,size_t> > present;
    for (size_t r=0; r<data.getNumberOfTaxa(); r++)
    {
        size_t num_missing = 0;
        for (size_t i=0; i<columns.size(); i++)
        {
            if ( data.getCharacter(r, columns[i]).isMissingState() == true )
            {
                num_missing++;
            }
        }
        if ( columns.size() > 0 && num_missing == columns.size() )
        {
            continue;
        }
        if ( num_missing > 0 )
        {
            // A row of "?" only is a taxon without the sequence, so a taxon
            // with the sequence needs something else in its row to tell.
            size_t num_gaps = 0;
            for (size_t i=0; i<columns.size(); i++)
            {
                if ( data.getCharacter(r, columns[i]).isGapState() == true )
                {
                    num_gaps++;
                }
            }
            if ( num_missing + num_gaps == columns.size() )
            {
                throw RbException() << "TKF91: taxon '" << data.getTaxonNameWithIndex(r) << "' has only missing characters and gaps in the alignment. "
                                    << "A taxon without the sequence has a row of missing characters only.";
            }
        }
        present.push_back( std::make_pair(data.getTaxonNameWithIndex(r), r) );
    }

    taxon_names.clear();
    data_rows.clear();
    states.clear();
    state_sets.clear();
    num_columns = 0;
    if ( present.empty() )
    {
        return false;
    }

    std::sort(present.begin(), present.end());

    // The states, and the number of residues in each column. A residue whose
    // state is not known exactly is one of a set of states: those of its
    // ambiguity code, or all the states when it is missing ("?").
    const size_t num_states = rate_matrix->getValue().getNumberOfStates();
    std::map< std::vector<size_t>, int > index_of_set;
    const size_t num_rows = present.size();
    std::vector<int> all_states(num_rows * columns.size(), -1);
    std::vector<size_t> num_residues(columns.size(), 0);
    for (size_t r=0; r<num_rows; r++)
    {
        taxon_names.push_back( present[r].first );
        data_rows.push_back( present[r].second );
        for (size_t i=0; i<columns.size(); i++)
        {
            const DiscreteCharacterState& c = data.getCharacter(present[r].second, columns[i]);
            if ( c.isGapState() == true )
            {
                continue;
            }
            num_residues[i]++;
            if ( c.isMissingState() == false && c.getNumberObservedStates() == 1 )
            {
                if ( c.getStateIndex() >= num_states )
                {
                    throw RbException() << "TKF91: taxon '" << present[r].first << "' has state " << c.getStateIndex() << " in the alignment, but the substitution model has " << num_states << " states.";
                }
                all_states[r * columns.size() + i] = (int)c.getStateIndex();
                continue;
            }

            std::vector<size_t> set;
            for (size_t s=0; s<num_states; s++)
            {
                if ( c.isMissingState() == true || ( s < c.getNumberOfStates() && c.isStateSet(s) == true ) )
                {
                    set.push_back(s);
                }
            }
            if ( set.empty() )
            {
                throw RbException() << "TKF91: taxon '" << present[r].first << "' has a character in the alignment with none of the " << num_states << " states of the substitution model.";
            }
            std::map< std::vector<size_t>, int >::const_iterator it = index_of_set.find(set);
            if ( it == index_of_set.end() )
            {
                it = index_of_set.insert( std::make_pair(set, (int)state_sets.size()) ).first;
                state_sets.push_back(set);
            }
            all_states[r * columns.size() + i] = (int)num_states + it->second;
        }
    }

    // leave out the columns without a residue
    for (size_t i=0; i<columns.size(); i++)
    {
        if ( num_residues[i] > 0 )
        {
            num_columns++;
        }
    }
    states.assign(num_rows * num_columns, -1);
    size_t column = 0;
    for (size_t i=0; i<columns.size(); i++)
    {
        if ( num_residues[i] == 0 )
        {
            continue;
        }
        for (size_t r=0; r<num_rows; r++)
        {
            states[r * num_columns + column] = all_states[r * columns.size() + i];
        }
        column++;
    }

    return true;
}


/**
 * Propose a new alignment of the residues of a window of columns (see
 * TKF91Realigner), and make it the value. The alignment before the proposal
 * is remembered, so that undoAlignmentProposal can put it back.
 *
 * @param extension_probability     The probability of adding a column to the window.
 *
 * @return The log of the Hastings ratio.
 */
double PhyloTKF91::proposeAlignment(double extension_probability)
{

    const AbstractHomologousDiscreteCharacterData& data = *this->value;

    if ( data.getNumberOfIncludedCharacters() != data.getNumberOfCharacters() )
    {
        throw RbException("TKF91: the alignment cannot be changed while it has excluded characters.");
    }

    has_stored_alignment = false;
    if ( readAlignment() == false )
    {
        return 0.0;
    }

    // the alignment as it is: a gap, a residue, or (for a taxon without the
    // sequence) a missing character
    std::vector<bool> has_sequence(data.getNumberOfTaxa(), false);
    for (size_t i=0; i<data_rows.size(); i++)
    {
        has_sequence[ data_rows[i] ] = true;
    }
    stored_num_columns = data.getNumberOfCharacters();
    stored_alignment.assign(data.getNumberOfTaxa(), std::vector<char>(stored_num_columns, 2));
    for (size_t i=0; i<data_rows.size(); i++)
    {
        for (size_t c=0; c<stored_num_columns; c++)
        {
            stored_alignment[ data_rows[i] ][c] = ( data.getCharacter(data_rows[i], c).isGapState() == true ) ? 0 : 1;
        }
    }
    has_stored_alignment = true;

    // the tree of the alignment, and the transition probabilities of its
    // branches, averaged over the rate categories
    buildTree();
    std::vector<double> rates;
    const RateMatrix& rm = readSubstitutionModel(rates);

    realigner.setTree( word_tree );
    realigner.setSubstitutionModel( matrix_store->getNumberOfStates(), matrix_store->getFrequencies() );

    std::vector<TKF91MatrixStore::MatrixPointer> means;
    means.reserve(word_tree.size());
    for (size_t i=0; i<word_tree.size(); i++)
    {
        if ( word_tree.parent[i] < 0 )
        {
            continue;
        }
        means.push_back( matrix_store->getMeanTransitionProbabilities(rm, word_tree.branch_length[i], rates) );
        realigner.setTransitionProbabilities(i, means.back()->probabilities.data());
    }

    // hold the new matrices before letting go of those of the proposal before,
    // so that the ones that are the same are not computed again
    held_mean_matrices.swap(means);

    // the proposal
    std::vector<int> new_states;
    size_t new_num_columns = 0;
    const double ln_hastings_ratio = realigner.propose(taxon_names.size(), num_columns, states, extension_probability, *GLOBAL_RNG, new_states, new_num_columns);

    // the new value
    std::vector< std::vector<char> > kinds(data.getNumberOfTaxa(), std::vector<char>(new_num_columns, 2));
    for (size_t i=0; i<data_rows.size(); i++)
    {
        for (size_t c=0; c<new_num_columns; c++)
        {
            kinds[ data_rows[i] ][c] = ( new_states[i * new_num_columns + c] < 0 ) ? 0 : 1;
        }
    }
    writeAlignment(kinds, new_num_columns);

    return ln_hastings_ratio;
}


/**
 * Check the rate matrix, bring the store of transition probability matrices up
 * to date with it, and get the rates of the rate categories.
 *
 * The distribution takes its store here if it has none: the one of the
 * distributions that have the same rate matrix node.
 *
 * @param rates     Filled with the rates of the rate categories: one rate of 1
 *                  without site rates.
 * @return          The rate matrix.
 */
const RateMatrix& PhyloTKF91::readSubstitutionModel(std::vector<double>& rates)
{

    const RateMatrix* rm = dynamic_cast<const RateMatrix*>( &rate_matrix->getValue() );
    if ( rm == NULL )
    {
        throw RbException("TKF91 needs a rate matrix (with stationary frequencies) for the substitution process.");
    }

    if ( matrix_store.isSet() == false )
    {
        matrix_store.take(this, rate_matrix);
        matrix_store->rateMatrixMayHaveChanged();
    }
    matrix_store->synchronize(*rm);

    if ( matrix_store->getFrequencies().size() != matrix_store->getNumberOfStates() )
    {
        throw RbException("TKF91: the rate matrix does not have one stationary frequency for each state.");
    }

    // The model takes the same substitution process in both directions of time,
    // so the rate matrix must satisfy detailed balance.
    if ( matrix_store->isTimeReversible() == false )
    {
        throw RbException("TKF91 needs a time-reversible rate matrix.");
    }

    rates.assign(1, 1.0);
    if ( site_rates != NULL && site_rates->getValue().size() > 0 )
    {
        const RbVector<double>& r = site_rates->getValue();
        rates.resize(r.size());
        for (size_t k=0; k<r.size(); k++)
        {
            rates[k] = r[k];
        }
    }

    return *rm;
}


/**
 * Draw an alignment from the model. Every taxon of the tree gets a sequence.
 * The columns are in the order in which the chain makes them (see
 * TKF91Chain::drawAlignment), so the new value is drawn from the distribution
 * whose probabilities computeLnProbability gives. The rows are in the order of
 * the tips of the tree. A taxon whose sequence has no residues has a row of
 * gaps, and when no sequence has a residue the alignment has no columns.
 *
 * The model has no distribution of alignments unless 0 < lambda < mu. Outside
 * that region the new value has the taxa and no columns; its probability is 0,
 * as is that of any alignment there.
 */
void PhyloTKF91::redrawValue(void)
{

    has_stored_alignment = false;

    const DiscreteCharacterState& template_character = template_row->getCharacter(0);
    const size_t num_states = rate_matrix->getValue().getNumberOfStates();
    if ( template_character.getNumberOfStates() < num_states )
    {
        throw RbException() << "TKF91: the data type of the alignment has " << template_character.getNumberOfStates()
                            << " states, but the substitution model has " << num_states << ".";
    }

    // the taxa of the tree
    std::vector<const TopologyNode*> tips;
    const std::vector<TopologyNode*>& tree_nodes = tau->getValue().getNodes();
    for (size_t i=0; i<tree_nodes.size(); i++)
    {
        if ( tree_nodes[i]->isTip() == true )
        {
            tips.push_back( tree_nodes[i] );
        }
    }

    // the rows the chain uses are in alphabetical order
    taxon_names.clear();
    for (size_t i=0; i<tips.size(); i++)
    {
        taxon_names.push_back( tips[i]->getName() );
    }
    std::sort(taxon_names.begin(), taxon_names.end());
    std::map<std::string,size_t> chain_rows;
    for (size_t i=0; i<taxon_names.size(); i++)
    {
        if ( chain_rows.insert( std::make_pair(taxon_names[i], i) ).second == false )
        {
            throw RbException() << "TKF91: the tree has two taxa with the name '" << taxon_names[i] << "'.";
        }
    }

    std::vector<int> new_states;
    size_t new_num_columns = 0;
    const double lambda = insertion_rate->getValue();
    const double mu     = deletion_rate->getValue();
    if ( taxon_names.empty() == false && lambda > 0.0 && mu > lambda && std::isfinite(mu) == true )
    {
        buildTree();
        chain.setTree( word_tree );
        chain.setIndelRates( lambda, mu );
        setSubstitutionModel();
        chain.drawAlignment( *GLOBAL_RNG, new_states, new_num_columns );
    }

    // a gap and a residue of the data type
    DiscreteCharacterState* gap = template_character.clone();
    gap->setMissingState(false);
    gap->setGapState(true);
    DiscreteCharacterState* residue = template_character.clone();
    residue->setMissingState(false);
    residue->setGapState(false);

    std::set<size_t> first_character;
    first_character.insert(0);

    AbstractHomologousDiscreteCharacterData* new_value = empty_alignment->clone();
    for (size_t i=0; i<tips.size(); i++)
    {
        AbstractDiscreteTaxonData* row = template_row->clone();
        row->removeCharacters(first_character);
        row->setTaxon( tips[i]->getTaxon() );

        const size_t r = chain_rows[ tips[i]->getName() ];
        for (size_t c=0; c<new_num_columns; c++)
        {
            const int s = new_states[r * new_num_columns + c];
            if ( s < 0 )
            {
                row->addCharacter(*gap);
            }
            else
            {
                residue->setStateByIndex( (size_t)s );
                row->addCharacter(*residue);
            }
        }

        new_value->addTaxonData(*row);
        delete row;
    }

    delete gap;
    delete residue;

    delete this->value;
    this->value = new_value;
}


/**
 * The changes since the last call of keep or restore were rejected. The
 * matrices from before them are held again, so that the next computation
 * finds them in the store. If the rate matrix was among the things that
 * changed, the store is told to compare it with its copy.
 */
void PhyloTKF91::restoreSpecialization(const DagNode* restorer)
{

    if ( has_stored_matrices == true )
    {
        held_matrices.swap(stored_matrices);
        stored_matrices.clear();
        has_stored_matrices = false;
    }

    if ( rate_matrix_touched == true && matrix_store.isSet() == true )
    {
        matrix_store->rateMatrixMayHaveChanged();
    }
    rate_matrix_touched = false;

    // the variable has its probability from before the changes again; a number
    // computed for the rejected state must not be given out
    computation.is_needed = false;
    computation.is_ready  = false;
}


/**
 * Put back the alignment that a checkpoint file holds (see
 * getHiddenStateString). The sequences are those of the value; only their
 * arrangement in columns is taken from the string. The string must have the
 * taxa of the value, in any order, and as many residues for each taxon as its
 * sequence has.
 */
void PhyloTKF91::setHiddenStateFromString(const std::string& s)
{

    AbstractHomologousDiscreteCharacterData& data = *this->value;
    const size_t num_taxa = data.getNumberOfTaxa();
    const size_t old_nc   = data.getNumberOfCharacters();

    if ( data.getNumberOfIncludedCharacters() != old_nc )
    {
        throw RbException("TKF91: the alignment of a checkpoint cannot be put back while the alignment has excluded characters.");
    }

    std::map<std::string,size_t> rows;
    for (size_t r=0; r<num_taxa; r++)
    {
        rows[ data.getTaxonNameWithIndex(r) ] = r;
    }

    // read the arrangement of each taxon
    std::vector<std::string> patterns(num_taxa);
    std::vector<bool> found(num_taxa, false);
    size_t nc = 0;
    size_t num_read = 0;
    size_t pos = 0;
    bool ok = ( s.empty() == false );
    while ( ok == true && pos < s.size() )
    {
        const size_t colon = s.find(':', pos);
        ok = ( colon != std::string::npos && colon > pos && colon - pos < 10 && s.find_first_not_of("0123456789", pos) == colon );
        if ( ok == false )
        {
            break;
        }
        const size_t name_length = (size_t)std::stoul( s.substr(pos, colon - pos) );
        if ( colon + 1 + name_length > s.size() )
        {
            ok = false;
            break;
        }
        const std::string name = s.substr(colon + 1, name_length);
        size_t end = s.find('/', colon + 1 + name_length);
        if ( end == std::string::npos )
        {
            end = s.size();
        }
        const std::string pattern = s.substr(colon + 1 + name_length, end - (colon + 1 + name_length));

        std::map<std::string,size_t>::const_iterator it = rows.find(name);
        ok = ( it != rows.end() && found[it->second] == false && pattern.find_first_not_of("-x?") == std::string::npos
               && ( num_read == 0 || pattern.size() == nc ) );
        if ( ok == false )
        {
            break;
        }
        nc = pattern.size();
        patterns[it->second] = pattern;
        found[it->second] = true;
        num_read++;
        pos = end + 1;
    }
    ok = ( ok == true && num_read == num_taxa && nc > 0 && old_nc > 0 );

    // the arrangement must be one of the sequences of the value
    std::vector< std::vector<char> > kinds(num_taxa, std::vector<char>(nc, 0));
    for (size_t r=0; r<num_taxa && ok==true; r++)
    {
        size_t num_residues = 0;
        size_t num_missing  = 0;
        for (size_t c=0; c<old_nc; c++)
        {
            const DiscreteCharacterState& character = data.getCharacter(r, c);
            num_missing  += ( character.isMissingState() == true ) ? 1 : 0;
            num_residues += ( character.isGapState() == false ) ? 1 : 0;
        }
        const bool has_sequence = ( num_missing < old_nc );

        size_t num_x = 0;
        size_t num_q = 0;
        for (size_t c=0; c<nc; c++)
        {
            const char k = patterns[r][c];
            num_x += ( k == 'x' ) ? 1 : 0;
            num_q += ( k == '?' ) ? 1 : 0;
            kinds[r][c] = ( k == '-' ) ? 0 : ( k == 'x' ? 1 : 2 );
        }
        ok = ( has_sequence == true ) ? ( num_q == 0 && num_x == num_residues ) : ( num_q == nc );
    }

    if ( ok == false )
    {
        throw RbException("TKF91: the alignment in the checkpoint file is not an alignment of the sequences of the data.");
    }

    has_stored_alignment = false;
    writeAlignment(kinds, nc);
}


/**
 * The part of the tree of the alignment that is reached through a node of the
 * RevBayes tree, coming from the node 'from'. The RevBayes tree is walked as an
 * unrooted tree, so the neighbors of a node are its children and its parent.
 *
 * @param node      The node of the RevBayes tree.
 * @param from      The neighbor of the node from which it was reached.
 * @param length    The length of the path by which it was reached.
 * @param rows      The row of the alignment of each taxon that has a sequence.
 * @param nodes     The nodes made so far; new nodes are added to it.
 *
 * @return The index in 'nodes' of the node made for this part of the tree, or
 *         -1 if no taxon in it has a sequence.
 */
int PhyloTKF91::reduceSubtree(const TopologyNode& node, const TopologyNode* from, double length, const std::map<std::string,int>& rows, std::vector<WordNode>& nodes, std::vector< std::vector<PathStep> >* paths) const
{

    // the branch that leads here: the one above the node, or, coming from below, the one above the node we come from
    PathStep step;
    step.down   = !( from->isRoot() == false && &from->getParent() == &node );
    step.node   = ( step.down == true ) ? node.getIndex() : from->getIndex();
    step.length = length;

    if ( node.isTip() == true )
    {
        std::map<std::string,int>::const_iterator it = rows.find( node.getName() );
        if ( it == rows.end() )
        {
            return -1;                          // the taxon has no sequence
        }
        WordNode w;
        w.left      = -1;
        w.right     = -1;
        w.row       = it->second;
        w.first_row = it->second;
        w.length    = length;
        nodes.push_back(w);
        if ( paths != NULL )
        {
            paths->push_back( std::vector<PathStep>(1, step) );
        }
        return (int)nodes.size() - 1;
    }

    // the parts of the tree reached through the other neighbors
    std::vector<int> found;
    const std::vector<TopologyNode*>& children = node.getChildren();
    for (size_t i=0; i<children.size(); i++)
    {
        if ( children[i] == from )
        {
            continue;
        }
        const int below = reduceSubtree(*children[i], &node, branchLength(*children[i]), rows, nodes, paths);
        if ( below >= 0 )
        {
            found.push_back(below);
        }
    }
    if ( node.isRoot() == false && &node.getParent() != from )
    {
        const int below = reduceSubtree(node.getParent(), &node, branchLength(node), rows, nodes, paths);
        if ( below >= 0 )
        {
            found.push_back(below);
        }
    }

    if ( found.empty() )
    {
        return -1;
    }
    if ( found.size() == 1 )
    {
        // only one way on from here: the node is not needed, and the two branches are joined
        nodes[ found[0] ].length += length;
        if ( paths != NULL )
        {
            std::vector<PathStep>& joined = (*paths)[ (size_t)found[0] ];
            joined.insert(joined.begin(), step);
        }
        return found[0];
    }
    if ( found.size() > 2 )
    {
        throw RbException("TKF91: the tree must be binary.");
    }

    WordNode w;
    w.left      = found[0];
    w.right     = found[1];
    w.row       = -1;
    w.first_row = std::min( nodes[ found[0] ].first_row, nodes[ found[1] ].first_row );
    w.length    = length;
    nodes.push_back(w);
    if ( paths != NULL )
    {
        paths->push_back( std::vector<PathStep>(1, step) );
    }
    return (int)nodes.size() - 1;
}


/**
 * Set one rate for all branches. An alignment that is not clamped is drawn again.
 */
void PhyloTKF91::setClockRate(const TypedDagNode<double>* r)
{

    // remove the old parameter first
    if ( homogeneous_clock_rate != NULL )
    {
        this->removeParameter( homogeneous_clock_rate );
        homogeneous_clock_rate = NULL;
    }
    else if ( heterogeneous_clock_rates != NULL )
    {
        this->removeParameter( heterogeneous_clock_rates );
        heterogeneous_clock_rates = NULL;
    }

    // set the value
    homogeneous_clock_rate = r;

    // add the new parameter
    this->addParameter( homogeneous_clock_rate );

    // redraw the current value
    if ( this->dag_node == NULL || this->dag_node->isClamped() == false )
    {
        this->redrawValue();
    }
}


/**
 * Set a rate for each branch. An alignment that is not clamped is drawn again.
 */
void PhyloTKF91::setClockRate(const TypedDagNode< RbVector<double> >* r)
{

    // remove the old parameter first
    if ( homogeneous_clock_rate != NULL )
    {
        this->removeParameter( homogeneous_clock_rate );
        homogeneous_clock_rate = NULL;
    }
    else if ( heterogeneous_clock_rates != NULL )
    {
        this->removeParameter( heterogeneous_clock_rates );
        heterogeneous_clock_rates = NULL;
    }

    // set the value
    heterogeneous_clock_rates = r;

    // add the new parameter
    this->addParameter( heterogeneous_clock_rates );

    // redraw the current value
    if ( this->dag_node == NULL || this->dag_node->isClamped() == false )
    {
        this->redrawValue();
    }
}


/**
 * Set the rates of the rate categories of the columns. An alignment that is not
 * clamped is drawn again.
 */
void PhyloTKF91::setSiteRates(const TypedDagNode< RbVector<double> >* r)
{

    // remove the old parameter first
    if ( site_rates != NULL )
    {
        this->removeParameter( site_rates );
        site_rates = NULL;
    }

    // set the value
    site_rates = r;

    // add the new parameter
    this->addParameter( site_rates );

    // redraw the current value
    if ( this->dag_node == NULL || this->dag_node->isClamped() == false )
    {
        this->redrawValue();
    }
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


/**
 * Replace a parameter of the distribution with another node.
 */
void PhyloTKF91::swapParameterInternal(const DagNode* old_p, const DagNode* new_p)
{

    if ( old_p == tau )
    {
        tau = static_cast<const TypedDagNode<Tree>* >( new_p );
    }
    else if ( old_p == rate_matrix )
    {
        rate_matrix = static_cast<const TypedDagNode<RateGenerator>* >( new_p );

        // the store belongs to a rate matrix node: take the one of the new node at the next computation
        matrix_store.release();
        held_matrices.clear();
        stored_matrices.clear();
        has_stored_matrices = false;
        held_mean_matrices.clear();
    }
    else if ( old_p == insertion_rate )
    {
        insertion_rate = static_cast<const TypedDagNode<double>* >( new_p );
    }
    else if ( old_p == deletion_rate )
    {
        deletion_rate = static_cast<const TypedDagNode<double>* >( new_p );
    }
    else if ( old_p == homogeneous_clock_rate )
    {
        homogeneous_clock_rate = static_cast<const TypedDagNode<double>* >( new_p );
    }
    else if ( old_p == heterogeneous_clock_rates )
    {
        heterogeneous_clock_rates = static_cast<const TypedDagNode< RbVector<double> >* >( new_p );
    }
    else if ( old_p == site_rates )
    {
        site_rates = static_cast<const TypedDagNode< RbVector<double> >* >( new_p );
    }
}


/**
 * A parameter, or the alignment itself, is about to change. Only a change of
 * the rate matrix makes the matrices of the store out of date; the store is
 * then told to compare the rate matrix with its copy. A toucher that is
 * neither the variable nor one of the other parameters is taken to be the
 * rate matrix.
 */
void PhyloTKF91::touchSpecialization(const DagNode* toucher, bool touchAll)
{

    const bool other_parameter = ( toucher != NULL ) &&
                                 ( toucher == this->dag_node || toucher == tau || toucher == insertion_rate || toucher == deletion_rate ||
                                   toucher == homogeneous_clock_rate || toucher == heterogeneous_clock_rates || toucher == site_rates );

    if ( toucher == rate_matrix || other_parameter == false )
    {
        rate_matrix_touched = true;
        if ( matrix_store.isSet() == true )
        {
            matrix_store->rateMatrixMayHaveChanged();
        }
    }

    // the probability has to be computed again, and a number computed before
    // this change must not be given out
    computation.is_needed = true;
    computation.is_ready  = false;
}


/**
 * Add to a list the branch lengths and rates of the transition probability
 * matrices that the chain will need (see setSubstitutionModel), so that the
 * matrices the store does not have can be made together. prepareTree must
 * have returned true.
 *
 * @param wanted    Pairs of a branch length and a rate are added to it.
 * @return          The rate matrix.
 */
const RateMatrix* PhyloTKF91::wantedMatrices(std::vector< std::pair<double,double> >& wanted)
{

    std::vector<double> rates;
    const RateMatrix& rm = readSubstitutionModel(rates);

    for (size_t i=0; i<word_tree.size(); i++)
    {
        if ( word_tree.parent[i] < 0 )
        {
            continue;                           // no branch above the root
        }
        for (size_t k=0; k<rates.size(); k++)
        {
            wanted.push_back( std::make_pair(word_tree.branch_length[i], rates[k]) );
        }
    }

    return &rm;
}


/**
 * Put back the alignment as it was before the last call of proposeAlignment.
 */
void PhyloTKF91::undoAlignmentProposal(void)
{

    if ( has_stored_alignment == true )
    {
        writeAlignment(stored_alignment, stored_num_columns);
        has_stored_alignment = false;
    }
}


/**
 * Give the value a new arrangement of its residues in columns. The residues
 * of a taxon stay as they are and in their order; only the columns they are
 * in change.
 *
 * @param kinds     For each taxon of the value and each new column: 0 for a
 *                  gap, 1 for the next residue of the taxon, 2 for a missing
 *                  character (a taxon without the sequence).
 * @param nc        The new number of columns.
 */
void PhyloTKF91::writeAlignment(const std::vector< std::vector<char> >& kinds, size_t nc)
{

    AbstractHomologousDiscreteCharacterData& data = *this->value;

    const size_t old_nc = data.getNumberOfCharacters();
    if ( old_nc == 0 )
    {
        return;                                 // no residues to arrange
    }

    std::set<size_t> all_columns;
    for (size_t c=0; c<old_nc; c++)
    {
        all_columns.insert(c);
    }

    for (size_t r=0; r<data.getNumberOfTaxa(); r++)
    {
        const AbstractDiscreteTaxonData& old_row = data.getTaxonData(r);

        // an empty row of the same type and taxon, and a gap and a missing character of its type
        AbstractDiscreteTaxonData* new_row = old_row.clone();
        new_row->removeCharacters(all_columns);

        DiscreteCharacterState* gap = old_row.getCharacter(0).clone();
        gap->setMissingState(false);
        gap->setGapState(true);
        DiscreteCharacterState* missing = old_row.getCharacter(0).clone();
        missing->setGapState(false);
        missing->setMissingState(true);

        size_t next = 0;
        for (size_t c=0; c<nc; c++)
        {
            if ( kinds[r][c] == 0 )
            {
                new_row->addCharacter(*gap);
            }
            else if ( kinds[r][c] == 2 )
            {
                new_row->addCharacter(*missing);
            }
            else
            {
                while ( next < old_nc && old_row.getCharacter(next).isGapState() == true )
                {
                    next++;
                }
                if ( next >= old_nc )
                {
                    delete gap;
                    delete missing;
                    delete new_row;
                    throw RbException("TKF91: the new alignment has more residues than the old one.");
                }
                new_row->addCharacter( old_row.getCharacter(next) );
                next++;
            }
        }

        delete gap;
        delete missing;

        // this takes the place of the old row of the taxon
        data.addTaxonData(*new_row);
        delete new_row;
    }
}
