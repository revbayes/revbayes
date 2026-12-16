#include "TKF91MatrixStore.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <unordered_set>
#include <utility>

#include "RateMatrix.h"
#include "RateMatrix_GTR.h"
#include "ThreadPool.h"
#include "TransitionProbabilityMatrix.h"

using namespace RevBayesCore;


/**
 * Constructor. The store starts without matrices, and reads the rate matrix at
 * the first call of synchronize.
 */
TKF91MatrixStore::TKF91MatrixStore(void) :
    may_have_changed( true )
{

}


/**
 * A distribution starts to use the store.
 */
void TKF91MatrixStore::addUser(AbstractPhyloIndelProcess* d)
{

    if ( std::find(users.begin(), users.end(), d) == users.end() )
    {
        users.push_back( d );
    }
}


/**
 * Remove the entries of a map whose matrix is no longer held by any
 * distribution.
 */
void TKF91MatrixStore::clean(MatrixMap& m)
{

    for (MatrixMap::iterator it=m.begin(); it!=m.end(); )
    {
        if ( it->second.expired() == true )
        {
            it = m.erase(it);
        }
        else
        {
            ++it;
        }
    }
}


/**
 * Make the matrices that the store does not have, for a list of branch lengths
 * and rates, on the threads of the thread pool. The distributions then find
 * them with getTransitionProbabilities. Each matrix is computed as
 * getTransitionProbabilities computes it, so the numbers do not depend on the
 * number of threads. synchronize must have been called for this rate matrix.
 *
 * Nothing is done when RevBayes runs with one thread, when fewer than two
 * matrices are missing, and for a rate matrix of a class that is not known to
 * compute its transition probabilities without changing memory that two calls
 * share (only RateMatrix_GTR is known to; fnGTR makes one). The matrices are
 * then computed one by one when they are asked for.
 *
 * @param rm        The rate matrix.
 * @param wanted    Branch lengths and rates; a pair may be there many times.
 * @param made      The new matrices are added to this vector. The caller holds
 *                  them here until the distributions have taken them: the store
 *                  drops a matrix that nothing holds.
 */
void TKF91MatrixStore::computeTogether(const RateMatrix& rm, const std::vector< std::pair<double,double> >& wanted, std::vector<MatrixPointer>& made)
{

    ThreadPool& pool = ThreadPool::global();
    if ( pool.getNumThreads() < 2 || dynamic_cast<const RateMatrix_GTR*>( &rm ) == NULL )
    {
        return;
    }

    // the matrices that the store does not have, each once
    std::vector< std::pair<double,double> > missing;
    std::unordered_set<Key, KeyHash> seen;
    for (size_t i=0; i<wanted.size(); i++)
    {
        const Key k = makeKey(wanted[i].first, wanted[i].second);
        if ( seen.insert(k).second == false )
        {
            continue;
        }
        MatrixMap::const_iterator it = current.matrices.find(k);
        if ( it == current.matrices.end() || it->second.expired() == true )
        {
            missing.push_back( wanted[i] );
        }
    }
    if ( missing.size() < 2 )
    {
        return;
    }

    // each job writes one element of this vector
    const size_t n = current.num_states;
    std::vector< std::shared_ptr<Matrix> > computed( missing.size() );
    pool.parallelFor(0, missing.size(), [&](size_t i)
    {
        computed[i] = makeMatrix(rm, n, missing[i].first, missing[i].second);
    });

    for (size_t i=0; i<missing.size(); i++)
    {
        current.matrices[ makeKey(missing[i].first, missing[i].second) ] = computed[i];
        made.push_back( computed[i] );
    }
    if ( current.matrices.size() > current.clean_size )
    {
        clean(current.matrices);
        current.clean_size = 2 * current.matrices.size() + 64;
    }
}


/**
 * The mean over the rate categories of the transition probability matrices of
 * a branch, for the alignment proposal. With one category it is the matrix of
 * that category. synchronize must have been called for this rate matrix.
 *
 * @param rm        The rate matrix.
 * @param t         The length of the branch.
 * @param rates     The rates of the rate categories.
 */
TKF91MatrixStore::MatrixPointer TKF91MatrixStore::getMeanTransitionProbabilities(const RateMatrix& rm, double t, const std::vector<double>& rates)
{

    if ( rates.size() == 1 )
    {
        return getTransitionProbabilities(rm, t, rates[0]);
    }

    // The entry of a branch length holds the mean for one set of rates. A mean
    // for other rates takes its place.
    std::weak_ptr<const Matrix>& entry = current.mean_matrices[ makeKey(t, 0.0) ];
    MatrixPointer found = entry.lock();
    if ( found != NULL && found->rates == rates )
    {
        return found;
    }

    const size_t nn = current.num_states * current.num_states;
    std::shared_ptr<Matrix> mean = std::make_shared<Matrix>();
    mean->rates = rates;
    mean->probabilities.assign(nn, 0.0);
    for (size_t k=0; k<rates.size(); k++)
    {
        const MatrixPointer p = getTransitionProbabilities(rm, t, rates[k]);
        const double* in = p->probabilities.data();
        for (size_t j=0; j<nn; j++)
        {
            mean->probabilities[j] += in[j] / (double)rates.size();
        }
    }

    // (the call above cannot have moved the entry: the two maps are different)
    entry = mean;
    if ( current.mean_matrices.size() > current.mean_clean_size )
    {
        clean(current.mean_matrices);
        current.mean_clean_size = 2 * current.mean_matrices.size() + 64;
    }

    return mean;
}


/**
 * The number of matrices that some distribution holds, the means included.
 */
size_t TKF91MatrixStore::getNumberOfMatrices(void) const
{

    size_t n = 0;
    for (MatrixMap::const_iterator it=current.matrices.begin(); it!=current.matrices.end(); ++it)
    {
        n += ( it->second.expired() == false ) ? 1 : 0;
    }
    for (MatrixMap::const_iterator it=current.mean_matrices.begin(); it!=current.mean_matrices.end(); ++it)
    {
        n += ( it->second.expired() == false ) ? 1 : 0;
    }

    return n;
}


/**
 * The store that the distributions with a given rate matrix node share. The
 * first distribution that asks makes the store; it is deleted when the last
 * distribution that holds it lets go of it.
 *
 * @param rate_matrix_node  The DAG node of the rate matrix.
 */
std::shared_ptr<TKF91MatrixStore> TKF91MatrixStore::getStore(const DagNode* rate_matrix_node)
{

    static std::map<const DagNode*, std::weak_ptr<TKF91MatrixStore> > stores;

    std::map<const DagNode*, std::weak_ptr<TKF91MatrixStore> >::iterator it = stores.find(rate_matrix_node);
    if ( it != stores.end() )
    {
        std::shared_ptr<TKF91MatrixStore> found = it->second.lock();
        if ( found != NULL )
        {
            return found;
        }
    }

    // forget the stores that are gone
    for (it=stores.begin(); it!=stores.end(); )
    {
        if ( it->second.expired() == true )
        {
            it = stores.erase(it);
        }
        else
        {
            ++it;
        }
    }

    std::shared_ptr<TKF91MatrixStore> made = std::make_shared<TKF91MatrixStore>();
    stores[rate_matrix_node] = made;

    return made;
}


/**
 * The transition probability matrix of a branch for one rate category. It is
 * computed if no distribution holds it. synchronize must have been called for
 * this rate matrix.
 *
 * @param rm        The rate matrix.
 * @param t         The length of the branch.
 * @param rate      The rate of the rate category.
 */
TKF91MatrixStore::MatrixPointer TKF91MatrixStore::getTransitionProbabilities(const RateMatrix& rm, double t, double rate)
{

    std::weak_ptr<const Matrix>& entry = current.matrices[ makeKey(t, rate) ];
    MatrixPointer found = entry.lock();
    if ( found != NULL )
    {
        return found;
    }

    std::shared_ptr<Matrix> made = makeMatrix(rm, current.num_states, t, rate);

    entry = made;
    if ( current.matrices.size() > current.clean_size )
    {
        // remove the entries without a matrix, and look again when the map has
        // grown to twice the number of matrices in use
        clean(current.matrices);
        current.clean_size = 2 * current.matrices.size() + 64;
    }

    return made;
}


/**
 * Compute the transition probability matrix of a branch for one rate. This
 * function uses nothing of the store, so that jobs of the thread pool can call
 * it (see computeTogether).
 *
 * @param rm        The rate matrix.
 * @param n         The number of states.
 * @param t         The length of the branch.
 * @param rate      The rate.
 */
std::shared_ptr<TKF91MatrixStore::Matrix> TKF91MatrixStore::makeMatrix(const RateMatrix& rm, size_t n, double t, double rate)
{

    TransitionProbabilityMatrix p(n);
    rm.calculateTransitionProbabilities(t, 0.0, rate, p);

    std::shared_ptr<Matrix> made = std::make_shared<Matrix>();
    made->rates.assign(1, rate);
    made->probabilities.resize(n * n);
    for (size_t a=0; a<n; a++)
    {
        const double* row = p[a];
        for (size_t g=0; g<n; g++)
        {
            made->probabilities[a * n + g] = row[g];
        }
    }

    return made;
}


/**
 * The key of a branch length and a rate: their bits, so that two keys are the
 * same only for exactly the same numbers.
 */
TKF91MatrixStore::Key TKF91MatrixStore::makeKey(double t, double rate)
{

    Key k;
    std::memcpy(&k.length, &t, sizeof(double));
    std::memcpy(&k.rate, &rate, sizeof(double));

    return k;
}


/**
 * Was a set of matrices computed from the rate matrix that was just read?
 */
bool TKF91MatrixStore::matches(const MatrixSet& s) const
{

    return s.num_states > 0 && s.rate_matrix == read_rate_matrix && s.frequencies == read_frequencies;
}


/**
 * A distribution no longer uses the store.
 */
void TKF91MatrixStore::removeUser(AbstractPhyloIndelProcess* d)
{

    std::vector<AbstractPhyloIndelProcess*>::iterator it = std::find(users.begin(), users.end(), d);
    if ( it != users.end() )
    {
        users.erase( it );
    }
}


/**
 * Make the store agree with the rate matrix. Unless a distribution has said
 * that the rate matrix may have changed, nothing is done. Otherwise the rates
 * and the stationary frequencies are read and compared with the copy: if they
 * differ from it, the matrices of the store are put aside and the store goes
 * back to the set from before (if that one was computed from these rates) or
 * starts a new one.
 *
 * @param rm    The rate matrix.
 */
void TKF91MatrixStore::synchronize(const RateMatrix& rm)
{

    if ( may_have_changed == false )
    {
        return;
    }
    may_have_changed = false;

    const size_t n = rm.getNumberOfStates();
    read_rate_matrix.assign(n * n, 0.0);
    for (size_t i=0; i<n; i++)
    {
        for (size_t j=0; j<n; j++)
        {
            if ( i != j )
            {
                read_rate_matrix[i * n + j] = rm.getRate(i, j, 1.0);
            }
        }
    }
    read_frequencies = rm.getStationaryFrequencies();

    if ( matches(current) == true )
    {
        return;
    }

    std::swap(current, previous);
    if ( matches(current) == true )
    {
        return;
    }

    // a rate matrix that the store has not seen
    current = MatrixSet();
    current.num_states  = n;
    current.rate_matrix = read_rate_matrix;
    current.frequencies = read_frequencies;

    // The TKF91 model takes the same substitution process in both directions
    // of time, so the rate matrix must satisfy detailed balance.
    current.reversible = ( current.frequencies.size() == n );
    for (size_t i=0; i<n && current.reversible==true; i++)
    {
        for (size_t j=i+1; j<n; j++)
        {
            const double forward = current.frequencies[i] * current.rate_matrix[i * n + j];
            const double reverse = current.frequencies[j] * current.rate_matrix[j * n + i];
            const double scale   = std::fabs(forward) + std::fabs(reverse);
            if ( std::fabs(forward - reverse) > 1.0e-8 * (scale > 0.0 ? scale : 1.0) )
            {
                current.reversible = false;
                break;
            }
        }
    }
}
