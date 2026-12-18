#ifndef TKF91MatrixStore_H
#define TKF91MatrixStore_H

#include <cstddef>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

namespace RevBayesCore {

    class DagNode;
    class AbstractPhyloIndelProcess;
    class RateMatrix;

    /**
     * @brief Transition probability matrices shared by the TKF91 distributions
     *        that have the same rate matrix.
     *
     * A data set under the TKF91 model has one variable for each alignment, and
     * often many alignments: for words of a set of languages, one for each
     * meaning. All of them use the same rate matrix and the same tree, so they
     * need the same transition probability matrices, and with many states a
     * matrix is expensive to compute. The distributions (AbstractPhyloIndelProcess) whose rate
     * matrix is the same DAG node therefore share one store (see getStore), and
     * a matrix is computed once for all of them.
     *
     * A matrix is found by the length of the branch and the rate of the rate
     * category it was computed for. The store gives it out as a shared pointer,
     * and keeps it for as long as some distribution holds that pointer; a matrix
     * that no distribution holds is dropped. A distribution holds the matrices of
     * its last computation, and also those from before a proposal until the
     * proposal is accepted or rejected, so that a rejected change of a branch
     * length costs no new matrices.
     *
     * The store keeps a copy of the rates and stationary frequencies of the rate
     * matrix its matrices were computed from. A distribution that is told that
     * the rate matrix was touched or restored calls rateMatrixMayHaveChanged; at
     * the next call of synchronize the store compares the rate matrix with its
     * copy and, if they differ, starts a new set of matrices. The set from before
     * is kept on the side, so that the store can go back to it when the change of
     * the rate matrix is rejected.
     *
     * For the alignment proposal (TKF91Realigner) the store also gives the mean
     * of the matrices of a branch over the rate categories.
     *
     * The store knows the distributions that use it (addUser, removeUser), so
     * that a distribution can find the others whose alignments are computed
     * from the same matrices and compute them together (see
     * AbstractPhyloIndelProcess::computeLnProbability). When RevBayes runs with more than one
     * thread (see ThreadPool), computeTogether makes the matrices that several
     * of them need at the same time.
     *
     * The store itself is used by one thread only: the thread that runs the
     * analysis. Jobs of the thread pool read the matrices; they never call the
     * store.
     */
    class TKF91MatrixStore {

    public:

        /** A transition probability matrix and the rates it was computed for. */
        struct Matrix {

            std::vector<double>             probabilities;                              //!< By rows: the entry from state a to state g is at a * (number of states) + g
            std::vector<double>             rates;                                      //!< The rate of the rate category, or the rates of all categories for a mean
        };

        typedef std::shared_ptr<const Matrix> MatrixPointer;

                                            TKF91MatrixStore(void);                                             //!< Constructor

        void                                addUser(AbstractPhyloIndelProcess* d);                                             //!< A distribution starts to use the store
        void                                computeTogether(const RateMatrix& rm, const std::vector< std::pair<double,double> >& wanted, std::vector<MatrixPointer>& made); //!< Make the matrices of these branch lengths and rates that the store does not have, on the threads of the thread pool
        const std::vector<double>&          getFrequencies(void) const { return current.frequencies; }          //!< The stationary frequencies of the rate matrix
        MatrixPointer                       getMeanTransitionProbabilities(const RateMatrix& rm, double t, const std::vector<double>& rates); //!< The mean over the rate categories of the matrices of a branch of length t
        size_t                              getNumberOfMatrices(void) const;                                    //!< The number of matrices that are in use
        size_t                              getNumberOfStates(void) const { return current.num_states; }        //!< The number of states of the rate matrix
        const std::vector<double>&          getRates(void) const { return current.rate_matrix; }                //!< The rates of the rate matrix, by rows (the diagonal is left at 0)
        const std::vector<AbstractPhyloIndelProcess*>&     getUsers(void) const { return users; }                              //!< The distributions that use the store, in the order in which they started to
        MatrixPointer                       getTransitionProbabilities(const RateMatrix& rm, double t, double rate); //!< The matrix of a branch of length t for a rate category
        bool                                isTimeReversible(void) const { return current.reversible; }         //!< Does the rate matrix satisfy detailed balance?
        void                                rateMatrixMayHaveChanged(void) { may_have_changed = true; }         //!< Compare the rate matrix with the copy at the next call of synchronize
        void                                removeUser(AbstractPhyloIndelProcess* d);                                          //!< A distribution no longer uses the store
        void                                synchronize(const RateMatrix& rm);                                  //!< Make the store agree with the rate matrix; call before asking for matrices

        static std::shared_ptr<TKF91MatrixStore> getStore(const DagNode* rate_matrix_node);                     //!< The store of the distributions with this rate matrix node

    private:

        /** A branch length and a rate, compared bit by bit. */
        struct Key {

            std::uint64_t                   length;                                     //!< The bits of the branch length
            std::uint64_t                   rate;                                       //!< The bits of the rate, 0 for a mean

            bool                            operator==(const Key& k) const { return length == k.length && rate == k.rate; } //!< Are the two keys the same?
        };

        /** The hash value of a key. */
        struct KeyHash {

            size_t                          operator()(const Key& k) const { return (size_t)( (k.length * 0x9E3779B97F4A7C15ULL) ^ (k.rate + 0x7F4A7C15ULL + (k.length << 6) + (k.length >> 2)) ); } //!< The hash value
        };

        typedef std::unordered_map<Key, std::weak_ptr<const Matrix>, KeyHash> MatrixMap;

        /** The matrices computed from one value of the rate matrix. */
        struct MatrixSet {

            size_t                          num_states = 0;                             //!< The number of states
            std::vector<double>             rate_matrix;                                //!< The rates of the rate matrix, by rows (the diagonal is left at 0)
            std::vector<double>             frequencies;                                //!< The stationary frequencies
            bool                            reversible = false;                         //!< Does the rate matrix satisfy detailed balance?
            MatrixMap                       matrices;                                   //!< The matrices, by branch length and rate
            MatrixMap                       mean_matrices;                              //!< The means over the rate categories, by branch length
            size_t                          clean_size = 64;                            //!< The number of entries of matrices at which the entries without a matrix are removed
            size_t                          mean_clean_size = 64;                       //!< The same for mean_matrices
        };

        static void                         clean(MatrixMap& m);                                                //!< Remove the entries whose matrix is no longer held
        static std::shared_ptr<Matrix>      makeMatrix(const RateMatrix& rm, size_t n, double t, double rate);  //!< Compute the matrix of a branch of length t for a rate
        static Key                          makeKey(double t, double rate);                                     //!< The key of a branch length and a rate
        bool                                matches(const MatrixSet& s) const;                                  //!< Was the set computed from the rate matrix that was just read?

        MatrixSet                           current;                                    //!< The matrices of the rate matrix as it is
        MatrixSet                           previous;                                   //!< The matrices of the rate matrix before its last change
        bool                                may_have_changed;                           //!< Compare the rate matrix with the copy at the next call of synchronize
        std::vector<double>                 read_rate_matrix;                           //!< The rates of the rate matrix as just read
        std::vector<double>                 read_frequencies;                           //!< The stationary frequencies as just read
        std::vector<AbstractPhyloIndelProcess*>            users;                                      //!< The distributions that use the store
    };

}

#endif
