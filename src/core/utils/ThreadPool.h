#ifndef ThreadPool_H
#define ThreadPool_H

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <deque>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

namespace RevBayesCore {

    /**
     * @brief A pool of threads that run jobs.
     *
     * The pool has a fixed number of threads. One of them is the thread that
     * hands in the jobs (the caller); the others are worker threads that the
     * pool starts. A pool of one thread has no worker threads. In that case, 
     * the caller runs every job itself, in the order in which the jobs were handed in.
     *
     * Most code should use the pool of the program, ThreadPool::global(). Its
     * number of threads is the option "numThreads" (see RbSettings), which is 1
     * unless the user changes it.
     *
     * There are two ways to use a pool.
     *
     * 1. A loop whose iterations do not depend on each other:
     *
     *        ThreadPool::global().parallelFor(0, n, [&](size_t i) { result[i] = work(i); });
     *
     * 2. A batch of jobs:
     *
     *        ThreadPool::Batch batch;
     *        for (size_t i = 0; i < n; ++i)
     *            batch.add( [&, i]() { result[i] = work(i); } );
     *        batch.wait();
     *
     * Both return only when every job is done. If a job throws an exception,
     * the first exception is thrown again in the caller, by parallelFor or by
     * Batch::wait.
     *
     * The jobs of a batch run at the same time, so:
     * 
     * - A job may write only to memory that no other job reads or writes
     *   (for example element i of a vector that has its final size).
     *   
     * - A job must not draw random numbers from GLOBAL_RNG.
     * 
     * - A job must not ask a DAG node for its value, touch, keep, or restore a
     *   DAG node, or change the model in any other way. Get the values the
     *   jobs need before the jobs start.
     *   
     * - A job must not write to the screen or to a file that another job
     *   writes to, and must not call MPI.
     *   
     * - A job may use the pool itself (a loop inside a loop). The thread that
     *   waits for a batch runs the jobs of that batch, so this cannot block.
     *
     * The results must not depend on the number of threads. Write the jobs so
     * that the same numbers are computed whichever thread runs a job, and
     * combine the results in a fixed order after the jobs are done (i.e., add the
     * elements of result[] in a loop; do not add to a shared sum in the jobs).
     *
     * Memory that a job needs for its own work can be kept for each thread:
     * getThreadIndex() is a number less than getNumThreads() that no two threads
     * running jobs of the same pool share.
     */
    class ThreadPool {

    private:

        struct BatchState;

    public:

        typedef std::function<void(void)>               Job;

        /**
         * @brief A group of jobs that are waited for together (as a batch).
         *
         * Jobs of different batches do not wait for each other.
         */
        class Batch {

        public:
            explicit                                    Batch(ThreadPool& p = ThreadPool::global());
                                                       ~Batch(void);                                    //!< Waits for the jobs; an exception of a job that wait() has not thrown is dropped.
                                                        Batch(const Batch&) = delete;
            Batch&                                      operator=(const Batch&) = delete;

            void                                        add(Job job);                                   //!< Hand in a job. It may start at once.
            void                                        wait(void);                                     //!< Return when every job of this batch is done. Throws the first exception of a job.

        private:
            ThreadPool&                                 pool;
            std::shared_ptr<BatchState>                 state;
        };

        explicit                                        ThreadPool(size_t n = 1);
                                                       ~ThreadPool(void);
                                                        ThreadPool(const ThreadPool&) = delete;
        ThreadPool&                                     operator=(const ThreadPool&) = delete;

        static ThreadPool&                              global(void);                                   //!< The pool of the program.
        static size_t                                   getHardwareThreads(void);                       //!< The number of threads the machine runs at the same time (at least 1).
        static size_t                                   getThreadIndex(void);                           //!< 0 for a thread that is not a worker thread of a pool; 1, 2, ... for the worker threads.

        size_t                                          getNumThreads(void) const;                      //!< The number of threads that run jobs, the caller included.
        void                                            setNumThreads(size_t n);                        //!< Change the number of threads. Not allowed while jobs are running.

        /**
         * Call f(i) for every i from begin up to, but not including, end, and
         * return when all calls are done. The calls are shared among the
         * threads of the pool in pieces of `grain` successive values of i;
         * use a larger grain when one call is very short.
         */
        template <class Function>
        void                                            parallelFor(size_t begin, size_t end, Function&& f, size_t grain = 1);

    private:

        struct BatchState {
            std::deque<Job>                             pending;                                        //!< Jobs that have not started.
            size_t                                      num_running = 0;                                //!< Jobs that have started and are not done.
            bool                                        queued = false;                                 //!< Is this batch in the list of batches with jobs for the worker threads?
            std::exception_ptr                          error;                                          //!< The first exception of a job.
            std::condition_variable                     done;                                           //!< Signals that no job of the batch is pending or running.
        };

        void                                            finishJob(const std::shared_ptr<BatchState>& b, std::exception_ptr e);
        void                                            startWorkers(size_t n);
        void                                            stopWorkers(void);
        void                                            work(size_t index);

        mutable std::mutex                              mutex;                                          //!< Protects every member below and the states of the batches.
        std::condition_variable                         work_available;
        std::deque<std::shared_ptr<BatchState> >        ready;                                          //!< Batches that may have pending jobs.
        std::vector<std::thread>                        workers;
        std::atomic<size_t>                             num_threads;
        size_t                                          num_jobs_unfinished;
        bool                                            stopping;
    };


    template <class Function>
    void ThreadPool::parallelFor(size_t begin, size_t end, Function&& f, size_t grain)
    {
        if ( end <= begin )
        {
            return;
        }
        if ( grain == 0 )
        {
            grain = 1;
        }

        size_t num_pieces = (end - begin + grain - 1) / grain;
        size_t num_shares = std::min( getNumThreads(), num_pieces );

        if ( num_shares <= 1 )
        {
            for (size_t i = begin; i < end; ++i)
            {
                f(i);
            }
            return;
        }

        // every share takes the next piece until none is left
        std::atomic<size_t> next_piece(0);
        std::atomic<bool>   failed(false);
        auto share = [&]()
        {
            while ( failed.load() == false )
            {
                size_t piece = next_piece.fetch_add(1);
                if ( piece >= num_pieces )
                {
                    break;
                }
                size_t first = begin + piece * grain;
                size_t last  = std::min( end, first + grain );
                try
                {
                    for (size_t i = first; i < last; ++i)
                    {
                        f(i);
                    }
                }
                catch (...)
                {
                    failed.store(true);
                    throw;
                }
            }
        };

        // the caller takes one share itself
        std::exception_ptr error;
        Batch batch(*this);
        for (size_t s = 1; s < num_shares; ++s)
        {
            batch.add( share );
        }
        try
        {
            share();
        }
        catch (...)
        {
            error = std::current_exception();
        }
        try
        {
            batch.wait();
        }
        catch (...)
        {
            if ( error == nullptr )
            {
                error = std::current_exception();
            }
        }
        if ( error != nullptr )
        {
            std::rethrow_exception(error);
        }
    }

}

#endif
