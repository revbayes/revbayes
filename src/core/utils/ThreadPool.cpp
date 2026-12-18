#include "ThreadPool.h"

#include <string>

#include "RbException.h"

using namespace RevBayesCore;

namespace
{
    // the index of this thread: 0 unless the thread is a worker thread of a pool
    thread_local size_t thread_index = 0;
}


ThreadPool::ThreadPool(size_t n) :
    num_threads( 1 ),
    num_jobs_unfinished( 0 ),
    stopping( false )
{
    setNumThreads( n );
}


ThreadPool::~ThreadPool(void)
{
    stopWorkers();
}


/**
 * Record that a job of batch b is done, with the exception it threw, if any.
 * The caller holds the mutex.
 */
void ThreadPool::finishJob(const std::shared_ptr<BatchState>& b, std::exception_ptr e)
{
    --b->num_running;
    --num_jobs_unfinished;

    if ( e != nullptr )
    {
        if ( b->error == nullptr )
        {
            b->error = e;
        }

        // the jobs of this batch that have not started are not run
        num_jobs_unfinished -= b->pending.size();
        b->pending.clear();
    }

    if ( b->pending.empty() && b->num_running == 0 )
    {
        b->done.notify_all();
    }
}


size_t ThreadPool::getHardwareThreads(void)
{
    size_t n = std::thread::hardware_concurrency();
    return n == 0 ? 1 : n;
}


size_t ThreadPool::getNumThreads(void) const
{
    return num_threads.load();
}


size_t ThreadPool::getThreadIndex(void)
{
    return thread_index;
}


ThreadPool& ThreadPool::global(void)
{
    static ThreadPool pool( 1 );
    return pool;
}


void ThreadPool::setNumThreads(size_t n)
{
    if ( n == 0 )
    {
        throw RbException("The number of threads must be at least 1.");
    }
    if ( thread_index != 0 )
    {
        throw RbException("The number of threads cannot be changed by a job of a thread pool.");
    }

    {
        std::lock_guard<std::mutex> lock(mutex);
        if ( num_jobs_unfinished != 0 )
        {
            throw RbException("The number of threads cannot be changed while jobs of the thread pool are not done.");
        }
        if ( n == workers.size() + 1 )
        {
            return;
        }
    }

    stopWorkers();
    startWorkers( n - 1 );
}


void ThreadPool::startWorkers(size_t n)
{
    try
    {
        for (size_t i = 0; i < n; ++i)
        {
            workers.emplace_back( &ThreadPool::work, this, i + 1 );
        }
    }
    catch (...)
    {
        num_threads.store( workers.size() + 1 );
        throw RbException("Could not start " + std::to_string(n) + " threads for the thread pool.");
    }
    num_threads.store( workers.size() + 1 );
}


void ThreadPool::stopWorkers(void)
{
    {
        std::lock_guard<std::mutex> lock(mutex);
        stopping = true;
        num_threads.store( 1 );
    }
    work_available.notify_all();

    for (size_t i = 0; i < workers.size(); ++i)
    {
        workers[i].join();
    }
    workers.clear();

    std::lock_guard<std::mutex> lock(mutex);
    stopping = false;
}


/**
 * What a worker thread does: run jobs until the pool stops.
 */
void ThreadPool::work(size_t index)
{
    thread_index = index;

    std::unique_lock<std::mutex> lock(mutex);
    while ( true )
    {
        work_available.wait( lock, [this]() { return stopping || ready.empty() == false; } );
        if ( ready.empty() )
        {
            // the pool is stopping and no jobs are left for the worker threads
            return;
        }

        std::shared_ptr<BatchState> b = ready.front();
        if ( b->pending.empty() )
        {
            // the thread that waits for this batch ran its last jobs
            ready.pop_front();
            b->queued = false;
            continue;
        }

        Job job = std::move( b->pending.front() );
        b->pending.pop_front();
        if ( b->pending.empty() )
        {
            ready.pop_front();
            b->queued = false;
        }
        ++b->num_running;

        // the job runs without the mutex
        lock.unlock();
        std::exception_ptr e;
        try
        {
            job();
        }
        catch (...)
        {
            e = std::current_exception();
        }
        job = nullptr;
        lock.lock();

        finishJob( b, e );
    }
}


ThreadPool::Batch::Batch(ThreadPool& p) :
    pool( p ),
    state( std::make_shared<BatchState>() )
{
}


ThreadPool::Batch::~Batch(void)
{
    try
    {
        wait();
    }
    catch (...)
    {
        // a destructor does not throw; call wait() to see the exception of a job
    }
}


void ThreadPool::Batch::add(Job job)
{
    bool wake = false;
    {
        std::lock_guard<std::mutex> lock(pool.mutex);
        state->pending.push_back( std::move(job) );
        ++pool.num_jobs_unfinished;

        // without worker threads the job waits for the thread that calls wait()
        if ( pool.num_threads.load() > 1 )
        {
            if ( state->queued == false )
            {
                pool.ready.push_back( state );
                state->queued = true;
            }
            wake = true;
        }
    }

    if ( wake )
    {
        pool.work_available.notify_one();
    }
}


void ThreadPool::Batch::wait(void)
{
    std::unique_lock<std::mutex> lock(pool.mutex);
    while ( true )
    {
        if ( state->pending.empty() == false )
        {
            // this thread runs the jobs of its batch that no worker thread has taken;
            // it never runs jobs of another batch
            Job job = std::move( state->pending.front() );
            state->pending.pop_front();
            ++state->num_running;

            lock.unlock();
            std::exception_ptr e;
            try
            {
                job();
            }
            catch (...)
            {
                e = std::current_exception();
            }
            job = nullptr;
            lock.lock();

            pool.finishJob( state, e );
            continue;
        }

        if ( state->num_running == 0 )
        {
            break;
        }

        state->done.wait( lock );
    }

    if ( state->queued )
    {
        std::deque<std::shared_ptr<BatchState> >::iterator it = std::find( pool.ready.begin(), pool.ready.end(), state );
        if ( it != pool.ready.end() )
        {
            pool.ready.erase( it );
        }
        state->queued = false;
    }

    std::exception_ptr e = state->error;
    state->error = nullptr;
    lock.unlock();

    if ( e != nullptr )
    {
        std::rethrow_exception( e );
    }
}
