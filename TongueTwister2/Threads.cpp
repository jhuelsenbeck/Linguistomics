#include "Threads.hpp"
#include "Msg.hpp"

ThreadTask::ThreadTask(void) {
}

ThreadTask::~ThreadTask(void) {
}

LikelihoodTask::~LikelihoodTask(void) {
}

TransitionProbabilityTask::~TransitionProbabilityTask(void) {
}


#if 1

// Threaded version
ThreadPool::ThreadPool(void) :
    tasksInFlight(0),
    queueHead(0),
    queueTail(0),
    queueSize(0),
    threadCount(std::thread::hardware_concurrency()),
    running(true) {

    threads = new std::thread[threadCount];
    
    // spawn worker threads
    for (int i = 0; i < threadCount; i++)
        threads[i] = std::thread(&ThreadPool::worker, this);
}

ThreadPool::~ThreadPool(void) {

    // wait for all pending work to complete
    wait();
    
    // signal shutdown
    {
        std::lock_guard<std::mutex> lock(mutex);
        running = false;
    }
    
    // wake all workers so they can exit
    taskAvailable.notify_all();
    
    // join all threads
    if (threads)
        {
        for (int i = 0; i < threadCount; i++)
            threads[i].join();
        delete [] threads;
        }
}

void ThreadPool::pushTask(ThreadTask* task) {

    std::lock_guard<std::mutex> lock(mutex);
    
    // a full queue gets twice the room
    if (queueSize >= queueCapacity)
        growQueue();
    
    // add to circular buffer (fast modulo via bitmask)
    taskQueue[queueTail] = task;
    queueTail = (queueTail + 1) & queueMask;
    ++queueSize;
    ++tasksInFlight;
    
    // wake one waiting worker
    taskAvailable.notify_one();
}

/* Double the size of the circular buffer. The tasks keep their order. The
   caller holds the mutex. */
void ThreadPool::growQueue(void) {

    std::vector<ThreadTask*> bigger(2 * queueCapacity, nullptr);
    for (size_t i = 0; i < queueSize; i++)
        bigger[i] = taskQueue[(queueHead + i) & queueMask];
    taskQueue.swap(bigger);
    queueHead = 0;
    queueTail = queueSize;
    queueCapacity *= 2;
    queueMask = queueCapacity - 1;
}

ThreadTask* ThreadPool::popTask(void) {

    std::unique_lock<std::mutex> lock(mutex);
    
    // wait until there's a task OR we're shutting down
    taskAvailable.wait(lock, [this] {
        return queueSize > 0 || !running;
    });
    
    // check shutdown condition
    if (!running && queueSize == 0)
        return nullptr;
    
    // pop from circular buffer
    ThreadTask* task = taskQueue[queueHead];
    queueHead = (queueHead + 1) & queueMask;
    --queueSize;
    
    return task;
}

void ThreadPool::wait(void) {

    std::unique_lock<std::mutex> lock(mutex);
    
    // block until all tasks are complete (no spinning)
    allComplete.wait(lock, [this] {
        return tasksInFlight == 0;
    });
}

void ThreadPool::worker(void) {

    // each worker has its own MathCache (no sharing)
    MathCache cache;
    
    while (running)
        {
        ThreadTask* task = popTask();
        
        if (task)
            {
            // execute outside any lock -- this is where parallelism happens
            try
                {
                task->run();
                }
            catch (const std::exception& e)
                {
                std::cerr << "EXCEPTION in task: " << e.what() << std::endl;
                }
            catch (...)
                {
                std::cerr << "UNKNOWN EXCEPTION in task" << std::endl;
                }
            
            // decrement in-flight count and potentially wake wait()
            // MUST hold mutex to synchronize with wait()
            {
            std::lock_guard<std::mutex> lock(mutex);
            size_t remaining = --tasksInFlight;
            if (remaining == 0)
                allComplete.notify_all();
            }
            }
        // no yield() here -- immediately try to get next task
        }
}

#else

// Serial version (for debugging or single-threaded builds)
ThreadPool::ThreadPool(void):
    queueHead(0),
    queueTail(0),
    queueSize(0),
    threadCount(1),
    tasksInFlight(0),
    running(false),
    threads(nullptr)
{
}

ThreadPool::~ThreadPool(void) {
}

void ThreadPool::pushTask(ThreadTask* task) {

    // execute immediately in serial mode
    task->run();
}

void ThreadPool::growQueue(void) {
}

ThreadTask* ThreadPool::popTask(void) {

    return nullptr;
}

void ThreadPool::wait(void) {

    // Nothing to wait for in serial mode - tasks execute synchronously
}

void ThreadPool::worker(void) {
}

#endif
