#ifndef ThreadPool_hpp
#define ThreadPool_hpp

#include <thread>
#include <mutex> 
#include <condition_variable>
#include <atomic>
#include <vector>
#include "MathCache.hpp"



class ThreadTask {

    public:
                                ThreadTask(void);
        virtual                ~ThreadTask(void);
        virtual void            run(void) = 0;
};

class LikelihoodTask : public ThreadTask {

    public: 
        virtual                ~LikelihoodTask(void);
        void                    run(void) override {
                                    result = computeLnLikelihood();
                                }
        double                  getResult(void) const { return result; }
        
    protected:
        virtual double          computeLnLikelihood(void) = 0;
        
    private:
        double                  result;
};

class TransitionProbabilityTask : public ThreadTask {

    public:
        virtual                ~TransitionProbabilityTask(void);
        void                    run(void) override {
                                    computeTransitionProbabilities();
                                }
    
    protected:
        virtual void            computeTransitionProbabilities(void) = 0;
};

class ThreadPool {

    public:
        explicit                ThreadPool(void);
                               ~ThreadPool(void);
        void                    pushTask(ThreadTask* task);
        void                    wait(void);
        int                     getThreadCount(void) const { return threadCount; }

    private:
        void                    worker(void);
        ThreadTask*             popTask(void);
        void                    growQueue(void);
        static constexpr size_t initialQueueCapacity = 1024;    // the circular buffer starts with this many slots and doubles when it is full
        size_t                  queueCapacity = initialQueueCapacity;   // the number of slots; always a power of 2 for fast modulo via bitwise AND
        size_t                  queueMask = initialQueueCapacity - 1;
        std::atomic<size_t>     tasksInFlight;                  // tasks queued + tasks being executed
        size_t                  queueHead;                      // next slot to read from
        size_t                  queueTail;                      // next slot to write to
        size_t                  queueSize;                      // current number of tasks in queue
        std::thread*            threads;
        int                     threadCount;                    // 4 bytes
        std::mutex              mutex;                          // single mutex protects the queue
        std::condition_variable taskAvailable;                  // signaled when queue non-empty
        std::condition_variable allComplete;                    // signaled when tasksInFlight hits 0
        std::atomic<bool>       running;                        // 1 byte
        std::vector<ThreadTask*> taskQueue = std::vector<ThreadTask*>(initialQueueCapacity, nullptr);   // circular buffer for tasks
};


#endif
