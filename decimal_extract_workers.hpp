#pragma once
#include <list>

static bool classic=false;
template<class Body>
static void classic_parallel_for(std::size_t count,unsigned threads,Body body) {
    if(threads<=1 || count<=1) { for(std::size_t i=0;i<count;++i) body(i); return; }
    std::atomic<std::size_t> next{0};
    std::exception_ptr failure;
    std::mutex guard;
    // With FLINT, a task may use the workers its siblings leave idle.
    const std::size_t active=std::min<std::size_t>(threads,count);
    const int nested=static_cast<int>(threads/active)-1;
    auto worker=[&]() {
#ifdef USE_FLINT
        const int previous=flint_set_num_workers(nested);
#endif
        for(;;) {
            const std::size_t i=next.fetch_add(1,std::memory_order_relaxed);
            if(i>=count) break;
            try { body(i); }
            catch(...) {
                std::lock_guard<std::mutex> lock(guard);
                if(!failure) failure=std::current_exception();
            }
        }
#ifdef USE_FLINT
        flint_reset_num_workers(previous);
#else
        (void)nested;
#endif
    };
    const unsigned extra=static_cast<unsigned>(active)-1;
    std::vector<std::thread> pool;
    pool.reserve(extra);
    for(unsigned t=0;t<extra;++t) pool.emplace_back(worker);
    worker();
    for(auto& thread:pool) thread.join();
    if(failure) std::rethrow_exception(failure);
}


// Each group has a coordinating caller and a queue of work shared with
// the other groups. Reuse the workers across all levels (including the
// per-thread GMP allocator and FLINT's cached transform tables).
class Workers {
    std::mutex mutex;
    std::condition_variable ready;
    std::list<std::function<void()>> queue;
    std::vector<std::thread> threads;
    bool stop=false;
    void loop() {
        for(;;) {
            std::function<void()> f;
            {
                std::unique_lock<std::mutex> lock(mutex);
                ready.wait(lock,[&]{return stop || !queue.empty();});
                if(stop && queue.empty()) break;
                f=std::move(queue.front()); queue.pop_front();
            }
            f();
        }
#ifdef USE_FLINT
        flint_cleanup();
#endif
    }
public:
    void grow(unsigned count) {
        if(threads.size()>=count) return;
        while(threads.size()<count) threads.emplace_back([this]{loop();});
    }
    void submit(std::size_t count,const std::function<void()>& fn) {
        // Allocate before publishing any closures that refer to the caller.
        std::list<std::function<void()>> pending(count,fn);
        {
            std::lock_guard<std::mutex> lock(mutex);
            queue.splice(queue.end(),pending);
        }
        ready.notify_all();
    }
    ~Workers() {
        { std::lock_guard<std::mutex> lock(mutex); stop=true; }
        ready.notify_all();
        for(auto& t:threads) t.join();
    }
};
static Workers& workers() { static Workers w; return w; }
template<class Body>
static void parallel_for(std::size_t count,unsigned threads,Body body) {
    if(classic) return classic_parallel_for(count,threads,body);
    if(threads<=1 || count<=1) { for(std::size_t i=0;i<count;++i) body(i); return; }
    const std::size_t active=std::min<std::size_t>(threads,count);
    const int nested=static_cast<int>(threads/active)-1;
    std::atomic<std::size_t> next{0};
    std::exception_ptr failure;
    std::mutex guard;
    std::condition_variable done;
    std::size_t remaining=active;
    auto worker=[&]() {
#ifdef USE_FLINT
        const int previous=flint_set_num_workers(nested);
#endif
        for(;;) {
            const std::size_t i=next.fetch_add(1,std::memory_order_relaxed);
            if(i>=count) break;
            try { body(i); }
            catch(...) {
                std::lock_guard<std::mutex> lock(guard);
                if(!failure) failure=std::current_exception();
            }
        }
#ifdef USE_FLINT
        flint_reset_num_workers(previous);
#else
        (void)nested;
#endif
        std::lock_guard<std::mutex> lock(guard);
        if(--remaining==0) done.notify_one();
    };
    workers().submit(active,worker);
    std::unique_lock<std::mutex> lock(guard);
    done.wait(lock,[&]{return remaining==0;});
    if(failure) std::rethrow_exception(failure);
}
