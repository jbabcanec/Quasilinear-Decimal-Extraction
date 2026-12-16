#pragma once
// Use the same FLINT worker pool for tree nodes and transforms. The caller
// takes work too. A group may receive fewer workers during an overlap.
template<class Body>
static void parallel_for(std::size_t count,unsigned threads,Body body) {
    if(threads<=1 || count<=1) {
        for(std::size_t i=0;i<count;++i) body(i);
        return;
    }
    thread_pool_handle* handles=nullptr;
    const int got=static_cast<int>(flint_request_threads(&handles,std::min<std::size_t>(threads,count)));
    const int spare=static_cast<int>(threads)/(got+1)-1;
    std::atomic<std::size_t> next{0};
    std::exception_ptr failure;
    std::mutex guard;
    auto work=[&]{
        try {
            for(;;) {
                auto i=next.fetch_add(1,std::memory_order_relaxed);
                if(i>=count) break;
                body(i);
            }
        }catch(...) {
            std::lock_guard<std::mutex> hold(guard);
            if(!failure) failure=std::current_exception();
        }
    };
    auto call=[](void* p){ (*static_cast<decltype(work)*>(p))(); };
    for(int i=0;i<got;++i) thread_pool_wake(global_thread_pool,handles[i],spare,call,&work);
    const int old=flint_set_num_workers(spare);
    work();
    flint_reset_num_workers(old);
    for(int i=0;i<got;++i) thread_pool_wait(global_thread_pool,handles[i]);
    flint_give_back_threads(handles,got);
    if(failure)std::rethrow_exception(failure);
}
