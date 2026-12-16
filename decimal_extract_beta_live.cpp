// Query an already prepared row of the direct beta extractor.
// Build with the flags for decimal_extract_beta.cpp. No files are written.
#define BETA_LIBRARY
#include "decimal_extract_beta.cpp"

int main(int argc,char** argv) {
    using namespace beta;
    try {
        if(argc<2 || argc>3)
            throw std::invalid_argument("usage: extract_beta_live TOP_POSITION [THREADS]");
        const auto top=number(argv[1],257,700000001);
        const auto threads=argc==3 ? number(argv[2],1,256) :
                           std::max(1u,std::min(16u,std::thread::hardware_concurrency()));
        constexpr u32 guard=96,leaf=192;
#ifdef USE_FLINT
        flint_set_num_threads(threads);
#endif
        if(threads>1) workers().grow(threads);
        Table table;
        Stats setup;
        const u32 v=row_for(top-1,guard);
        const u32 low=std::max(257u,1+v/2);
        u32 high=top,limit=700000001;
        while(high<limit) {
            const u32 mid=high+(limit-high+1)/2;
            if(row_for(mid-1,guard)<=v) high=mid;
            else limit=mid-1;
        }
        prepare(table,v,threads,leaf,setup);
        std::cerr<<"Prepared "<<table.values.size()<<" prime residues in "<<setup.setup<<" s.\n"
                 <<"Enter positions from "<<low<<" through "<<high<<", or q to quit.\n";
        std::string word;
        while(std::cin>>word && word!="q" && word!="quit") {
            u32 position=0;
            try { position=number(word,low,high); }
            catch(const std::exception&) {
                std::cerr<<"Expected a position from "<<low<<" through "<<high<<".\n";
                continue;
            }
            Stats s;
            const auto digits=extract(position,guard,threads,leaf,false,s,&table,v);
            if(s.setup!=0 || s.padded) throw std::logic_error("unexpected setup during query");
            std::cout<<position<<" "<<digits<<std::endl;
            std::cerr<<"Certified in "<<s.total*1000<<" ms.\n";
        }
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
