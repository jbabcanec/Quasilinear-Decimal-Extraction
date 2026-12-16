// Control for the text output from y-cruncher custom pi -compress:0.
// This is a file lookup, not an implementation of digit extraction.
// The supported file starts with "3." followed by unbroken ASCII digits.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) {
    try {
        if(argc!=3) throw std::invalid_argument("usage: decimal_file_window FILE POSITION");
        const std::string input=argv[2];
        if(input.empty() || input.find_first_not_of("0123456789")!=std::string::npos)
            throw std::invalid_argument("decimal position expected");
        const auto n=std::stoull(input);
        if(!n || n>1000000000) throw std::out_of_range("unsupported position");
        const auto t=std::chrono::steady_clock::now();
        std::unique_ptr<std::FILE,decltype(&std::fclose)> file(std::fopen(argv[1],"rb"),&std::fclose);
        if(!file || std::fgetc(file.get())!='3' || std::fgetc(file.get())!='.' ||
           std::fseek(file.get(),static_cast<long>(n+1),SEEK_SET)!=0)
            throw std::runtime_error("expected plain decimal text starting with 3.");
        std::array<char,12> digits;
        if(std::fread(digits.data(),1,digits.size(),file.get())!=digits.size() ||
           !std::all_of(digits.begin(),digits.end(),[](char c){return c>='0' && c<='9';}))
            throw std::runtime_error("missing or invalid decimal window");
        const double ms=std::chrono::duration<double,std::milli>(
            std::chrono::steady_clock::now()-t).count();
        std::cout.write(digits.data(),digits.size())<<'\n';
        std::cerr<<"{\"N\":"<<n<<",\"lookup_ms\":"<<ms<<"}\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}

