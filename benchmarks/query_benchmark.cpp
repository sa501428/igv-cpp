#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <string_view>
#include <variant>

#include "igv/igv.hpp"

int main(int argc, char** argv) {
    if (argc != 6) {
        std::cerr << "usage: igv_cpp_query_benchmark FILE CONTIG START END ITERATIONS\n";
        return EXIT_FAILURE;
    }
    try {
        const igv::GenomicInterval interval{
            argv[2], std::stoll(argv[3]), std::stoll(argv[4])};
        const auto iterations = std::stoll(argv[5]);
        if (iterations <= 0) return EXIT_FAILURE;
        auto reader = igv::open_reader({argv[1]});
        std::size_t records = 0;
        const auto begin = std::chrono::steady_clock::now();
        for (std::int64_t i = 0; i < iterations; ++i) {
            records += std::visit([&](auto& typed_reader) {
                return typed_reader->get(interval).size();
            }, reader);
        }
        const auto elapsed = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - begin).count();
        std::cout << "queries=" << iterations << " records=" << records
                  << " elapsed_ms=" << elapsed
                  << " ms_per_query=" << elapsed / static_cast<double>(iterations) << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
