#include <cstdlib>
#include <iostream>
#include <string>

#include "igv/igv.hpp"

int main(int argc, char** argv) {
    if (argc != 2) return EXIT_FAILURE;
    const std::string base = argv[1];
    try {
        const auto fasta = igv::open_fasta({base + "/tests/data/reference.fa"});
        if (fasta->get({"chr1", 1, 5}) != "CGTA") return EXIT_FAILURE;
        if (fasta->get({"chr1", 2, 6}) != "GTAC") return EXIT_FAILURE;

        const auto alignments = igv::open_alignments({base + "/tests/data/reads.sam"});
        if (alignments->get({"chr1", 1, 3}).size() != 1) return EXIT_FAILURE;
        const auto variants = igv::open_variants({base + "/tests/data/variants.vcf"});
        if (variants->get({"chr1", 2, 3}).size() != 1) return EXIT_FAILURE;

        const auto twobit = igv::open_twobit({base + "/igv-main/test/data/twobit/foo.2bit"});
        if (twobit->get({"chr1", 50, 60}).size() != 10) return EXIT_FAILURE;

        const auto bigwig = igv::open_bigwig({base + "/igv-main/test/data/wig/test_fixedStep.bigwig"});
        if (bigwig->get({"chr19", 5930725, 5930764}).empty()) return EXIT_FAILURE;
        if (bigwig->get({"chr19", 5930726, 5930764}).empty()) return EXIT_FAILURE;

        const auto bigbed = igv::open_bigbed({base + "/igv-main/test/data/bed/Unigene.sample.nolong.bigbed"});
        if (bigbed->get({"chr2", 178711403, 179189620}).empty()) return EXIT_FAILURE;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
