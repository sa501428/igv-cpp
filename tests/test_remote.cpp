#include <cstdlib>
#include <functional>
#include <iostream>
#include <string>

#include "igv/igv.hpp"

namespace {

int failures = 0;

void check(bool condition, const char* expression, int line) {
    if (!condition) {
        std::cerr << "failure at line " << line << ": " << expression << '\n';
        ++failures;
    }
}

#define CHECK(expression) check(static_cast<bool>(expression), #expression, __LINE__)

bool throws(const std::function<void()>& action, igv::ErrorCode code) {
    try {
        action();
    } catch (const igv::Error& error) {
        return error.code() == code;
    }
    return false;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) return EXIT_FAILURE;
    const std::string base = argv[1];
    const bool generated = argc > 2 && std::string(argv[2]) == "with-generated";
    try {
        const auto fasta = igv::open_fasta({base + "/tests/data/reference.fa"});
        CHECK(fasta->get({"chr1", 1, 5}) == "CGTA");
        CHECK(fasta->get({"chr1", 2, 6}) == "GTAC");

        const auto alignments = igv::open_alignments({base + "/tests/data/reads.sam"});
        CHECK(alignments->get({"chr1", 1, 3}).size() == 1);
        CHECK(alignments->get({"chr1", 8, 10}).size() == 1);
        const auto variants = igv::open_variants({base + "/tests/data/variants.vcf"});
        CHECK(variants->get({"chr1", 2, 3}).size() == 1);
        const auto bed = igv::open_bed({base + "/tests/data/features.bed"});
        CHECK(bed->get({"chr1", 2, 4}).size() == 1);
        CHECK(bed->get({"chr1", 8, 9}).size() == 1);

        const auto twobit = igv::open_twobit({base + "/igv-main/test/data/twobit/foo.2bit"});
        CHECK(twobit->get({"chr1", 50, 60}).size() == 10);

        const auto bigwig = igv::open_bigwig({base + "/igv-main/test/data/wig/test_fixedStep.bigwig"});
        CHECK(!bigwig->get({"chr19", 5930725, 5930764}).empty());
        CHECK(!bigwig->get({"chr19", 5930726, 5930764}).empty());
        CHECK(bigwig->summarize({"chr19", 5929000, 5932000}, 2).size() == 2);

        const auto bigbed = igv::open_bigbed({base + "/igv-main/test/data/bed/Unigene.sample.nolong.bigbed"});
        CHECK(!bigbed->get({"chr2", 178711403, 179189620}).empty());

        // Resource::http_headers reaches the server for every kind of file,
        // including indexes that htslib would otherwise fetch on its own.
        const std::vector<std::pair<std::string, std::string>> headers{{"X-Igv-Test", "secret"}};
        auto authorized = [&](const std::string& path) {
            igv::Resource resource{.uri = base + "/auth" + path};
            resource.http_headers = headers;
            return resource;
        };
        CHECK(throws([&] { (void)igv::open_bed({base + "/auth/tests/data/features.bed"}); }, igv::ErrorCode::io_error));
        CHECK(igv::open_bed(authorized("/tests/data/features.bed"))->get({"chr1", 2, 4}).size() == 1);
        CHECK(igv::open_variants(authorized("/tests/data/variants.vcf"))->get({"chr1", 2, 3}).size() == 1);
        CHECK(igv::open_alignments(authorized("/tests/data/reads.sam"))->get({"chr1", 1, 3}).size() == 1);
        CHECK(igv::open_twobit(authorized("/igv-main/test/data/twobit/foo.2bit"))->get({"chr1", 50, 60}).size() == 10);
        CHECK(!igv::open_bigwig(authorized("/igv-main/test/data/wig/test_fixedStep.bigwig"))
                   ->get({"chr19", 5930725, 5930764}).empty());
        CHECK(igv::detect_format(authorized("/tests/data/extension-neutral.tsv")) == igv::Format::bed);
        CHECK(throws([&] { (void)igv::open_fasta(authorized("/tests/data/reference.fa")); },
                     igv::ErrorCode::unsupported_format));

        if (generated) {
            const auto bam = igv::open_alignments({base + "/generated/reads.bam"});
            CHECK(bam->indexed());
            CHECK(bam->get({"chr1", 1, 3}).size() == 1);

            const auto private_bam = igv::open_alignments(authorized("/generated/reads.bam"));
            CHECK(private_bam->indexed());
            CHECK(private_bam->get({"chr1", 1, 3}).size() == 1);
            CHECK(private_bam->get({"1", 8, 10}).size() == 1);

            igv::Resource explicit_index = authorized("/generated/reads.bam");
            explicit_index.index_uri = base + "/auth/generated/reads.bam.bai";
            CHECK(igv::open_alignments(explicit_index)->indexed());

            const auto private_vcf = igv::open_variants(authorized("/generated/variants.vcf.gz"));
            CHECK(private_vcf->indexed());
            CHECK(private_vcf->get({"chr1", 2, 3}).size() == 1);
            CHECK(throws([&] { (void)igv::open_alignments({base + "/auth/generated/reads.bam"}); },
                         igv::ErrorCode::io_error));
        }
    } catch (const std::exception& error) {
        std::cerr << "uncaught exception: " << error.what() << '\n';
        return EXIT_FAILURE;
    }
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
