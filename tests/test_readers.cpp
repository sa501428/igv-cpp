#include <cstdlib>
#include <filesystem>
#include <fstream>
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

std::string path(const char* name) {
    return (std::filesystem::path(IGVCPP_TEST_DATA) / name).string();
}

void test_assemblies() {
    const auto hg38 = igv::Assembly::builtin("hg38");
    CHECK(hg38.sequences().size() == 25);
    CHECK(hg38.length("chr1") == 248956422);
    CHECK(hg38.length("1") == 248956422);
    CHECK(hg38.canonical_name("MT") == "chrM");
    auto opened = igv::open_reader({path("features.bed")});
    CHECK(std::holds_alternative<std::unique_ptr<igv::FeatureReader>>(opened));
}

void test_fasta() {
    const auto reader = igv::open_fasta({path("reference.fa")});
    CHECK(reader->sequences().size() == 2);
    CHECK(reader->get({"chr1", 1, 5}) == "CGTA");
    CHECK(reader->get({"chr1", 1, 5}) == "CGTA");
}

void test_features() {
    const auto bed = igv::open_bed({path("features.bed")});
    const auto first = bed->get({"chr1", 2, 4});
    const auto second = bed->get({"chr1", 8, 9});
    CHECK(bed->header_lines().size() == 1);
    CHECK(first.size() == 1);
    CHECK(first[0].name == "feature1");
    CHECK(first[0].blocks.size() == 2);
    CHECK(second.size() == 1);
    const auto all = bed->read_all();
    const auto capped = bed->read_all(1);
    CHECK(all.records.size() == 3);
    CHECK(!all.truncated);
    CHECK(capped.records.size() == 1);
    CHECK(capped.truncated);

    const auto tolerant = igv::open_bed({path("malformed-features.bed")})->read_all();
    CHECK(tolerant.records.size() == 2);
    CHECK(tolerant.skipped_records == 1);

    auto inferred = igv::open_reader({path("extension-neutral.tsv")});
    CHECK(std::holds_alternative<std::unique_ptr<igv::FeatureReader>>(inferred));
    const auto& inferred_bed = std::get<std::unique_ptr<igv::FeatureReader>>(inferred);
    CHECK(inferred_bed->read_all().records.size() == 2);

    const auto cytobands = igv::open_cytoband({.uri = path("cytobands.txt"), .format = "cytoband"});
    const auto all_cytobands = cytobands->read_all();
    CHECK(all_cytobands.records.size() == 3);
    CHECK(all_cytobands.records[1].name == "p12");
    CHECK(all_cytobands.records[1].attributes.at("stain") == "gpos50");

    const auto gff = igv::open_gff({path("features.gff3")});
    const auto genes = gff->get({"chr1", 1, 2});
    CHECK(genes.size() == 1);
    CHECK(genes[0].interval.start == 1);
    CHECK(genes[0].name == "Example");

    const auto peaks = igv::open_peak({path("peaks.narrowPeak")});
    const auto peak = peaks->get({"chr1", 2, 3});
    CHECK(peak.size() == 1);
    CHECK(peak[0].attributes.at("signalValue") == "12.5");

    const auto genepred = igv::open_genepred({path("genes.refFlat")});
    const auto transcripts = genepred->get({"chr1", 3, 8});
    CHECK(transcripts.size() == 1);
    CHECK(transcripts[0].name == "tx1");
    CHECK(transcripts[0].blocks.size() == 2);

    const auto psl = igv::open_psl({path("mapping.psl")});
    CHECK(psl->get({"chr1", 2, 3})[0].blocks.size() == 2);
    const auto paf = igv::open_paf({path("mapping.paf")});
    CHECK(paf->get({"chr1", 2, 3})[0].attributes.at("NM") == "1");
}

void test_signals() {
    const auto bedgraph = igv::open_bedgraph({path("signal.bedgraph")});
    CHECK(bedgraph->get({"chr1", 2, 4}).size() == 2);
    CHECK(bedgraph->get({"chr1", 6, 7})[0].value == 2.5);
    const auto bedgraph_records = bedgraph->read_all();
    CHECK(bedgraph_records.records.size() == 3);
    CHECK(bedgraph_records.header_lines == std::vector<std::string>{"track type=bedGraph"});

    const auto wig = igv::open_wig({path("signal.wig")});
    const auto chr1 = wig->get({"chr1", 0, 10});
    const auto chr2 = wig->get({"chr2", 0, 10});
    CHECK(chr1.size() == 2);
    CHECK(chr1[0].interval.start == 1);
    CHECK(chr2.size() == 2);
    CHECK(chr2[1].interval.start == 2);
    const auto wig_records = wig->read_all();
    CHECK(wig_records.records.size() == 4);
    CHECK(wig_records.header_lines == std::vector<std::string>{"track type=wiggle_0"});
}

void test_review_regressions() {
    const igv::GenomicInterval full{"chr1", 0, 10}, empty{"chr1", 3, 3};
    CHECK(!empty.overlaps(full));
    CHECK(!full.overlaps(empty));
    CHECK(igv::open_bed({path("features.bed")})->get(empty).empty());
    CHECK(igv::open_bedgraph({path("signal.bedgraph")})->get(empty).empty());
    CHECK(igv::open_wig({path("signal.wig")})->get(empty).empty());
    CHECK(igv::open_alignments({path("reads.sam")})->get(empty).empty());
    CHECK(igv::open_variants({path("variants.vcf")})->get(empty).empty());
    CHECK(igv::open_bedpe({path("interactions.bedpe")})->get(empty).empty());
#ifdef IGVCPP_GENERATED_DATA
    const auto bam_path = (std::filesystem::path(IGVCPP_GENERATED_DATA) / "reads.bam").string();
    CHECK(igv::open_alignments({bam_path})->get(empty).empty());
#endif

    const auto dir = std::filesystem::temp_directory_path() / "igv-cpp-review-regressions";
    std::filesystem::create_directories(dir);
    const auto wig_path = (dir / "invalid.wig").string();
    for (const std::string input : {
             "fixedStep chrom=chr1 start=0 step=1\n1\n",
             "fixedStep chrom=chr1 start=1 step=0\n1\n",
             "variableStep chrom=chr1 span=-1\n2 1\n",
             "variableStep chrom=chr1\n-9223372036854775808 1\n",
             "variableStep chrom=chr1 span=2\n9223372036854775807 1\n"}) {
        { std::ofstream file(wig_path); file << input; }
        bool rejected = false;
        try { (void)igv::open_wig({wig_path})->read_all(); }
        catch (const igv::Error& error) { rejected = error.code() == igv::ErrorCode::malformed_data; }
        CHECK(rejected);
    }
    { std::ofstream file(wig_path); file << "track type=wiggle_0\n  \t\nfixedStep chrom=chr1 start=1 step=1\n  2 \n \t\n3\n"; }
    const auto spaced = igv::open_wig({wig_path})->read_all();
    CHECK(spaced.records.size() == 2);
    CHECK(spaced.records[1].interval.start == 1 && spaced.records[1].value == 3);
    const auto bg_path = (dir / "empty.bedgraph").string();
    { std::ofstream file(bg_path); file << "  \t\nchr1\t0\t10\t\nchr1\t10\t20\t2\n"; }
    const auto batch = igv::open_bedgraph({bg_path})->read_all();
    CHECK(batch.records.size() == 1);
    CHECK(batch.skipped_records == 1);

    const auto vcf_path = (dir / "prefix.vcf").string();
    {
        std::ofstream file(vcf_path);
        file << "##fileformat=VCFv4.2\n##contig=<ID=chr10,length=100>\n"
             << "##contig=<ID=chr1,length=20>\n"
             << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    }
    const auto variants = igv::open_variants({vcf_path});
    CHECK(variants->sequences().size() == 2);
    CHECK(variants->sequences()[1].name == "chr1");
    CHECK(variants->sequences()[1].length == 20);

    const auto sam_path = (dir / "malformed.sam").string();
    {
        std::ifstream source(path("reads.sam"));
        std::ofstream file(sam_path);
        file << source.rdbuf() << "broken\trecord\n";
    }
    bool rejected_alignment = false;
    try { (void)igv::open_alignments({sam_path})->get(full); }
    catch (const igv::Error& error) { rejected_alignment = error.code() == igv::ErrorCode::malformed_data; }
    CHECK(rejected_alignment);
    std::filesystem::remove_all(dir);
}

void test_interactions() {
    const auto bedpe = igv::open_bedpe({path("interactions.bedpe")});
    const auto first_anchor = bedpe->get({"chr1", 1, 2});
    const auto second_anchor = bedpe->get({"chr1", 8, 9});
    CHECK(first_anchor.size() == 1);
    CHECK(second_anchor.size() == 1);
    CHECK(second_anchor[0].name == "link2");
    CHECK(bedpe->read_all().records.size() == 2);

    const auto colored = igv::open_bedpe({path("interactions-color.bedpe")})->read_all();
    CHECK(colored.records.size() == 1);
    CHECK(colored.records[0].attributes.at("color") == "#00ff00");

    const auto interact = igv::open_interact({path("interactions.interact")});
    const auto result = interact->get({"chr2", 6, 7});
    CHECK(result.size() == 1);
    CHECK(result[0].attributes.at("sourceName") == "source");
}

void test_alignments() {
    const auto reader = igv::open_alignments({path("reads.sam")});
    CHECK(!reader->indexed());
    CHECK(reader->sequences().size() == 1);
    const auto first = reader->get({"chr1", 1, 3});
    const auto repeated = reader->get({"chr1", 1, 3});
    CHECK(first.size() == 1);
    CHECK(repeated.size() == 1);
    CHECK(first[0].sequence == "CGTA");
    CHECK(first[0].cigar.size() == 1);
    CHECK(first[0].tags.size() == 1);

#ifdef IGVCPP_GENERATED_DATA
    const auto bam_path = (std::filesystem::path(IGVCPP_GENERATED_DATA) / "reads.bam").string();
    const auto bam = igv::open_alignments({bam_path});
    CHECK(bam->indexed());
    CHECK(bam->get({"chr1", 1, 3}).size() == 1);
    CHECK(bam->get({"chr1", 8, 10}).size() == 1);
#endif
}

void test_variants() {
    const auto reader = igv::open_variants({path("variants.vcf")});
    CHECK(!reader->indexed());
    CHECK(reader->samples().size() == 1);
    CHECK(reader->sequences().size() == 1);
    CHECK(reader->sequences()[0].length == 12);
    const auto first = reader->get({"chr1", 2, 3});
    const auto repeated = reader->get({"chr1", 2, 3});
    CHECK(first.size() == 1);
    CHECK(repeated.size() == 1);
    CHECK(first[0].id == "rs1");
    CHECK(first[0].calls[0].fields.at("GT") == "0/1");
    CHECK(first[0].info.at("DP") == "8");

#ifdef IGVCPP_GENERATED_DATA
    const auto compressed_path = (std::filesystem::path(IGVCPP_GENERATED_DATA) / "variants.vcf.gz").string();
    const auto compressed = igv::open_variants({compressed_path});
    CHECK(compressed->indexed());
    CHECK(compressed->get({"chr1", 2, 3}).size() == 1);
    CHECK(compressed->get({"chr1", 8, 10}).size() == 1);
#endif
}

void test_big_binary() {
#ifdef IGVCPP_IGV_DATA
    const auto bigwig_path = (std::filesystem::path(IGVCPP_IGV_DATA) / "wig/test_fixedStep.bigwig").string();
    const auto bigwig = igv::open_bigwig({bigwig_path});
    const auto signal = bigwig->get({"chr19", 5930725, 5930764});
    const auto repeated_signal = bigwig->get({"chr19", 5930726, 5930764});
    CHECK(!signal.empty());
    CHECK(!repeated_signal.empty());
    const auto signal_overview = bigwig->read_all(1);
    CHECK(signal_overview.records.size() == 1);
    CHECK(signal_overview.truncated);

    const auto bigbed_path = (std::filesystem::path(IGVCPP_IGV_DATA) / "bed/Unigene.sample.nolong.bigbed").string();
    const auto bigbed = igv::open_bigbed({bigbed_path});
    const auto features = bigbed->get({"chr2", 178711403, 179189620});
    const auto repeated_features = bigbed->get({"chr2", 178711404, 179189620});
    CHECK(!features.empty());
    CHECK(!repeated_features.empty());
    const auto feature_overview = bigbed->read_all(1);
    CHECK(feature_overview.records.size() == 1);
    CHECK(feature_overview.truncated);

    const auto extended_path = (std::filesystem::path(IGVCPP_IGV_DATA) / "bb/myBigBed2.bb").string();
    const auto extended = igv::open_bigbed({extended_path});
    const auto all_extended = extended->get({"chr7", 0, 159138663});
    CHECK(all_extended.size() == 3339);
    CHECK(all_extended[20].attributes.at("geneSymbol") == "HEATR2");
    CHECK(all_extended[20].attributes.at("spID") == "Q86Y56-3");
#endif
}

void test_twobit() {
#ifdef IGVCPP_IGV_DATA
    const auto file = (std::filesystem::path(IGVCPP_IGV_DATA) / "twobit/foo.2bit").string();
    const auto reader = igv::open_twobit({file});
    CHECK(!reader->sequences().empty());
    const std::string expected = "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNACTCTATCTATCTATCTATCTATCTTTTTCCCCCCGGGGGGagagagagactc tagcatcctcctacctcacNNacCNctTGGACNCcCaGGGatttcNNNcccNNCCNCgN";
    CHECK(reader->get({"chr1", 5, 100}) == expected.substr(5, 95));
    CHECK(reader->get({"chr1", 6, 99}) == expected.substr(6, 93));
#endif
}

}  // namespace

int main() {
    try {
        test_review_regressions();
        test_assemblies();
        test_fasta();
        test_features();
        test_signals();
        test_interactions();
        test_alignments();
        test_variants();
        test_big_binary();
        test_twobit();
    } catch (const std::exception& error) {
        std::cerr << "uncaught exception: " << error.what() << '\n';
        return EXIT_FAILURE;
    }
    if (failures != 0) return EXIT_FAILURE;
    std::cout << "all igv-cpp tests passed\n";
    return EXIT_SUCCESS;
}
