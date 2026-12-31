// Tests for reader state, contig matching, alignment and variant options,
// summaries, GFF transcripts, and the formats added after the first release.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/tbx.h>
#include <htslib/vcf.h>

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

std::filesystem::path scratch() {
    static const auto dir = [] {
        auto d = std::filesystem::temp_directory_path() / "igv-cpp-extended-tests";
        std::filesystem::remove_all(d);
        std::filesystem::create_directories(d);
        return d;
    }();
    return dir;
}

std::string write_file(const std::string& name, const std::string& content) {
    const auto file = (scratch() / name).string();
    std::ofstream(file) << content;
    return file;
}

std::string read_file(const std::string& file) {
    std::ifstream input(file);
    return {std::istreambuf_iterator<char>(input), {}};
}

// bgzips a text file and builds its tabix index, as bgzip + tabix would.
std::string bgzip_and_index(const std::string& source, const std::string& name, const tbx_conf_t& conf) {
    const auto target = (scratch() / name).string();
    // Like `grep -v '^track' | bgzip`: tabix cannot skip track lines.
    std::string text;
    {
        std::istringstream lines(read_file(source));
        for (std::string line; std::getline(lines, line);) {
            if (!line.empty() && !line.starts_with("track") && !line.starts_with("browser")) text += line + "\n";
        }
    }
    BGZF* output = bgzf_open(target.c_str(), "w");
    CHECK(output != nullptr);
    CHECK(bgzf_write(output, text.data(), text.size()) == static_cast<ssize_t>(text.size()));
    CHECK(bgzf_close(output) == 0);
    CHECK(tbx_index_build(target.c_str(), 0, &conf) == 0);
    return target;
}

std::string vcf_to_bcf(const std::string& source, const std::string& name, bool index) {
    const auto target = (scratch() / name).string();
    htsFile* input = hts_open(source.c_str(), "r");
    bcf_hdr_t* header = bcf_hdr_read(input);
    htsFile* output = hts_open(target.c_str(), "wb");
    CHECK(bcf_hdr_write(output, header) == 0);
    bcf1_t* record = bcf_init();
    while (bcf_read(input, header, record) == 0) CHECK(bcf_write(output, header, record) == 0);
    bcf_destroy(record);
    hts_close(output);
    bcf_hdr_destroy(header);
    hts_close(input);
    if (index) CHECK(bcf_index_build(target.c_str(), 14) == 0);
    return target;
}

bool near(double a, double b, double tolerance = 1e-6) {
    return std::fabs(a - b) <= tolerance * std::max(1.0, std::fabs(b));
}

void test_unindexed_files_load_once() {
    const auto file = write_file("cached.bed", "chr1\t0\t10\tfirst\nchr1\t20\t30\tsecond\n");
    const auto reader = igv::open_bed({file});
    CHECK(reader->get({"chr1", 0, 5}).size() == 1);
    // Later queries come from memory, so changing the file has no effect.
    write_file("cached.bed", "chr1\t0\t10\treplaced\n");
    const auto again = reader->get({"chr1", 0, 30});
    CHECK(again.size() == 2);
    CHECK(again[0].name == "first");
}

void test_tabix_features() {
    const auto bed = bgzip_and_index(path("features.bed"), "features.bed.gz", tbx_conf_bed);
    const auto reader = igv::open_bed({bed});
    const auto first = reader->get({"chr1", 2, 4});
    CHECK(first.size() == 1);
    CHECK(first[0].name == "feature1");
    CHECK(reader->get({"chr1", 8, 9}).size() == 1);
    CHECK(reader->get({"1", 2, 4}).size() == 1);
    CHECK(reader->get({"1", 2, 4})[0].interval.contig == "1");

    const auto bedgraph = bgzip_and_index(path("signal.bedgraph"), "signal.bedgraph.gz", tbx_conf_bed);
    CHECK(igv::open_bedgraph({bedgraph})->get({"chr1", 2, 4}).size() == 2);
}

void test_contig_matching() {
    const auto bed = igv::open_bed({path("features.bed")});
    const auto plain = bed->get({"1", 2, 4});
    CHECK(plain.size() == 1);
    CHECK(plain[0].interval.contig == "1");
    CHECK(plain[0].blocks.at(0).contig == "1");
    CHECK(bed->get({"CHR1", 2, 4}).size() == 1);
    CHECK(bed->get({"chr9", 2, 4}).empty());

    igv::Resource aliased{.uri = path("features.bed")};
    aliased.contig_aliases = {{"NC_000001.11", "chr1"}};
    const auto refseq = igv::open_bed(aliased)->get({"NC_000001.11", 2, 4});
    CHECK(refseq.size() == 1);
    CHECK(refseq[0].interval.contig == "NC_000001.11");

    const auto mito = write_file("mito.bed", "MT\t0\t10\tm1\n");
    CHECK(igv::open_bed({mito})->get({"chrM", 0, 5}).size() == 1);

    CHECK(igv::open_fasta({path("reference.fa")})->get({"1", 1, 5}) == "CGTA");
    CHECK(igv::open_bedgraph({path("signal.bedgraph")})->get({"1", 2, 4}).size() == 2);
    CHECK(igv::open_wig({path("signal.wig")})->get({"1", 0, 10}).size() == 2);
    CHECK(igv::open_bedpe({path("interactions.bedpe")})->get({"1", 8, 9}).size() == 1);
    const auto variants = igv::open_variants({path("variants.vcf")})->get({"1", 2, 3});
    CHECK(variants.size() == 1);
    CHECK(variants[0].interval.contig == "1");
    const auto reads = igv::open_alignments({path("reads.sam")})->get({"1", 1, 3});
    CHECK(reads.size() == 1);
    CHECK(reads[0].interval.contig == "1");
#ifdef IGVCPP_GENERATED_DATA
    const auto bam = (std::filesystem::path(IGVCPP_GENERATED_DATA) / "reads.bam").string();
    CHECK(igv::open_alignments({bam})->get({"1", 1, 3}).size() == 1);
    const auto vcf_gz = (std::filesystem::path(IGVCPP_GENERATED_DATA) / "variants.vcf.gz").string();
    CHECK(igv::open_variants({vcf_gz})->get({"1", 2, 3}).size() == 1);
#endif
}

// Splits a SAM line's optional fields the way the reader used to.
std::vector<igv::AlignmentTag> tags_from_text(const std::string& line) {
    std::vector<igv::AlignmentTag> tags;
    std::stringstream stream(line);
    std::string field;
    for (int column = 0; std::getline(stream, field, '\t'); ++column) {
        if (column < 11) continue;
        tags.push_back({field.substr(0, 2), field[3], field.substr(5)});
    }
    return tags;
}

void test_alignment_tags_and_options() {
    const auto reader = igv::open_alignments({path("tags.sam")});
    const auto reads = reader->get({"chr1", 0, 100});
    CHECK(reads.size() == 3);
    for (const auto& read : reads) {
        auto expected = tags_from_text(read.raw_record);
        CHECK(read.tags.size() == expected.size());
        for (std::size_t i = 0; i < std::min(read.tags.size(), expected.size()); ++i) {
            if (read.tags[i].name != expected[i].name || read.tags[i].type != expected[i].type ||
                read.tags[i].value != expected[i].value) {
                std::cerr << "tag mismatch: " << read.tags[i].name << ':' << read.tags[i].type << ':'
                          << read.tags[i].value << " vs " << expected[i].name << ':' << expected[i].type << ':'
                          << expected[i].value << '\n';
                ++failures;
            }
        }
    }

    igv::AlignmentOptions lean;
    lean.include_raw_record = false;
    lean.include_sequence = false;
    lean.include_qualities = false;
    const auto slim = reader->query({"chr1", 0, 100}, lean);
    CHECK(slim.size() == 3);
    CHECK(slim[0].raw_record.empty());
    CHECK(slim[0].sequence.empty());
    CHECK(slim[0].qualities.empty());
    CHECK(!slim[0].tags.empty());

    igv::AlignmentOptions filtered;
    filtered.excluded_flags = 0x400 | 0x10;
    CHECK(reader->query({"chr1", 0, 100}, filtered).size() == 1);
    filtered = {};
    filtered.minimum_mapping_quality = 30;
    CHECK(reader->query({"chr1", 0, 100}, filtered).size() == 2);
    filtered = {};
    filtered.required_flags = 0x10;
    CHECK(reader->query({"chr1", 0, 100}, filtered).size() == 1);

    int visited = 0;
    reader->for_each({"chr1", 0, 100}, {}, [&](const igv::Alignment&) {
        ++visited;
        return visited < 2;
    });
    CHECK(visited == 2);

#ifdef IGVCPP_GENERATED_DATA
    const auto bam = (std::filesystem::path(IGVCPP_GENERATED_DATA) / "reads.bam").string();
    const auto indexed = igv::open_alignments({bam});
    int streamed = 0;
    indexed->for_each({"chr1", 0, 12}, lean, [&](const igv::Alignment& read) {
        CHECK(read.raw_record.empty());
        ++streamed;
        return true;
    });
    CHECK(streamed == 2);
#endif
}

bool same_variant(const igv::Variant& a, const igv::Variant& b) {
    if (a.interval.contig != b.interval.contig || a.interval.start != b.interval.start ||
        a.interval.end != b.interval.end || a.id != b.id || a.reference != b.reference ||
        a.alternate_alleles != b.alternate_alleles || a.filters != b.filters || a.info != b.info ||
        a.quality.has_value() != b.quality.has_value() || (a.quality && !near(*a.quality, *b.quality)) ||
        a.calls.size() != b.calls.size()) {
        return false;
    }
    for (std::size_t i = 0; i < a.calls.size(); ++i) {
        if (a.calls[i].sample != b.calls[i].sample || a.calls[i].fields != b.calls[i].fields) {
            for (const auto& [key, value] : a.calls[i].fields) {
                std::cerr << "  " << a.calls[i].sample << ' ' << key << '=' << value << " vs "
                          << (b.calls[i].fields.contains(key) ? b.calls[i].fields.at(key) : "<none>") << '\n';
            }
            return false;
        }
    }
    return true;
}

void test_variants() {
    const auto text = igv::open_variants({path("rich.vcf")});
    const auto all = text->get({"chr1", 0, 100000});
    CHECK(all.size() == 5);
    CHECK(all[0].info.at("DB") == "true");
    CHECK(all[0].calls.at(1).fields.at("GT") == "1|2");
    // A symbolic deletion's span comes from SVLEN; an insertion's does not.
    CHECK(all[2].interval.start == 999);
    CHECK(all[2].interval.end == 1500);
    CHECK(all[3].interval.end == 3000);
    CHECK(all[4].interval.end == 5800);
    CHECK(text->get({"chr1", 1400, 1401}).size() == 1);

    igv::VariantOptions lean;
    lean.include_calls = false;
    lean.include_raw_record = false;
    const auto slim = text->query({"chr1", 0, 100000}, lean);
    CHECK(slim.size() == 5);
    CHECK(slim[0].calls.empty());
    CHECK(slim[0].raw_record.empty());

    for (const bool index : {true, false}) {
        const auto bcf_path = vcf_to_bcf(path("rich.vcf"), index ? "rich.bcf" : "rich-unindexed.bcf", index);
        const auto bcf = igv::open_variants({bcf_path});
        CHECK(bcf->indexed() == index);
        const auto binary = bcf->get({"chr1", 0, 100000});
        CHECK(binary.size() == all.size());
        for (std::size_t i = 0; i < std::min(binary.size(), all.size()); ++i) {
            if (!same_variant(binary[i], all[i])) {
                std::cerr << "BCF record " << i << " differs from its VCF line\n";
                ++failures;
            }
        }
        CHECK(!binary.empty() && binary[0].raw_record.find('\n') == std::string::npos);
        CHECK(bcf->get({"1", 1400, 1401}).size() == 1);
        const auto binary_slim = bcf->query({"chr1", 0, 100000}, lean);
        CHECK(binary_slim.size() == 5);
        CHECK(binary_slim[0].calls.empty());
        CHECK(binary_slim[0].raw_record.empty());
        CHECK(binary_slim[0].info == all[0].info);
    }

    const auto vcf_gz = bgzip_and_index(path("rich.vcf"), "rich.vcf.gz", tbx_conf_vcf);
    const auto indexed = igv::open_variants({vcf_gz});
    CHECK(indexed->indexed());
    const auto from_index = indexed->query({"chr1", 0, 100000}, lean);
    CHECK(from_index.size() == 5);
    CHECK(from_index[0].calls.empty());
    CHECK(indexed->get({"chr1", 0, 150})[0].calls.size() == 3);
}

void test_summaries() {
    const auto bedgraph = igv::open_bedgraph({path("signal.bedgraph")});
    const auto signal = bedgraph->get({"chr1", 0, 20});
    const auto bins = bedgraph->summarize({"chr1", 0, 20}, 4);
    CHECK(bins.size() == 4);
    double covered = 0, sum = 0;
    for (const auto& bin : bins) {
        covered += bin.statistics.covered_bases;
        sum += bin.statistics.sum;
    }
    double expected_covered = 0, expected_sum = 0;
    for (const auto& value : signal) {
        const auto length = static_cast<double>(std::min<std::int64_t>(value.interval.end, 20) - value.interval.start);
        expected_covered += length;
        expected_sum += length * value.value;
    }
    CHECK(near(covered, expected_covered));
    CHECK(near(sum, expected_sum));
    CHECK(bedgraph->summarize({"chr1", 0, 3}, 10).size() == 3);

    const auto depth = igv::open_bed({path("features.bed")})->summarize({"chr1", 0, 20}, 20);
    CHECK(depth.size() == 20);
    CHECK(depth[2].statistics.covered_bases == 1);
    CHECK(depth[2].statistics.maximum >= 1);

    bool threw = false;
    try { (void)bedgraph->summarize({"chr1", 0, 20}, 0); }
    catch (const igv::Error& error) { threw = error.code() == igv::ErrorCode::invalid_argument; }
    CHECK(threw);

#ifdef IGVCPP_IGV_DATA
    // Summaries over windows wide enough to be answered from a zoom level
    // must add up to the full-resolution data: zoom records lie wholly
    // inside each padded per-chromosome window, so splitting them between
    // bins loses nothing.
    struct ZoomCase {
        const char* file;
        std::int64_t padding;
        std::size_t bins;
    };
    for (const auto& zoom_case : {ZoomCase{"wig/test_fixedStep.bigwig", 1000, 2},
                                  ZoomCase{"bb/bigEndian.bw", 50, 1},
                                  ZoomCase{"bb/sharedZoomBlock.bw", 1000, 1}}) {
        const auto file = (std::filesystem::path(IGVCPP_IGV_DATA) / zoom_case.file).string();
        const auto reader = igv::open_bigwig({file});
        const auto all = reader->read_all();
        CHECK(!all.records.empty());
        std::map<std::string, std::pair<std::int64_t, std::int64_t>> extents;
        double all_covered = 0, all_sum = 0;
        for (const auto& value : all.records) {
            auto [found, added] = extents.try_emplace(value.interval.contig, value.interval.start, value.interval.end);
            found->second.first = std::min(found->second.first, value.interval.start);
            found->second.second = std::max(found->second.second, value.interval.end);
            all_covered += static_cast<double>(value.interval.end - value.interval.start);
            all_sum += static_cast<double>(value.interval.end - value.interval.start) * value.value;
        }
        for (const auto& [contig, extent] : extents) {
            const igv::GenomicInterval window{contig, std::max<std::int64_t>(0, extent.first - zoom_case.padding),
                                              extent.second + zoom_case.padding};
            double raw_covered = 0, raw_sum = 0, raw_max = -1e300, raw_min = 1e300;
            for (const auto& value : reader->get(window)) {
                const auto length = static_cast<double>(value.interval.end - value.interval.start);
                raw_covered += length;
                raw_sum += length * value.value;
                raw_max = std::max(raw_max, value.value);
                raw_min = std::min(raw_min, value.value);
            }
            double covered = 0, sum = 0, maximum = -1e300, minimum = 1e300;
            for (const auto& bin : reader->summarize(window, zoom_case.bins)) {
                covered += bin.statistics.covered_bases;
                sum += bin.statistics.sum;
                if (!bin.statistics.empty()) {
                    maximum = std::max(maximum, bin.statistics.maximum);
                    minimum = std::min(minimum, bin.statistics.minimum);
                }
            }
            if (!near(covered, raw_covered, 1e-4) || !near(sum, raw_sum, 1e-4) || !near(maximum, raw_max, 1e-4) ||
                !near(minimum, raw_min, 1e-4)) {
                std::cerr << zoom_case.file << ' ' << contig << " bins=" << zoom_case.bins << ": zoom covered "
                          << covered << " sum " << sum << " min " << minimum << " max " << maximum
                          << "; raw covered " << raw_covered << " sum " << raw_sum << " min " << raw_min << " max "
                          << raw_max << '\n';
                ++failures;
            }
        }
        const auto total = reader->total_summary();
        CHECK(total.has_value());
        CHECK(total && near(total->covered_bases, all_covered, 1e-4));
        CHECK(total && near(total->sum, all_sum, 1e-4));
    }

    {
        // IGV's BBDataSourceTest: a zoom block shared by chr1 and chr2 gives
        // each chromosome only its own record.
        const auto shared = igv::open_bigwig(
            {(std::filesystem::path(IGVCPP_IGV_DATA) / "bb/sharedZoomBlock.bw").string()});
        const auto chr1 = shared->summarize({"chr1", 0, 100000}, 1);
        const auto chr2 = shared->summarize({"chr2", 0, 100000}, 1);
        CHECK(chr1.size() == 1 && near(chr1[0].statistics.covered_bases, 1000) && near(chr1[0].statistics.mean(), 1));
        CHECK(chr2.size() == 1 && near(chr2[0].statistics.covered_bases, 1000) && near(chr2[0].statistics.mean(), 100));
    }
    {
        // IGV's BBDataSourceTest: a slice of an ENCODE bigWig. Its zoom levels
        // still describe the whole original chromosome, so only check that
        // they are read, plus the raw values IGV expects.
        const auto encode = igv::open_bigwig(
            {(std::filesystem::path(IGVCPP_IGV_DATA) / "bb/ENCFF000ARZ.chr1.bw").string()});
        const auto values = encode->get({"1", 72464570, 72464687});
        const double expected[] = {1.0, 1.96, 3.0, 3.0, 4.16, 6.0};
        CHECK(values.size() == std::size(expected));
        for (std::size_t i = 0; i < std::min(values.size(), std::size(expected)); ++i) {
            CHECK(near(values[i].value, expected[i], 1e-6));
        }
        CHECK(!values.empty() && values[0].interval.contig == "1");
        const auto overview = encode->summarize({"chr1", 0, 248000000}, 100);
        CHECK(overview.size() == 100);
        CHECK(std::count_if(overview.begin(), overview.end(), [](const auto& bin) { return !bin.statistics.empty(); }) > 50);
    }

    const auto bigwig_path = (std::filesystem::path(IGVCPP_IGV_DATA) / "wig/test_fixedStep.bigwig").string();
    const auto bigwig = igv::open_bigwig({bigwig_path});
    const auto span = bigwig->read_all().records.front().interval;
    CHECK(bigwig->summarize({"19", span.start, span.start + 2000}, 2).size() == 2);

    // One base per bin: the full-resolution values themselves.
    const igv::GenomicInterval small{span.contig, span.start, span.start + 10};
    const auto exact = bigwig->summarize(small, 10);
    const auto values = bigwig->get(small);
    CHECK(exact.size() == 10);
    CHECK(!values.empty() && near(exact[0].statistics.mean(), values[0].value));

    const auto bigbed_path = (std::filesystem::path(IGVCPP_IGV_DATA) / "bed/Unigene.sample.nolong.bigbed").string();
    const auto bigbed = igv::open_bigbed({bigbed_path});
    const igv::GenomicInterval region{"chr2", 178000000, 180000000};
    const auto features = bigbed->get(region);
    double feature_bases = 0;
    {
        // Covered bases from the features themselves (union of their spans).
        std::vector<std::pair<std::int64_t, std::int64_t>> spans;
        for (const auto& feature : features) {
            spans.emplace_back(std::max(feature.interval.start, region.start), std::min(feature.interval.end, region.end));
        }
        std::sort(spans.begin(), spans.end());
        std::int64_t reach = region.start;
        for (const auto& [start, end] : spans) {
            const auto from = std::max(start, reach);
            if (end > from) feature_bases += static_cast<double>(end - from);
            reach = std::max(reach, end);
        }
    }
    const auto bed_bins = bigbed->summarize(region, 10);
    double bed_covered = 0;
    for (const auto& bin : bed_bins) bed_covered += bin.statistics.covered_bases;
    CHECK(bed_bins.size() == 10);
    // Zoom records near the region's edges are split by overlap, so allow a
    // small difference.
    CHECK(feature_bases > 0 && std::fabs(bed_covered - feature_bases) / feature_bases < 0.05);
    CHECK(bigbed->total_summary().has_value());
#endif
}

void test_gff_transcripts() {
    const auto raw = igv::open_gff({path("transcripts.gff3")})->read_all();
    CHECK(raw.records.size() == 9);
    CHECK(raw.records[1].attributes.at("Note") == "alpha;beta");

    auto check_gff3 = [](const igv::FeatureReader& reader, const igv::GenomicInterval& window) {
        const auto features = reader.get(window);
        const igv::Feature* transcript = nullptr;
        bool gene = false;
        for (const auto& feature : features) {
            if (feature.type == "mRNA") transcript = &feature;
            if (feature.type == "gene") gene = true;
        }
        CHECK(gene);
        CHECK(transcript != nullptr);
        if (transcript == nullptr) return;
        CHECK(transcript->name == "TX1");
        CHECK(transcript->interval.start == 99);
        CHECK(transcript->interval.end == 900);
        CHECK(transcript->blocks.size() == 3);
        CHECK(transcript->thick_start == 149);
        CHECK(transcript->thick_end == 850);
        CHECK(transcript->attributes.at("Note") == "alpha;beta");
    };
    const auto memory = igv::open_gff_transcripts({path("transcripts.gff3")});
    check_gff3(*memory, {"chr1", 450, 460});
    const auto orphan = memory->get({"chr1", 1050, 1060});
    CHECK(orphan.size() == 1);
    CHECK(orphan.size() == 1 && orphan[0].name == "orphan" && orphan[0].blocks.size() == 1);
    CHECK(memory->read_all().records.size() == 3);

    const auto indexed_path = bgzip_and_index(path("transcripts.gff3"), "transcripts.gff3.gz", tbx_conf_gff);
    const auto indexed = igv::open_gff_transcripts({indexed_path});
    check_gff3(*indexed, {"chr1", 820, 830});

    const auto gtf = igv::open_gff_transcripts({path("transcripts.gtf")})->get({"chr1", 0, 1000});
    CHECK(gtf.size() == 2);
    const igv::Feature* transcript = nullptr;
    for (const auto& feature : gtf) {
        if (feature.type == "transcript") transcript = &feature;
    }
    CHECK(transcript != nullptr);
    CHECK(transcript && transcript->blocks.size() == 2);
    CHECK(transcript && transcript->thick_start == 149 && transcript->thick_end == 200);
}

void test_new_formats() {
    {
        CHECK(igv::detect_format({path("sample.bedmethyl")}) == igv::Format::bedmethyl);
        const auto features = igv::open_bedmethyl({path("sample.bedmethyl")})->get({"chr1", 0, 100});
        CHECK(features.size() == 2);
        CHECK(features[0].name == "m");
        CHECK(features[0].attributes.at("Coverage") == "20");
        CHECK(features[0].attributes.at("% Showing Methylation") == "25.00");
        CHECK(features[0].attributes.at("N-nocall") == "2");
    }
    {
        CHECK(igv::detect_format({path("sample.seg")}) == igv::Format::seg);
        const auto reader = igv::open_seg({path("sample.seg")});
        const auto segments = reader->get({"chr1", 0, 2000});
        CHECK(segments.size() == 2);
        CHECK(segments[0].interval.start == 0);
        CHECK(segments[0].interval.end == 1000);
        CHECK(segments[0].interval.contig == "chr1");
        CHECK(segments[0].name == "S1");
        CHECK(segments[0].score == 0.5);
        CHECK(segments[0].attributes.at("num.mark") == "10");
        CHECK(reader->read_all().records.size() == 3);
    }
    {
        CHECK(igv::detect_format({path("sample.mut")}) == igv::Format::mutation);
        const auto mutations = igv::open_mutations({path("sample.mut")})->get({"chr1", 0, 1000});
        CHECK(mutations.size() == 2);
        CHECK(mutations[0].interval.start == 99);
        CHECK(mutations[0].type == "Missense");
        CHECK(mutations[1].interval.start == 199);
        CHECK(mutations[1].name == "S2");
    }
    {
        CHECK(igv::detect_format({path("sample.maf")}) == igv::Format::mutation);
        auto any = igv::open_reader({path("sample.maf")});
        const auto& reader = *std::get<std::unique_ptr<igv::FeatureReader>>(any);
        const auto mutations = reader.get({"chr17", 7675000, 7676000});
        CHECK(mutations.size() == 1);
        CHECK(mutations[0].interval.start == 7675087);
        CHECK(mutations[0].interval.end == 7675088);
        CHECK(mutations[0].type == "Missense_Mutation");
        CHECK(mutations[0].name == "TCGA-01");
        CHECK(mutations[0].attributes.at("Hugo_Symbol") == "TP53");
    }
    {
        CHECK(igv::detect_format({path("sample.assoc")}) == igv::Format::gwas);
        const auto hits = igv::open_gwas({path("sample.assoc")})->get({"chr1", 0, 1000000});
        CHECK(hits.size() == 2);
        CHECK(hits[0].interval.start == 752565);
        CHECK(hits[0].name == "rs3094315");
        CHECK(hits[0].score && near(*hits[0].score, -std::log10(0.9285)));
        CHECK(hits[1].score && near(*hits[1].score, 400));
        CHECK(hits[0].attributes.at("A1") == "G");
    }
    {
        CHECK(igv::detect_format({path("sample.junctions.bed")}) == igv::Format::junctions);
        const auto junctions = igv::open_junctions({path("sample.junctions.bed")})->get({"chr1", 0, 1000});
        CHECK(junctions.size() == 1);
        CHECK(junctions[0].attributes.at("junction_start") == "150");
        CHECK(junctions[0].attributes.at("junction_end") == "340");
        CHECK(junctions[0].attributes.at("depth") == "12");
        CHECK(!junctions[0].attributes.contains("signalValue"));
    }
    {
        CHECK(igv::detect_format({path("sample.interval_list")}) == igv::Format::interval_list);
        const auto intervals = igv::open_interval_list({path("sample.interval_list")})->get({"chr1", 0, 1000});
        CHECK(intervals.size() == 2);
        CHECK(intervals[0].interval.start == 100);
        CHECK(intervals[0].interval.end == 200);
        CHECK(intervals[1].strand == igv::Strand::reverse);
        CHECK(intervals[1].name == "target2");
    }
    {
        CHECK(igv::detect_format({path("sample.eqtl")}) == igv::Format::eqtl);
        const auto eqtls = igv::open_eqtl({path("sample.eqtl")})->get({"chr1", 0, 2000});
        CHECK(eqtls.size() == 1);
        CHECK(eqtls[0].interval.start == 999);
        CHECK(eqtls[0].score == 0.001);
        CHECK(eqtls[0].attributes.at("geneName") == "GENE1");
    }
    {
        CHECK(igv::detect_format({path("sample.rmask")}) == igv::Format::repeatmasker);
        const auto repeats = igv::open_repeatmasker({path("sample.rmask")})->get({"chr1", 10000, 10001});
        CHECK(repeats.size() == 1);
        CHECK(repeats[0].name == "(TAACCC)n");
        CHECK(repeats[0].strand == igv::Strand::forward);
        CHECK(repeats[0].attributes.at("repeat class") == "Simple_repeat");
    }
}

}  // namespace

int main() {
    try {
        test_unindexed_files_load_once();
        test_tabix_features();
        test_contig_matching();
        test_alignment_tags_and_options();
        test_variants();
        test_summaries();
        test_gff_transcripts();
        test_new_formats();
    } catch (const std::exception& error) {
        std::cerr << "uncaught exception: " << error.what() << '\n';
        return EXIT_FAILURE;
    }
    std::filesystem::remove_all(scratch());
    if (failures != 0) return EXIT_FAILURE;
    std::cout << "all igv-cpp extended tests passed\n";
    return EXIT_SUCCESS;
}
