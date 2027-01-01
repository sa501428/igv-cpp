#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <variant>
#include <vector>

#include "igv/igv.hpp"

namespace {

std::string json_string(const std::string& value) {
    std::ostringstream out;
    out << '"';
    for (const unsigned char c : value) {
        switch (c) {
            case '"': out << "\\\""; break;
            case '\\': out << "\\\\"; break;
            case '\b': out << "\\b"; break;
            case '\f': out << "\\f"; break;
            case '\n': out << "\\n"; break;
            case '\r': out << "\\r"; break;
            case '\t': out << "\\t"; break;
            default:
                if (c < 0x20U) {
                    out << "\\u" << std::hex << std::setw(4) << std::setfill('0')
                        << static_cast<unsigned int>(c) << std::dec;
                } else {
                    out << static_cast<char>(c);
                }
        }
    }
    out << '"';
    return out.str();
}

std::string cigar_string(const std::vector<igv::CigarOperation>& cigar) {
    if (cigar.empty()) return "*";
    std::ostringstream out;
    for (const auto& operation : cigar) out << operation.length << operation.operation;
    return out.str();
}

char strand_char(igv::Strand strand) { return static_cast<char>(strand); }

std::vector<std::string> query_lines(igv::AnyReader& reader, const igv::GenomicInterval& interval) {
    return std::visit([&](auto& typed_reader) {
        using Pointer = std::decay_t<decltype(typed_reader)>;
        using Reader = typename Pointer::element_type;
        std::vector<std::string> lines;
        if constexpr (std::is_same_v<Reader, igv::ReferenceReader>) {
            std::ostringstream line;
            line << "{\"kind\":\"reference\",\"contig\":" << json_string(interval.contig)
                 << ",\"start\":" << interval.start << ",\"end\":" << interval.end
                 << ",\"sequence\":" << json_string(typed_reader->get(interval)) << '}';
            lines.push_back(line.str());
        } else if constexpr (std::is_same_v<Reader, igv::FeatureReader>) {
            for (const auto& record : typed_reader->get(interval)) {
                std::ostringstream line;
                line << std::setprecision(12)
                     << "{\"kind\":\"feature\",\"contig\":" << json_string(record.interval.contig)
                     << ",\"start\":" << record.interval.start << ",\"end\":" << record.interval.end
                     << ",\"name\":" << json_string(record.name)
                     << ",\"score\":";
                if (record.score.has_value() && std::isfinite(*record.score)) line << *record.score;
                else line << "null";
                line << ",\"strand\":" << json_string(std::string(1, strand_char(record.strand))) << '}';
                lines.push_back(line.str());
            }
        } else if constexpr (std::is_same_v<Reader, igv::SignalReader> || std::is_same_v<Reader, igv::TdfReader>) {
            for (const auto& record : typed_reader->get(interval)) {
                std::ostringstream line;
                line << std::setprecision(12)
                     << "{\"kind\":\"signal\",\"contig\":" << json_string(record.interval.contig)
                     << ",\"start\":" << record.interval.start << ",\"end\":" << record.interval.end
                     << ",\"value\":" << record.value << '}';
                lines.push_back(line.str());
            }
        } else if constexpr (std::is_same_v<Reader, igv::AlignmentReader>) {
            for (const auto& record : typed_reader->get(interval)) {
                std::ostringstream line;
                line << "{\"kind\":\"alignment\",\"contig\":" << json_string(record.interval.contig)
                     << ",\"start\":" << record.interval.start << ",\"end\":" << record.interval.end
                     << ",\"name\":" << json_string(record.name)
                     << ",\"mapq\":" << static_cast<unsigned int>(record.mapping_quality)
                     << ",\"cigar\":" << json_string(cigar_string(record.cigar))
                     << ",\"sequence\":" << json_string(record.sequence) << '}';
                lines.push_back(line.str());
            }
        } else if constexpr (std::is_same_v<Reader, igv::VariantReader>) {
            for (const auto& record : typed_reader->get(interval)) {
                std::ostringstream line;
                line << std::setprecision(12)
                     << "{\"kind\":\"variant\",\"contig\":" << json_string(record.interval.contig)
                     << ",\"start\":" << record.interval.start << ",\"end\":" << record.interval.end
                     << ",\"id\":" << json_string(record.id)
                     << ",\"reference\":" << json_string(record.reference) << ",\"alternates\":[";
                for (std::size_t i = 0; i < record.alternate_alleles.size(); ++i) {
                    if (i != 0) line << ',';
                    line << json_string(record.alternate_alleles[i]);
                }
                line << "],\"quality\":";
                if (record.quality.has_value() && std::isfinite(*record.quality)) line << *record.quality;
                else line << "null";
                line << '}';
                lines.push_back(line.str());
            }
        } else {
            for (const auto& record : typed_reader->get(interval)) {
                std::ostringstream line;
                line << "{\"kind\":\"interaction\",\"contig1\":" << json_string(record.first.contig)
                     << ",\"start1\":" << record.first.start << ",\"end1\":" << record.first.end
                     << ",\"contig2\":" << json_string(record.second.contig)
                     << ",\"start2\":" << record.second.start << ",\"end2\":" << record.second.end
                     << ",\"name\":" << json_string(record.name) << '}';
                lines.push_back(line.str());
            }
        }
        std::sort(lines.begin(), lines.end());
        return lines;
    }, reader);
}

double percentile(std::vector<double> values, double fraction) {
    std::sort(values.begin(), values.end());
    if (values.empty()) return 0.0;
    const auto index = static_cast<std::size_t>(std::ceil(fraction * static_cast<double>(values.size()))) - 1U;
    return values[std::min(index, values.size() - 1U)];
}

void usage() {
    std::cerr << "usage:\n"
              << "  igv_cpp_oracle dump FORMAT URI CONTIG START END [INDEX_URI] [REFERENCE_URI]\n"
              << "  igv_cpp_oracle benchmark FORMAT URI CONTIG START END ITERATIONS WARMUP [INDEX_URI] [REFERENCE_URI]\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 7) {
        usage();
        return EXIT_FAILURE;
    }
    try {
        const std::string mode = argv[1];
        igv::Resource resource{argv[3]};
        resource.format = argv[2];
        const igv::GenomicInterval interval{argv[4], std::stoll(argv[5]), std::stoll(argv[6])};
        interval.validate();
        int optional_start = 7;
        std::int64_t iterations = 0;
        std::int64_t warmup = 0;
        if (mode == "benchmark") {
            if (argc < 9) {
                usage();
                return EXIT_FAILURE;
            }
            iterations = std::stoll(argv[7]);
            warmup = std::stoll(argv[8]);
            optional_start = 9;
            if (iterations <= 0 || warmup < 0) throw std::invalid_argument("invalid iteration count");
        } else if (mode != "dump") {
            usage();
            return EXIT_FAILURE;
        }
        if (argc > optional_start) resource.index_uri = argv[optional_start];
        if (argc > optional_start + 1) resource.reference_uri = argv[optional_start + 1];

        const auto open_begin = std::chrono::steady_clock::now();
        auto reader = igv::open_reader(resource);
        const double open_ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - open_begin).count();

        if (mode == "dump") {
            for (const auto& line : query_lines(reader, interval)) std::cout << line << '\n';
            return EXIT_SUCCESS;
        }

        const auto first_begin = std::chrono::steady_clock::now();
        const auto first = query_lines(reader, interval);
        const double first_ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - first_begin).count();
        for (std::int64_t i = 0; i < warmup; ++i) (void)query_lines(reader, interval);
        std::vector<double> timings_us;
        timings_us.reserve(static_cast<std::size_t>(iterations));
        std::size_t total_records = 0;
        for (std::int64_t i = 0; i < iterations; ++i) {
            const auto begin = std::chrono::steady_clock::now();
            const auto records = query_lines(reader, interval);
            timings_us.push_back(std::chrono::duration<double, std::micro>(
                std::chrono::steady_clock::now() - begin).count());
            total_records += records.size();
        }
        const double mean = std::accumulate(timings_us.begin(), timings_us.end(), 0.0) /
                            static_cast<double>(timings_us.size());
        std::cout << std::fixed << std::setprecision(3)
                  << "{\"implementation\":\"cpp\",\"format\":" << json_string(argv[2])
                  << ",\"open_ms\":" << open_ms << ",\"first_query_ms\":" << first_ms
                  << ",\"warm_mean_us\":" << mean << ",\"warm_p50_us\":" << percentile(timings_us, 0.50)
                  << ",\"warm_p95_us\":" << percentile(timings_us, 0.95)
                  << ",\"records_per_query\":" << (total_records / static_cast<std::size_t>(iterations))
                  << ",\"first_query_records\":" << first.size() << "}\n";
    } catch (const std::exception& error) {
        std::cerr << "igv_cpp_oracle: " << error.what() << '\n';
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
