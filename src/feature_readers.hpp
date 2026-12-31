#pragma once

#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "igv/readers.hpp"
#include "sources.hpp"

namespace igv::detail {

[[nodiscard]] std::vector<std::string> read_header_lines(const Resource& resource);
[[nodiscard]] std::optional<double> optional_score(std::string_view value);
[[nodiscard]] std::optional<Feature> parse_bed_record(std::string_view line);
[[nodiscard]] std::optional<Feature> parse_gff_record(std::string_view line);
[[nodiscard]] std::string percent_decode(std::string_view value);

// A feature file read one line per record.
class TextFeatureReader : public FeatureReader {
public:
    TextFeatureReader(Resource resource, LineParser<Feature> parser, std::vector<std::string> headers,
                      bool allow_tabix = true);
    TextFeatureReader(Resource resource, LineParser<Feature> parser, bool allow_tabix = true);

    [[nodiscard]] const std::vector<std::string>& header_lines() const noexcept override { return headers_; }
    [[nodiscard]] std::vector<Feature> get(const GenomicInterval& interval) const override;
    [[nodiscard]] RecordBatch<Feature> read_all(std::size_t max_records) const override;

private:
    Resource resource_;
    LineParser<Feature> parser_;
    std::vector<std::string> headers_;
    TextSource<Feature> source_;
};

}  // namespace igv::detail
