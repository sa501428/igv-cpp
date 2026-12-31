// Folds GFF3/GTF exon, CDS, and UTR rows into transcripts, following IGV
// Java's GFF3Combiner: parts attach to their Parent (GFF3) or transcript_id
// (GTF); a parent that has no row of its own is created from its parts; rows
// sharing an ID are merged into one feature with a block per row.

#include <algorithm>
#include <map>
#include <optional>
#include <set>
#include <tuple>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "feature_readers.hpp"

namespace igv {
namespace {

bool one_of(std::string_view type, std::initializer_list<std::string_view> names) {
    return std::find(names.begin(), names.end(), type) != names.end();
}

bool is_exon(std::string_view type) {
    return one_of(type, {"exon", "coding_exon", "noncoding_exon", "pseudogenic_exon", "five_prime_coding_exon",
                         "three_prime_coding_exon", "interior_coding_exon"});
}

bool is_cds(std::string_view type) {
    return one_of(type, {"CDS", "cds", "CDS_predicted"});
}

bool is_utr(std::string_view type) {
    return one_of(type, {"UTR", "five_prime_UTR", "three_prime_UTR", "five_prime_utr", "three_prime_utr", "5'-UTR",
                         "3'-UTR", "5UTR", "3UTR", "five_prime_untranslated_region",
                         "three_prime_untranslated_region"});
}

// Transcript parts that carry no blocks of their own.
bool is_minor_part(std::string_view type) {
    return one_of(type, {"start_codon", "stop_codon", "intron", "Selenocysteine", "polyA_site", "polyA_signal",
                         "transcription_start_site", "splice_acceptor_site", "splice_donor_site"});
}

bool is_part(std::string_view type) {
    return is_exon(type) || is_cds(type) || is_utr(type) || is_minor_part(type);
}

std::optional<std::string> attribute(const Feature& feature, std::string_view key) {
    const auto found = feature.attributes.find(key);
    if (found == feature.attributes.end() || found->second.empty()) return std::nullopt;
    return found->second;
}

std::vector<std::string> parent_ids(const Feature& feature) {
    std::vector<std::string> parents;
    if (const auto parent = attribute(feature, "Parent")) {
        for (const auto id : detail::split(*parent, ',')) {
            if (!id.empty()) parents.emplace_back(id);
        }
    } else if (is_part(feature.type)) {
        if (const auto transcript = attribute(feature, "transcript_id")) parents.push_back(*transcript);
    }
    return parents;
}

std::optional<std::string> own_id(const Feature& feature) {
    if (const auto id = attribute(feature, "ID")) return id;
    if (!is_part(feature.type) && !attribute(feature, "Parent")) return attribute(feature, "transcript_id");
    return std::nullopt;
}

struct Parent {
    Feature feature;
    bool has_row = false;
    std::vector<GenomicInterval> rows;  // one per row, when an ID spans several rows
    std::vector<GenomicInterval> exons;
    std::vector<GenomicInterval> coding;
    std::vector<GenomicInterval> utrs;
};

std::vector<GenomicInterval> merged(std::vector<GenomicInterval> intervals) {
    std::sort(intervals.begin(), intervals.end(), [](const auto& a, const auto& b) {
        return a.start != b.start ? a.start < b.start : a.end < b.end;
    });
    std::vector<GenomicInterval> result;
    for (auto& interval : intervals) {
        if (!result.empty() && interval.start <= result.back().end) {
            result.back().end = std::max(result.back().end, interval.end);
        } else {
            result.push_back(std::move(interval));
        }
    }
    return result;
}

void extend(GenomicInterval& span, const GenomicInterval& interval) {
    span.start = std::min(span.start, interval.start);
    span.end = std::max(span.end, interval.end);
}

}  // namespace

namespace detail {

std::vector<Feature> combine_gff_features(std::vector<Feature> rows) {
    std::vector<Feature> result;
    std::map<std::string, Parent, std::less<>> parents;
    std::vector<std::string> order;

    auto parent_for = [&](const std::string& id, const Feature& part) -> Parent& {
        auto found = parents.find(id);
        if (found != parents.end()) return found->second;
        Parent parent;
        parent.feature.interval = part.interval;
        parent.feature.source = part.source;
        parent.feature.type = "transcript";
        parent.feature.name = id;
        parent.feature.strand = part.strand;
        parent.feature.attributes.emplace("ID", id);
        order.push_back(id);
        return parents.emplace(id, std::move(parent)).first->second;
    };

    // Parent rows first, so parts can find them regardless of file order.
    std::vector<Feature> parts;
    for (auto& row : rows) {
        if (is_part(row.type) && !parent_ids(row).empty()) {
            parts.push_back(std::move(row));
            continue;
        }
        const auto id = own_id(row);
        if (!id) {
            result.push_back(std::move(row));
            continue;
        }
        auto found = parents.find(*id);
        if (found == parents.end()) {
            Parent parent;
            parent.has_row = true;
            parent.rows.push_back(row.interval);
            parent.feature = std::move(row);
            order.push_back(*id);
            parents.emplace(*id, std::move(parent));
        } else if (found->second.has_row && found->second.feature.interval.contig == row.interval.contig) {
            found->second.rows.push_back(row.interval);
            extend(found->second.feature.interval, row.interval);
        } else {
            result.push_back(std::move(row));
        }
    }

    for (auto& part : parts) {
        for (const auto& id : parent_ids(part)) {
            auto& parent = parent_for(id, part);
            if (parent.feature.interval.contig != part.interval.contig) continue;
            extend(parent.feature.interval, part.interval);
            if (is_exon(part.type)) parent.exons.push_back(part.interval);
            else if (is_cds(part.type)) parent.coding.push_back(part.interval);
            else if (is_utr(part.type)) parent.utrs.push_back(part.interval);
        }
    }

    for (const auto& id : order) {
        auto& parent = parents.at(id);
        auto& feature = parent.feature;
        if (!parent.exons.empty()) {
            feature.blocks = merged(parent.exons);
        } else if (!parent.coding.empty() || !parent.utrs.empty()) {
            auto pieces = parent.coding;
            pieces.insert(pieces.end(), parent.utrs.begin(), parent.utrs.end());
            feature.blocks = merged(std::move(pieces));
        } else if (parent.rows.size() > 1) {
            feature.blocks = merged(parent.rows);
        }
        if (!parent.coding.empty()) {
            feature.thick_start = std::min_element(parent.coding.begin(), parent.coding.end(), [](const auto& a, const auto& b) {
                return a.start < b.start;
            })->start;
            feature.thick_end = std::max_element(parent.coding.begin(), parent.coding.end(), [](const auto& a, const auto& b) {
                return a.end < b.end;
            })->end;
        }
        result.push_back(std::move(feature));
    }

    std::stable_sort(result.begin(), result.end(), [](const Feature& a, const Feature& b) {
        return std::tie(a.interval.contig, a.interval.start, a.interval.end) <
               std::tie(b.interval.contig, b.interval.start, b.interval.end);
    });
    return result;
}

}  // namespace detail

namespace {

class GffTranscriptReader final : public FeatureReader {
public:
    explicit GffTranscriptReader(Resource resource)
        : resource_(std::move(resource)), headers_(detail::read_header_lines(resource_)) {
        if (auto tabix = detail::load_tabix(resource_)) {
            tabix_ = std::make_unique<detail::TabixSource<Feature>>(
                resource_, detail::open_hts(resource_), std::move(tabix), &detail::parse_gff_record);
        } else {
            memory_ = std::make_unique<detail::MemorySource<Feature>>(resource_, [this] {
                return detail::combine_gff_features(
                    detail::load_text_records<Feature>(resource_, &detail::parse_gff_record));
            });
        }
    }

    [[nodiscard]] const std::vector<std::string>& header_lines() const noexcept override { return headers_; }

    [[nodiscard]] std::vector<Feature> get(const GenomicInterval& interval) const override {
        if (memory_) return memory_->query(interval);
        // The rows in the window may be only some of a transcript's parts.
        // Widen the window to cover every row of the transcripts seen in it,
        // then combine and keep the transcripts that overlap the request.
        auto rows = tabix_->query(interval);
        std::set<std::string, std::less<>> keys;
        for (const auto& row : rows) {
            if (const auto id = own_id(row)) keys.insert(*id);
            for (auto& id : parent_ids(row)) keys.insert(std::move(id));
        }
        GenomicInterval window = interval;
        for (int round = 0; round < 4 && !keys.empty(); ++round) {
            GenomicInterval wider = window;
            for (const auto& row : rows) {
                bool member = false;
                if (const auto id = own_id(row)) member = keys.contains(*id);
                for (const auto& id : parent_ids(row)) member = member || keys.contains(id);
                if (member) extend(wider, row.interval);
            }
            if (wider.start == window.start && wider.end == window.end) break;
            window = wider;
            rows = tabix_->query(window);
        }
        auto combined = detail::combine_gff_features(std::move(rows));
        std::vector<Feature> result;
        for (auto& feature : combined) {
            if (feature.interval.overlaps(interval)) result.push_back(std::move(feature));
        }
        return result;
    }

    [[nodiscard]] RecordBatch<Feature> read_all(std::size_t max_records) const override {
        auto rows = detail::read_text_records<decltype(&detail::parse_gff_record), Feature>(
            resource_, std::numeric_limits<std::size_t>::max(), &detail::parse_gff_record);
        RecordBatch<Feature> batch;
        batch.skipped_records = rows.skipped_records;
        batch.records = detail::combine_gff_features(std::move(rows.records));
        if (batch.records.size() > max_records) {
            batch.records.resize(max_records);
            batch.truncated = true;
        }
        return batch;
    }

private:
    Resource resource_;
    std::vector<std::string> headers_;
    std::unique_ptr<detail::TabixSource<Feature>> tabix_;
    std::unique_ptr<detail::MemorySource<Feature>> memory_;
};

}  // namespace

std::unique_ptr<FeatureReader> open_gff_transcripts(const Resource& resource) {
    return std::make_unique<GffTranscriptReader>(resource);
}

}  // namespace igv
