#pragma once

// Record sources shared by the text-based readers. A text file is queried
// through its tabix index when it has one, keeping the open file and index
// between queries; otherwise every record is parsed once, on the first query,
// and kept in memory behind an IntervalIndex.

#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "internal.hpp"

namespace igv::detail {

inline void rename_contig(GenomicInterval& interval, const std::string& from, const std::string& to) {
    if (interval.contig == from) interval.contig = to;
}
inline void rename_contig(Feature& record, const std::string& from, const std::string& to) {
    rename_contig(record.interval, from, to);
    for (auto& block : record.blocks) rename_contig(block, from, to);
}
inline void rename_contig(SignalValue& record, const std::string& from, const std::string& to) {
    rename_contig(record.interval, from, to);
}
inline void rename_contig(Interaction& record, const std::string& from, const std::string& to) {
    rename_contig(record.first, from, to);
    rename_contig(record.second, from, to);
}
inline void rename_contig(Variant& record, const std::string& from, const std::string& to) {
    rename_contig(record.interval, from, to);
}
inline void rename_contig(Alignment& record, const std::string& from, const std::string& to) {
    rename_contig(record.interval, from, to);
    if (record.mate) rename_contig(*record.mate, from, to);
}

// Gives records the contig name the caller asked for.
template <typename Record>
void restore_contig_names(std::vector<Record>& records, const std::string& file_name, const std::string& query_name) {
    if (file_name == query_name) return;
    for (auto& record : records) rename_contig(record, file_name, query_name);
}

template <typename Record>
std::vector<const GenomicInterval*> record_intervals(const Record& record) {
    return {&record.interval};
}
template <>
inline std::vector<const GenomicInterval*> record_intervals<Interaction>(const Interaction& record) {
    return {&record.first, &record.second};
}

template <typename Record>
bool record_overlaps(const Record& record, const GenomicInterval& interval) {
    for (const auto* own : record_intervals(record)) {
        if (own->overlaps(interval)) return true;
    }
    return false;
}

template <typename Record>
class MemorySource {
public:
    using Loader = std::function<std::vector<Record>()>;

    MemorySource(Resource resource, Loader loader) : resource_(std::move(resource)), loader_(std::move(loader)) {}

    [[nodiscard]] std::vector<Record> query(const GenomicInterval& interval) const {
        interval.validate();
        std::lock_guard lock(mutex_);
        load();
        const auto name = resolver_.resolve(interval.contig);
        if (!name) return {};
        std::vector<std::uint32_t> hits;
        index_.query({*name, interval.start, interval.end}, hits);
        std::vector<Record> result;
        result.reserve(hits.size());
        for (const auto record : hits) result.push_back(records_[record]);
        restore_contig_names(result, *name, interval.contig);
        return result;
    }

    // Runs `visit` on every record, loading them first if needed.
    template <typename Visit>
    void visit_all(Visit&& visit) const {
        std::lock_guard lock(mutex_);
        load();
        for (const auto& record : records_) visit(record);
    }

private:
    void load() const {
        if (loaded_) return;
        auto records = loader_();
        if (records.size() > std::numeric_limits<std::uint32_t>::max()) {
            throw Error(ErrorCode::invalid_argument, "too many records to index in memory: " + resource_.uri);
        }
        IntervalIndex index;
        ContigResolver resolver;
        resolver.add_aliases(resource_);
        for (std::size_t i = 0; i < records.size(); ++i) {
            for (const auto* interval : record_intervals(records[i])) {
                index.add(interval->contig, interval->start, interval->end, static_cast<std::uint32_t>(i));
                resolver.add(interval->contig);
            }
        }
        index.finish();
        records_ = std::move(records);
        index_ = std::move(index);
        resolver_ = std::move(resolver);
        loaded_ = true;
    }

    Resource resource_;
    Loader loader_;
    mutable std::mutex mutex_;
    mutable bool loaded_ = false;
    mutable std::vector<Record> records_;
    mutable IntervalIndex index_;
    mutable ContigResolver resolver_;
};

template <typename Record>
using LineParser = std::function<std::optional<Record>(std::string_view)>;

// Reads every record of a text file, failing on the first malformed line.
template <typename Record>
[[nodiscard]] std::vector<Record> load_text_records(const Resource& resource, const LineParser<Record>& parse) {
    auto file = open_hts(resource);
    KString line;
    std::vector<Record> records;
    while (next_text_line(file.get(), line)) {
        auto parsed = parse(line.view());
        if (parsed) records.push_back(std::move(*parsed));
    }
    return records;
}

template <typename Record>
class TabixSource {
public:
    TabixSource(Resource resource, HtsFilePtr file, TbxPtr tabix, LineParser<Record> parse)
        : resource_(std::move(resource)), file_(std::move(file)), tabix_(std::move(tabix)), parse_(std::move(parse)) {
        int count = 0;
        const char** names = tbx_seqnames(tabix_.get(), &count);
        std::vector<std::string> contigs;
        for (int i = 0; i < count; ++i) contigs.emplace_back(names[i]);
        std::free(static_cast<void*>(names));
        resolver_ = ContigResolver(contigs, resource_);
    }

    [[nodiscard]] std::vector<Record> query(const GenomicInterval& interval) const { return query(interval, parse_); }

    // Queries with a different parser, e.g. one that skips optional fields.
    [[nodiscard]] std::vector<Record> query(const GenomicInterval& interval, const LineParser<Record>& parse) const {
        interval.validate();
        std::vector<Record> results;
        const auto name = resolver_.resolve(interval.contig);
        if (!name) return results;
        const GenomicInterval file_interval{*name, interval.start, interval.end};
        std::lock_guard lock(mutex_);
        const int tid = tbx_name2id(tabix_.get(), name->c_str());
        if (tid < 0) return results;
        HtsIteratorPtr iterator(tbx_itr_queryi(tabix_.get(), tid, interval.start, interval.end));
        if (!iterator) return results;
        KString line;
        int status;
        while ((status = tbx_itr_next(file_.get(), tabix_.get(), iterator.get(), line.get())) >= 0) {
            auto parsed = parse(line.view());
            if (parsed && record_overlaps(*parsed, file_interval)) results.push_back(std::move(*parsed));
        }
        if (status < -1) throw Error(ErrorCode::io_error, "failed reading indexed text resource");
        restore_contig_names(results, *name, interval.contig);
        return results;
    }

private:
    Resource resource_;
    HtsFilePtr file_;
    TbxPtr tabix_;
    LineParser<Record> parse_;
    ContigResolver resolver_;
    mutable std::mutex mutex_;
};

// A text resource queried by tabix when indexed, otherwise from memory.
template <typename Record>
class TextSource {
public:
    TextSource(const Resource& resource, LineParser<Record> parse, bool allow_tabix = true) {
        if (allow_tabix) {
            if (auto tabix = load_tabix(resource)) {
                tabix_ = std::make_unique<TabixSource<Record>>(resource, open_hts(resource), std::move(tabix), parse);
                return;
            }
        }
        memory_ = std::make_unique<MemorySource<Record>>(
            resource, [resource, parse] { return load_text_records<Record>(resource, parse); });
    }

    TextSource(const Resource& resource, typename MemorySource<Record>::Loader loader)
        : memory_(std::make_unique<MemorySource<Record>>(resource, std::move(loader))) {}

    [[nodiscard]] bool indexed() const noexcept { return tabix_ != nullptr; }

    [[nodiscard]] std::vector<Record> query(const GenomicInterval& interval) const {
        return tabix_ ? tabix_->query(interval) : memory_->query(interval);
    }

    // Null when the source is not indexed.
    [[nodiscard]] const TabixSource<Record>* tabix() const noexcept { return tabix_.get(); }
    // Null when the source is indexed.
    [[nodiscard]] const MemorySource<Record>* memory() const noexcept { return memory_.get(); }

private:
    std::unique_ptr<TabixSource<Record>> tabix_;
    std::unique_ptr<MemorySource<Record>> memory_;
};

}  // namespace igv::detail
