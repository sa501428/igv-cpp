#include "igv/readers.hpp"

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <htslib/hts_endian.h>
#include <htslib/sam.h>

#include "sources.hpp"

namespace igv {
namespace {

struct SamHeaderDeleter {
    void operator()(sam_hdr_t* header) const noexcept {
        if (header != nullptr) sam_hdr_destroy(header);
    }
};

struct HtsIndexDeleter {
    void operator()(hts_idx_t* index) const noexcept {
        if (index != nullptr) hts_idx_destroy(index);
    }
};

struct BamRecordDeleter {
    void operator()(bam1_t* record) const noexcept {
        if (record != nullptr) bam_destroy1(record);
    }
};
using BamRecordPtr = std::unique_ptr<bam1_t, BamRecordDeleter>;

void configure_reference(htsFile* file, const Resource& resource) {
    if (resource.reference_uri && hts_set_fai_filename(file, resource.reference_uri->c_str()) != 0) {
        throw Error(ErrorCode::io_error, "could not configure CRAM reference: " + *resource.reference_uri);
    }
}

[[noreturn]] void bad_aux() {
    throw Error(ErrorCode::malformed_data, "malformed alignment auxiliary data");
}

// Reads the optional fields straight from the BAM record, producing the
// same type letters and value text as sam_format1: integer types are all
// reported as 'i', and numbers use htslib's own formatting.
void append_tags(const bam1_t* record, std::vector<AlignmentTag>& tags) {
    const std::uint8_t* position = bam_get_aux(record);
    const std::uint8_t* const end = position + bam_get_l_aux(record);
    detail::KString text;
    auto need = [&](std::size_t bytes) {
        if (static_cast<std::size_t>(end - position) < bytes) bad_aux();
    };
    auto put_number = [&](char type, const std::uint8_t* value) {
        switch (type) {
            case 'c': kputw(le_to_i8(value), text.get()); return 1;
            case 'C': kputuw(*value, text.get()); return 1;
            case 's': kputw(le_to_i16(value), text.get()); return 2;
            case 'S': kputuw(le_to_u16(value), text.get()); return 2;
            case 'i': kputw(le_to_i32(value), text.get()); return 4;
            case 'I': kputuw(le_to_u32(value), text.get()); return 4;
            case 'f': kputd(le_to_float(value), text.get()); return 4;
            default: bad_aux();
        }
    };
    auto number_size = [](char type) -> std::size_t {
        switch (type) {
            case 'c': case 'C': return 1;
            case 's': case 'S': return 2;
            case 'i': case 'I': case 'f': return 4;
            default: return 0;
        }
    };

    while (position < end) {
        need(3);
        AlignmentTag tag;
        tag.name.assign(reinterpret_cast<const char*>(position), 2);
        const char type = static_cast<char>(position[2]);
        position += 3;
        text.get()->l = 0;
        switch (type) {
            case 'A':
                need(1);
                kputc(static_cast<char>(*position), text.get());
                position += 1;
                tag.type = 'A';
                break;
            case 'c': case 'C': case 's': case 'S': case 'i': case 'I':
                need(number_size(type));
                position += put_number(type, position);
                tag.type = 'i';
                break;
            case 'f':
                need(4);
                position += put_number(type, position);
                tag.type = 'f';
                break;
            case 'd':
                need(8);
                kputd(le_to_double(position), text.get());
                position += 8;
                tag.type = 'd';
                break;
            case 'Z': case 'H': {
                const auto* terminator = static_cast<const std::uint8_t*>(
                    std::memchr(position, 0, static_cast<std::size_t>(end - position)));
                if (terminator == nullptr) bad_aux();
                kputsn(reinterpret_cast<const char*>(position), static_cast<std::size_t>(terminator - position),
                       text.get());
                position = terminator + 1;
                tag.type = type;
                break;
            }
            case 'B': {
                need(5);
                const char subtype = static_cast<char>(position[0]);
                const auto count = le_to_u32(position + 1);
                position += 5;
                const auto size = number_size(subtype);
                if (size == 0) bad_aux();
                if (static_cast<std::uint64_t>(end - position) < static_cast<std::uint64_t>(count) * size) bad_aux();
                kputc(subtype, text.get());
                for (std::uint32_t i = 0; i < count; ++i) {
                    kputc(',', text.get());
                    position += put_number(subtype, position);
                }
                tag.type = 'B';
                break;
            }
            default:
                bad_aux();
        }
        tag.value.assign(text.view());
        tags.push_back(std::move(tag));
    }
}

bool passes(const bam1_t* record, const AlignmentOptions& options) {
    const auto flags = record->core.flag;
    return (flags & options.required_flags) == options.required_flags &&
           (flags & options.excluded_flags) == 0 &&
           record->core.qual >= options.minimum_mapping_quality;
}

bool passes(const Alignment& alignment, const AlignmentOptions& options) {
    return (alignment.flags & options.required_flags) == options.required_flags &&
           (alignment.flags & options.excluded_flags) == 0 &&
           alignment.mapping_quality >= options.minimum_mapping_quality;
}

Alignment convert_alignment(const sam_hdr_t* header, const bam1_t* record, const AlignmentOptions& options) {
    Alignment result;
    const int tid = record->core.tid;
    if (tid >= 0) {
        const char* contig = sam_hdr_tid2name(header, tid);
        const auto start = record->core.pos;
        result.interval = {contig == nullptr ? "*" : contig, start, std::max(start + 1, bam_endpos(record))};
    } else {
        result.interval = {"*", 0, 0};
    }
    result.name = bam_get_qname(record);
    result.flags = record->core.flag;
    result.mapping_quality = record->core.qual;
    result.template_length = record->core.isize;

    const auto* cigar = bam_get_cigar(record);
    result.cigar.reserve(record->core.n_cigar);
    for (std::uint32_t i = 0; i < record->core.n_cigar; ++i) {
        result.cigar.push_back({bam_cigar_opchr(cigar[i]), bam_cigar_oplen(cigar[i])});
    }

    if (record->core.mtid >= 0 && record->core.mpos >= 0) {
        const char* mate_contig = sam_hdr_tid2name(header, record->core.mtid);
        if (mate_contig != nullptr) {
            result.mate = GenomicInterval{mate_contig, record->core.mpos, record->core.mpos + 1};
        }
    }

    const auto sequence_length = static_cast<std::size_t>(record->core.l_qseq);
    if (options.include_sequence) {
        result.sequence.resize(sequence_length);
        const auto* encoded_sequence = bam_get_seq(record);
        for (std::size_t i = 0; i < sequence_length; ++i) {
            result.sequence[i] = seq_nt16_str[bam_seqi(encoded_sequence, i)];
        }
    }
    const auto* encoded_quality = bam_get_qual(record);
    if (options.include_qualities && sequence_length > 0 && encoded_quality[0] != 0xffU) {
        result.qualities.resize(sequence_length);
        for (std::size_t i = 0; i < sequence_length; ++i) {
            result.qualities[i] = static_cast<char>(encoded_quality[i] + 33U);
        }
    }
    if (options.include_tags) append_tags(record, result.tags);
    if (options.include_raw_record) {
        detail::KString formatted;
        if (sam_format1(header, record, formatted.get()) < 0) {
            throw Error(ErrorCode::malformed_data, "could not format alignment record");
        }
        result.raw_record = std::string(formatted.view());
    }
    return result;
}

class HtsAlignmentReader final : public AlignmentReader {
public:
    explicit HtsAlignmentReader(Resource resource) : resource_(std::move(resource)) {
        file_ = detail::open_hts(resource_);
        configure_reference(file_.get(), resource_);
        header_.reset(sam_hdr_read(file_.get()));
        if (!header_) throw Error(ErrorCode::malformed_data, "could not read alignment header: " + resource_.uri);

        const char* text = sam_hdr_str(header_.get());
        if (text != nullptr) header_text_ = text;
        const int count = sam_hdr_nref(header_.get());
        sequences_.reserve(static_cast<std::size_t>(count));
        std::vector<std::string> names;
        for (int tid = 0; tid < count; ++tid) {
            const char* name = sam_hdr_tid2name(header_.get(), tid);
            if (name != nullptr) {
                sequences_.push_back({name, sam_hdr_tid2len(header_.get(), tid)});
                names.emplace_back(name);
            }
        }
        resolver_ = detail::ContigResolver(names, resource_);

        const bool is_cram = file_->format.format == htsExactFormat::cram;
        const detail::IndexFile index_file(resource_, is_cram ?std::initializer_list<std::string_view>{".crai"}
                                                           : std::initializer_list<std::string_view>{".bai", ".csi"});
        index_.reset(sam_index_load3(file_.get(), resource_.uri.c_str(), index_file.path(), HTS_IDX_SILENT_FAIL));
    }

    [[nodiscard]] const std::vector<SequenceInfo>& sequences() const noexcept override { return sequences_; }
    [[nodiscard]] const std::string& header_text() const noexcept override { return header_text_; }
    [[nodiscard]] bool indexed() const noexcept override { return index_ != nullptr; }

    [[nodiscard]] std::vector<Alignment> get(const GenomicInterval& interval) const override {
        return query(interval, AlignmentOptions{});
    }

    [[nodiscard]] std::vector<Alignment> query(const GenomicInterval& interval, const AlignmentOptions& options) const override {
        std::vector<Alignment> results;
        visit(interval, options, [&](Alignment&& alignment) {
            results.push_back(std::move(alignment));
            return true;
        });
        return results;
    }

    void for_each(const GenomicInterval& interval, const AlignmentOptions& options,
                  const AlignmentVisitor& visitor) const override {
        visit(interval, options, [&](Alignment&& alignment) { return visitor(alignment); });
    }

private:
    template <typename Visit>
    void visit(const GenomicInterval& interval, const AlignmentOptions& options, Visit&& visit_record) const {
        interval.validate();
        if (interval.start == interval.end) return;
        const auto name = resolver_.resolve(interval.contig);
        if (!name) return;
        auto deliver = [&](const bam1_t* record) {
            if (!passes(record, options)) return true;
            auto alignment = convert_alignment(header_.get(), record, options);
            detail::rename_contig(alignment, *name, interval.contig);
            return visit_record(std::move(alignment));
        };

        std::lock_guard lock(mutex_);
        const int tid = sam_hdr_name2tid(header_.get(), name->c_str());
        if (tid < 0) return;
        if (index_) {
            detail::HtsIteratorPtr iterator(sam_itr_queryi(index_.get(), tid, interval.start, interval.end));
            if (!iterator) return;
            BamRecordPtr record(bam_init1());
            while (detail::record_read_succeeded(sam_itr_next(file_.get(), iterator.get(), record.get()))) {
                if (!deliver(record.get())) return;
            }
            return;
        }

        load_unindexed();
        std::vector<std::uint32_t> hits;
        memory_index_.query({*name, interval.start, interval.end}, hits);
        for (const auto hit : hits) {
            if (!deliver(memory_records_[hit].get())) return;
        }
    }

    // A SAM/BAM/CRAM without an index is read once and its records kept,
    // still in their compact binary form, for every later query.
    void load_unindexed() const {
        if (memory_loaded_) return;
        auto file = detail::open_hts(resource_);
        configure_reference(file.get(), resource_);
        std::unique_ptr<sam_hdr_t, SamHeaderDeleter> header(sam_hdr_read(file.get()));
        if (!header) throw Error(ErrorCode::malformed_data, "could not read alignment header: " + resource_.uri);
        std::vector<BamRecordPtr> records;
        detail::IntervalIndex index;
        BamRecordPtr record(bam_init1());
        while (detail::record_read_succeeded(sam_read1(file.get(), header.get(), record.get()))) {
            if (record->core.tid < 0) continue;
            const char* contig = sam_hdr_tid2name(header.get(), record->core.tid);
            if (contig == nullptr) continue;
            const auto start = record->core.pos;
            const auto end = std::max(start + 1, bam_endpos(record.get()));
            if (records.size() >= std::numeric_limits<std::uint32_t>::max()) {
                throw Error(ErrorCode::invalid_argument, "too many unindexed alignments to hold: " + resource_.uri);
            }
            index.add(contig, start, end, static_cast<std::uint32_t>(records.size()));
            records.emplace_back(bam_dup1(record.get()));
            if (!records.back()) throw Error(ErrorCode::io_error, "out of memory reading alignments");
        }
        index.finish();
        memory_records_ = std::move(records);
        memory_index_ = std::move(index);
        memory_loaded_ = true;
    }

    Resource resource_;
    mutable detail::HtsFilePtr file_;
    std::unique_ptr<sam_hdr_t, SamHeaderDeleter> header_;
    std::unique_ptr<hts_idx_t, HtsIndexDeleter> index_;
    std::vector<SequenceInfo> sequences_;
    std::string header_text_;
    detail::ContigResolver resolver_;
    mutable std::mutex mutex_;
    mutable bool memory_loaded_ = false;
    mutable std::vector<BamRecordPtr> memory_records_;
    mutable detail::IntervalIndex memory_index_;
};

}  // namespace

std::vector<Alignment> AlignmentReader::query(const GenomicInterval& interval, const AlignmentOptions& options) const {
    std::vector<Alignment> results;
    for (auto& alignment : get(interval)) {
        if (!passes(alignment, options)) continue;
        if (!options.include_sequence) alignment.sequence.clear();
        if (!options.include_qualities) alignment.qualities.clear();
        if (!options.include_tags) alignment.tags.clear();
        if (!options.include_raw_record) alignment.raw_record.clear();
        results.push_back(std::move(alignment));
    }
    return results;
}

void AlignmentReader::for_each(const GenomicInterval& interval, const AlignmentOptions& options,
                               const AlignmentVisitor& visitor) const {
    for (const auto& alignment : query(interval, options)) {
        if (!visitor(alignment)) return;
    }
}

std::unique_ptr<AlignmentReader> open_alignments(const Resource& resource) {
    return std::make_unique<HtsAlignmentReader>(resource);
}

}  // namespace igv
