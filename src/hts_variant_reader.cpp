#include "igv/readers.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <htslib/vcf.h>

#include "igv/format.hpp"
#include "sources.hpp"

namespace igv {
namespace {

struct BcfHeaderDeleter {
    void operator()(bcf_hdr_t* header) const noexcept {
        if (header != nullptr) bcf_hdr_destroy(header);
    }
};

struct BcfRecordDeleter {
    void operator()(bcf1_t* record) const noexcept {
        if (record != nullptr) bcf_destroy(record);
    }
};

struct HtsIndexDeleter {
    void operator()(hts_idx_t* index) const noexcept {
        if (index != nullptr) hts_idx_destroy(index);
    }
};

Attributes parse_info(std::string_view field) {
    Attributes result;
    if (field == "." || field.empty()) return result;
    for (const auto item : detail::split(field, ';')) {
        const auto separator = item.find('=');
        if (separator == std::string_view::npos) result.emplace(std::string(item), "true");
        else result.emplace(std::string(item.substr(0, separator)), std::string(item.substr(separator + 1)));
    }
    return result;
}

// The reference span of a record: INFO/END when present; otherwise SVLEN for
// symbolic deletions, duplications, inversions, and copy-number alleles
// (whose REF is only the padding base); otherwise the REF allele.
std::int64_t variant_end(std::int64_t start, const Variant& variant) {
    std::int64_t end = start + std::max<std::int64_t>(1, static_cast<std::int64_t>(variant.reference.size()));
    if (const auto it = variant.info.find("END"); it != variant.info.end()) {
        return detail::parse_integer<std::int64_t>(it->second, "INFO/END");
    }
    const auto svlen = variant.info.find("SVLEN");
    if (svlen == variant.info.end()) return end;
    const bool spans_reference = std::any_of(
        variant.alternate_alleles.begin(), variant.alternate_alleles.end(), [](const std::string& allele) {
            return allele.starts_with("<") && !allele.starts_with("<INS");
        });
    if (!spans_reference) return end;
    std::int64_t length = 0;
    for (const auto value : detail::split(svlen->second, ',')) {
        if (value.empty() || value == ".") continue;
        length = std::max(length, std::abs(detail::parse_integer<std::int64_t>(value, "INFO/SVLEN")));
    }
    return length > 0 ? std::max(end, start + 1 + length) : end;
}

Variant parse_vcf_record(std::string_view line, const std::vector<std::string>& samples, const VariantOptions& options) {
    const auto fields = detail::split(line, '\t');
    if (fields.size() < 8) {
        throw Error(ErrorCode::malformed_data, "VCF record requires at least eight tab-separated columns");
    }
    const auto start = detail::parse_integer<std::int64_t>(fields[1], "POS") - 1;
    Variant variant;
    variant.reference = std::string(fields[3]);
    variant.info = parse_info(fields[7]);
    if (fields[2] != ".") variant.id = std::string(fields[2]);
    if (fields[4] != ".") {
        for (const auto allele : detail::split(fields[4], ',')) variant.alternate_alleles.emplace_back(allele);
    }
    variant.interval = {std::string(fields[0]), start, variant_end(start, variant)};
    variant.interval.validate();
    if (fields[5] != ".") variant.quality = detail::parse_double(fields[5], "QUAL");
    if (fields[6] != ".") {
        for (const auto filter : detail::split(fields[6], ';')) variant.filters.emplace_back(filter);
    }
    if (options.include_calls && fields.size() > 8) {
        const auto keys = detail::split(fields[8], ':');
        const auto count = std::min(samples.size(), fields.size() - 9);
        variant.calls.reserve(count);
        for (std::size_t sample_index = 0; sample_index < count; ++sample_index) {
            SampleCall call;
            call.sample = samples[sample_index];
            const auto values = detail::split(fields[9 + sample_index], ':');
            for (std::size_t i = 0; i < keys.size(); ++i) {
                call.fields.emplace(std::string(keys[i]), i < values.size() ? std::string(values[i]) : ".");
            }
            variant.calls.push_back(std::move(call));
        }
    }
    if (options.include_raw_record) variant.raw_record = std::string(line);
    return variant;
}

void apply_options(Variant& variant, const VariantOptions& options) {
    if (!options.include_calls) variant.calls.clear();
    if (!options.include_raw_record) variant.raw_record.clear();
}

std::optional<std::int64_t> contig_length(std::string_view header, std::string_view contig) {
    const std::string prefix = "##contig=<ID=" + std::string(contig);
    auto begin = header.find(prefix);
    while (begin != std::string_view::npos) {
        const auto after = begin + prefix.size();
        if (after < header.size() && (header[after] == ',' || header[after] == '>')) break;
        begin = header.find(prefix, after);
    }
    if (begin == std::string_view::npos) return std::nullopt;
    const auto line_end = header.find('\n', begin);
    const auto line = header.substr(begin, line_end - begin);
    const auto length_pos = line.find("length=");
    if (length_pos == std::string_view::npos) return std::nullopt;
    auto value = line.substr(length_pos + 7);
    const auto end = value.find_first_of(",>");
    value = value.substr(0, end);
    return detail::parse_integer<std::int64_t>(value, "contig length");
}

// Converts a BCF record without formatting it as VCF text first. Values are
// formatted with the same htslib routines vcf_format1 uses, so the result
// matches parsing the VCF line.
Variant convert_bcf(const bcf_hdr_t* header, bcf1_t* record, const std::vector<std::string>& samples,
                    const VariantOptions& options) {
    if (bcf_unpack(record, options.include_calls ? BCF_UN_ALL : BCF_UN_SHR) != 0) {
        throw Error(ErrorCode::malformed_data, "could not unpack BCF record");
    }
    Variant variant;
    const char* contig = bcf_hdr_id2name(header, record->rid);
    if (record->n_allele > 0) variant.reference = record->d.allele[0];
    for (std::uint32_t i = 1; i < record->n_allele; ++i) variant.alternate_alleles.emplace_back(record->d.allele[i]);
    if (record->d.id != nullptr && std::string_view(record->d.id) != ".") variant.id = record->d.id;
    if (!bcf_float_is_missing(record->qual)) {
        detail::KString text;
        kputd(record->qual, text.get());
        variant.quality = detail::parse_double(text.view(), "QUAL");
    }
    for (int i = 0; i < record->d.n_flt; ++i) {
        variant.filters.emplace_back(bcf_hdr_int2id(header, BCF_DT_ID, record->d.flt[i]));
    }

    detail::KString value;
    for (std::uint32_t i = 0; i < record->n_info; ++i) {
        const bcf_info_t& info = record->d.info[i];
        if (info.vptr == nullptr) continue;
        const std::string key = bcf_hdr_int2id(header, BCF_DT_ID, info.key);
        if (info.len <= 0) {
            variant.info.emplace(key, "true");
            continue;
        }
        value.get()->l = 0;
        if (bcf_fmt_array(value.get(), info.len, info.type, info.vptr) < 0) {
            throw Error(ErrorCode::malformed_data, "could not format BCF INFO/" + key);
        }
        variant.info.emplace(key, std::string(value.view()));
    }

    const auto start = static_cast<std::int64_t>(record->pos);
    variant.interval = {contig == nullptr ? "*" : contig, start, variant_end(start, variant)};
    variant.interval.validate();

    if (options.include_calls && record->n_fmt > 0) {
        const auto count = std::min<std::size_t>(samples.size(), record->n_sample);
        variant.calls.resize(count);
        std::vector<std::pair<std::string, bcf_fmt_t*>> formats;
        for (std::uint32_t i = 0; i < record->n_fmt; ++i) {
            bcf_fmt_t* format = &record->d.fmt[i];
            if (format->p == nullptr) continue;
            formats.emplace_back(bcf_hdr_int2id(header, BCF_DT_ID, format->id), format);
        }
        for (std::size_t sample = 0; sample < count; ++sample) {
            SampleCall& call = variant.calls[sample];
            call.sample = samples[sample];
            for (const auto& [key, format] : formats) {
                value.get()->l = 0;
                if (key == "GT") {
                    bcf_format_gt(format, static_cast<int>(sample), value.get());
                } else if (bcf_fmt_array(value.get(), format->n, format->type,
                                         format->p + sample * static_cast<std::size_t>(format->size)) < 0) {
                    throw Error(ErrorCode::malformed_data, "could not format BCF FORMAT/" + key);
                }
                call.fields.emplace(key, value.view().empty() ? std::string(".") : std::string(value.view()));
            }
        }
    }

    if (options.include_raw_record) {
        detail::KString text;
        if (vcf_format1(header, record, text.get()) < 0) {
            throw Error(ErrorCode::malformed_data, "could not format BCF record");
        }
        auto line = text.view();
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.remove_suffix(1);
        variant.raw_record = std::string(line);
    }
    return variant;
}

class HtsVariantReader final : public VariantReader {
public:
    explicit HtsVariantReader(Resource resource)
        : resource_(std::move(resource)), binary_(detect_format(resource_) == Format::bcf) {
        auto file = detail::open_hts(resource_);
        header_.reset(bcf_hdr_read(file.get()));
        if (!header_) throw Error(ErrorCode::malformed_data, "could not read variant header: " + resource_.uri);

        detail::KString text;
        if (bcf_hdr_format(header_.get(), 0, text.get()) != 0) {
            throw Error(ErrorCode::malformed_data, "could not format variant header: " + resource_.uri);
        }
        header_text_ = std::string(text.view());
        for (int i = 0; i < bcf_hdr_nsamples(header_.get()); ++i) samples_.emplace_back(header_->samples[i]);

        int count = 0;
        const char** names = bcf_hdr_seqnames(header_.get(), &count);
        std::vector<std::string> contigs;
        if (names != nullptr) {
            for (int i = 0; i < count; ++i) {
                contigs.emplace_back(names[i]);
                sequences_.push_back({names[i], contig_length(header_text_, names[i]).value_or(0)});
            }
            std::free(static_cast<void*>(names));
        }

        if (!binary_) {
            text_ = std::make_unique<detail::TextSource<Variant>>(resource_, line_parser({}));
            indexed_ = text_->indexed();
            return;
        }

        const detail::IndexFile index_file(resource_, {".csi"});
        index_.reset(bcf_index_load3(resource_.uri.c_str(), index_file.path(), HTS_IDX_SILENT_FAIL));
        indexed_ = index_ != nullptr;
        if (indexed_) {
            file_ = std::move(file);
            resolver_ = detail::ContigResolver(contigs, resource_);
        } else {
            memory_ = std::make_unique<detail::MemorySource<Variant>>(resource_, [this] { return load_bcf(); });
        }
    }

    [[nodiscard]] const std::vector<SequenceInfo>& sequences() const noexcept override { return sequences_; }
    [[nodiscard]] const std::vector<std::string>& samples() const noexcept override { return samples_; }
    [[nodiscard]] const std::string& header_text() const noexcept override { return header_text_; }
    [[nodiscard]] bool indexed() const noexcept override { return indexed_; }

    [[nodiscard]] std::vector<Variant> get(const GenomicInterval& interval) const override {
        return query(interval, VariantOptions{});
    }

    [[nodiscard]] std::vector<Variant> query(const GenomicInterval& interval, const VariantOptions& options) const override {
        if (text_ && text_->tabix()) return text_->tabix()->query(interval, line_parser(options));
        std::vector<Variant> results;
        if (text_) results = text_->query(interval);
        else if (memory_) results = memory_->query(interval);
        else return query_indexed_bcf(interval, options);
        for (auto& variant : results) apply_options(variant, options);
        return results;
    }

private:
    [[nodiscard]] detail::LineParser<Variant> line_parser(const VariantOptions& options) const {
        return [this, options](std::string_view line) -> std::optional<Variant> {
            if (line.empty() || line.front() == '#') return std::nullopt;
            return parse_vcf_record(line, samples_, options);
        };
    }

    [[nodiscard]] std::vector<Variant> query_indexed_bcf(const GenomicInterval& interval, const VariantOptions& options) const {
        interval.validate();
        std::vector<Variant> results;
        const auto name = resolver_.resolve(interval.contig);
        if (!name) return results;
        const GenomicInterval file_interval{*name, interval.start, interval.end};
        std::lock_guard lock(mutex_);
        const int tid = bcf_hdr_name2id(header_.get(), name->c_str());
        if (tid < 0) return results;
        detail::HtsIteratorPtr iterator(bcf_itr_queryi(index_.get(), tid, interval.start, interval.end));
        if (!iterator) return results;
        std::unique_ptr<bcf1_t, BcfRecordDeleter> record(bcf_init());
        while (detail::record_read_succeeded(bcf_itr_next(file_.get(), iterator.get(), record.get()))) {
            auto variant = convert_bcf(header_.get(), record.get(), samples_, options);
            if (variant.interval.overlaps(file_interval)) results.push_back(std::move(variant));
        }
        detail::restore_contig_names(results, *name, interval.contig);
        return results;
    }

    [[nodiscard]] std::vector<Variant> load_bcf() const {
        auto file = detail::open_hts(resource_);
        std::unique_ptr<bcf_hdr_t, BcfHeaderDeleter> header(bcf_hdr_read(file.get()));
        if (!header) throw Error(ErrorCode::malformed_data, "could not read BCF header: " + resource_.uri);
        std::unique_ptr<bcf1_t, BcfRecordDeleter> record(bcf_init());
        std::vector<Variant> variants;
        while (detail::record_read_succeeded(bcf_read(file.get(), header.get(), record.get()))) {
            variants.push_back(convert_bcf(header.get(), record.get(), samples_, VariantOptions{}));
        }
        return variants;
    }

    Resource resource_;
    bool binary_{};
    bool indexed_{};
    std::unique_ptr<bcf_hdr_t, BcfHeaderDeleter> header_;
    std::vector<SequenceInfo> sequences_;
    std::vector<std::string> samples_;
    std::string header_text_;

    std::unique_ptr<detail::TextSource<Variant>> text_;
    std::unique_ptr<detail::MemorySource<Variant>> memory_;
    detail::HtsFilePtr file_;
    std::unique_ptr<hts_idx_t, HtsIndexDeleter> index_;
    detail::ContigResolver resolver_;
    mutable std::mutex mutex_;
};

}  // namespace

std::vector<Variant> VariantReader::query(const GenomicInterval& interval, const VariantOptions& options) const {
    auto results = get(interval);
    for (auto& variant : results) apply_options(variant, options);
    return results;
}

std::unique_ptr<VariantReader> open_variants(const Resource& resource) {
    return std::make_unique<HtsVariantReader>(resource);
}

}  // namespace igv
