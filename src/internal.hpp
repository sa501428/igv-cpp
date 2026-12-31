#pragma once

#include <algorithm>
#include <charconv>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <htslib/hfile.h>
#include <htslib/hts.h>
#include <htslib/kseq.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>

#include "igv/error.hpp"
#include "igv/interval.hpp"
#include "igv/records.hpp"
#include "igv/resource.hpp"

namespace igv::detail {

struct HtsFileDeleter {
    void operator()(htsFile* file) const noexcept {
        if (file != nullptr) hts_close(file);
    }
};
using HtsFilePtr = std::unique_ptr<htsFile, HtsFileDeleter>;

struct TbxDeleter {
    void operator()(tbx_t* index) const noexcept {
        if (index != nullptr) tbx_destroy(index);
    }
};
using TbxPtr = std::unique_ptr<tbx_t, TbxDeleter>;

struct HtsIteratorDeleter {
    void operator()(hts_itr_t* iterator) const noexcept {
        if (iterator != nullptr) hts_itr_destroy(iterator);
    }
};
using HtsIteratorPtr = std::unique_ptr<hts_itr_t, HtsIteratorDeleter>;

class KString {
public:
    KString() = default;
    ~KString() { std::free(value_.s); }
    KString(const KString&) = delete;
    KString& operator=(const KString&) = delete;

    [[nodiscard]] kstring_t* get() noexcept { return &value_; }
    [[nodiscard]] std::string_view view() const noexcept {
        return value_.s == nullptr ? std::string_view{} : std::string_view(value_.s, value_.l);
    }

private:
    kstring_t value_{0, 0, nullptr};
};

[[nodiscard]] inline bool next_text_line(htsFile* file, KString& line) {
    const int status = hts_getline(file, KS_SEP_LINE, line.get());
    if (status < -1) throw Error(ErrorCode::io_error, "failed reading text resource");
    return status >= 0;
}

[[nodiscard]] inline bool record_read_succeeded(int status) {
    if (status < -1) throw Error(ErrorCode::malformed_data, "failed reading alignment or variant record");
    return status >= 0;
}

struct HFileDeleter {
    void operator()(hFILE* file) const noexcept;
};
using HFilePtr = std::unique_ptr<hFILE, HFileDeleter>;

// Opens a URI with Resource::http_headers attached to HTTP(S) requests.
[[nodiscard]] HFilePtr open_hfile(const Resource& resource);
[[nodiscard]] HFilePtr open_hfile(const Resource& resource, const std::string& uri);
[[nodiscard]] HtsFilePtr open_hts(const Resource& resource);

// htslib fetches remote indexes itself, without custom headers. When a
// resource has headers, this downloads its index (the explicit index_uri, or
// the first of uri + each default suffix that exists) to a temporary file
// that lives as long as this object. path() is null when htslib should find
// the index itself.
class IndexFile {
public:
    IndexFile(const Resource& resource, std::initializer_list<std::string_view> default_suffixes);
    ~IndexFile();
    IndexFile(const IndexFile&) = delete;
    IndexFile& operator=(const IndexFile&) = delete;
    [[nodiscard]] const char* path() const noexcept;

private:
    std::optional<std::string> explicit_;
    std::optional<std::filesystem::path> temporary_;
};

// Maps query contig names to the names a file uses.
class ContigResolver {
public:
    ContigResolver() = default;
    ContigResolver(const std::vector<std::string>& names, const Resource& resource);
    void add_aliases(const Resource& resource);
    void add(const std::string& name);
    [[nodiscard]] std::optional<std::string> resolve(std::string_view query) const;

private:
    std::map<std::string, std::string, std::less<>> exact_;
    std::map<std::string, std::string, std::less<>> folded_;
    std::map<std::string, std::string, std::less<>> aliases_;
};

// Overlap index over records held in memory: per contig, entries sorted by
// start with a running maximum end, so a query is a binary search plus a scan
// of the candidates.
class IntervalIndex {
public:
    void add(const std::string& contig, std::int64_t start, std::int64_t end, std::uint32_t record);
    void finish();
    // Appends the matching record numbers, unique and in increasing order.
    void query(const GenomicInterval& interval, std::vector<std::uint32_t>& records) const;
    [[nodiscard]] std::vector<std::string> contigs() const;

private:
    struct Entry {
        std::int64_t start;
        std::int64_t end;
        std::uint32_t record;
    };
    struct Contig {
        std::vector<Entry> entries;
        std::vector<std::int64_t> max_end;
    };
    std::map<std::string, Contig, std::less<>> contigs_;
};

[[nodiscard]] inline std::vector<std::string_view> split(std::string_view value, char delimiter) {
    std::vector<std::string_view> fields;
    std::size_t begin = 0;
    while (begin <= value.size()) {
        const auto end = value.find(delimiter, begin);
        if (end == std::string_view::npos) {
            fields.emplace_back(value.substr(begin));
            break;
        }
        fields.emplace_back(value.substr(begin, end - begin));
        begin = end + 1;
    }
    return fields;
}

// BED-family files are formally tab-delimited, but many tools emit simple
// whitespace-delimited BED/bedGraph/BEDPE files. Preserve tabs when present so
// names may contain spaces, and otherwise accept runs of ASCII whitespace.
[[nodiscard]] inline std::vector<std::string_view> split_columns(std::string_view value) {
    if (value.find('\t') != std::string_view::npos) return split(value, '\t');
    std::vector<std::string_view> fields;
    std::size_t begin = 0;
    while (begin < value.size()) {
        while (begin < value.size() && std::isspace(static_cast<unsigned char>(value[begin])) != 0) ++begin;
        if (begin == value.size()) break;
        std::size_t end = begin;
        while (end < value.size() && std::isspace(static_cast<unsigned char>(value[end])) == 0) ++end;
        fields.emplace_back(value.substr(begin, end - begin));
        begin = end;
    }
    return fields;
}

[[nodiscard]] inline std::string trim(std::string_view value) {
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.front())) != 0) {
        value.remove_prefix(1);
    }
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.back())) != 0) {
        value.remove_suffix(1);
    }
    return std::string(value);
}

template <typename Integer>
[[nodiscard]] Integer parse_integer(std::string_view value, std::string_view field_name) {
    Integer parsed{};
    const auto* begin = value.data();
    const auto* end = begin + value.size();
    const auto result = std::from_chars(begin, end, parsed);
    if (result.ec != std::errc{} || result.ptr != end) {
        throw Error(ErrorCode::malformed_data,
                    "invalid integer in " + std::string(field_name) + ": " + std::string(value));
    }
    return parsed;
}

[[nodiscard]] inline double parse_double(std::string_view value, std::string_view field_name) {
    std::string copy(value);
    char* end = nullptr;
    errno = 0;
    const double parsed = std::strtod(copy.c_str(), &end);
    if (errno != 0 || end == copy.c_str() || end != copy.c_str() + copy.size()) {
        throw Error(ErrorCode::malformed_data,
                    "invalid number in " + std::string(field_name) + ": " + copy);
    }
    return parsed;
}

[[nodiscard]] inline TbxPtr load_tabix(const Resource& resource) {
    // Only bgzipped files can be tabix-indexed; skip the index probe (which
    // costs HTTP requests for remote files) for plain text.
    std::string name = resource.uri.substr(0, resource.uri.find('?'));
    if (!resource.index_uri && !name.ends_with(".gz") && !name.ends_with(".bgz") && !name.ends_with(".bgzf")) {
        return nullptr;
    }
    const IndexFile index(resource, {".tbi", ".csi"});
    tbx_t* raw = tbx_index_load3(resource.uri.c_str(), index.path(), HTS_IDX_SILENT_FAIL);
    return TbxPtr(raw);
}

template <typename Parse, typename Result>
[[nodiscard]] RecordBatch<Result> read_text_records(
    const Resource& resource,
    std::size_t max_records,
    Parse&& parse_record) {
    RecordBatch<Result> batch;
    batch.records.reserve(std::min<std::size_t>(max_records, 4096));
    auto file = open_hts(resource);
    KString line;
    while (next_text_line(file.get(), line)) {
        std::optional<Result> parsed;
        try {
            parsed = parse_record(line.view());
        } catch (const Error& error) {
            if (error.code() != ErrorCode::malformed_data) throw;
            ++batch.skipped_records;
            continue;
        }
        if (!parsed) continue;
        if (batch.records.size() >= max_records) {
            batch.truncated = true;
            break;
        }
        batch.records.emplace_back(std::move(*parsed));
    }
    return batch;
}

[[nodiscard]] inline std::string lower(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return value;
}

}  // namespace igv::detail
