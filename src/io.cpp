#include <algorithm>
#include <atomic>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include "internal.hpp"

namespace igv::detail {

void HFileDeleter::operator()(hFILE* file) const noexcept {
    if (file != nullptr) (void)hclose(file);
}

namespace {

bool http_uri(std::string_view uri) {
    return uri.starts_with("http://") || uri.starts_with("https://");
}

std::string header_line(const std::pair<std::string, std::string>& header) {
    for (const char c : header.first + header.second) {
        if (c == '\r' || c == '\n') throw Error(ErrorCode::invalid_argument, "HTTP header contains a line break");
    }
    return header.first + ": " + header.second;
}

}  // namespace

HFilePtr open_hfile(const Resource& resource, const std::string& uri) {
    hFILE* file = nullptr;
    if (!resource.http_headers.empty() && http_uri(uri)) {
        std::vector<std::string> lines;
        lines.reserve(resource.http_headers.size());
        for (const auto& header : resource.http_headers) lines.push_back(header_line(header));
        std::vector<const char*> pointers;
        pointers.reserve(lines.size() + 1);
        for (const auto& line : lines) pointers.push_back(line.c_str());
        pointers.push_back(nullptr);
        // "httphdr:v" takes a null-terminated array of "Name: value" strings.
        // It needs htslib built with libcurl, which every HTTPS-capable build is.
        // A ":" in the mode tells hopen that key/value options follow.
        file = hopen(uri.c_str(), "r:", "httphdr:v", pointers.data(), static_cast<const char*>(nullptr));
    } else {
        file = hopen(uri.c_str(), "r");
    }
    if (file == nullptr) throw Error(ErrorCode::io_error, "could not open resource: " + uri);
    return HFilePtr(file);
}

HFilePtr open_hfile(const Resource& resource) {
    return open_hfile(resource, resource.uri);
}

HtsFilePtr open_hts(const Resource& resource) {
    if (resource.http_headers.empty() || !resource.remote()) {
        HtsFilePtr file(hts_open(resource.uri.c_str(), "r"));
        if (!file) throw Error(ErrorCode::io_error, "could not open resource: " + resource.uri);
        return file;
    }
    auto stream = open_hfile(resource);
    // On success the htsFile owns the stream; on failure the caller still does.
    HtsFilePtr file(hts_hopen(stream.get(), resource.uri.c_str(), "r"));
    if (!file) throw Error(ErrorCode::io_error, "could not open resource: " + resource.uri);
    (void)stream.release();
    return file;
}

IndexFile::IndexFile(const Resource& resource, std::initializer_list<std::string_view> default_suffixes) {
    if (resource.index_uri) explicit_ = *resource.index_uri;
    if (resource.http_headers.empty()) return;

    std::vector<std::string> candidates;
    if (explicit_) {
        if (!http_uri(*explicit_)) return;
        candidates.push_back(*explicit_);
    } else {
        if (!resource.remote()) return;
        const auto query = resource.uri.find('?');
        const auto base = resource.uri.substr(0, query);
        const auto parameters = query == std::string::npos ? std::string{} : resource.uri.substr(query);
        for (const auto suffix : default_suffixes) candidates.push_back(base + std::string(suffix) + parameters);
    }

    static std::atomic<std::uint64_t> counter{0};
    std::random_device random;
    for (const auto& candidate : candidates) {
        HFilePtr source;
        try {
            source = open_hfile(resource, candidate);
        } catch (const Error&) {
            continue;
        }
        auto extension = std::filesystem::path(candidate.substr(0, candidate.find('?'))).extension().string();
        const auto name = "igv-cpp-index-" + std::to_string(random()) + "-" +
                          std::to_string(counter.fetch_add(1)) + extension;
        auto path = std::filesystem::temp_directory_path() / name;
        std::ofstream output(path, std::ios::binary);
        std::vector<char> buffer(1 << 16);
        bool ok = static_cast<bool>(output);
        while (ok) {
            const auto count = hread(source.get(), buffer.data(), buffer.size());
            if (count < 0) ok = false;
            if (count <= 0) break;
            output.write(buffer.data(), count);
            ok = static_cast<bool>(output);
        }
        output.close();
        if (ok) {
            temporary_ = std::move(path);
            return;
        }
        std::error_code ignored;
        std::filesystem::remove(path, ignored);
    }
}

IndexFile::~IndexFile() {
    if (temporary_) {
        std::error_code ignored;
        std::filesystem::remove(*temporary_, ignored);
    }
}

const char* IndexFile::path() const noexcept {
    if (temporary_) return temporary_->c_str();
    if (explicit_) return explicit_->c_str();
    return nullptr;
}

namespace {

std::string fold(std::string_view name) {
    std::string value = lower(std::string(name));
    if (value.starts_with("chr")) value.erase(0, 3);
    if (value == "m" || value == "mt") value = "m";
    return value;
}

}  // namespace

ContigResolver::ContigResolver(const std::vector<std::string>& names, const Resource& resource) {
    for (const auto& name : names) add(name);
    add_aliases(resource);
}

void ContigResolver::add_aliases(const Resource& resource) {
    for (const auto& [query, name] : resource.contig_aliases) aliases_[query] = name;
}

void ContigResolver::add(const std::string& name) {
    exact_.emplace(name, name);
    folded_.emplace(fold(name), name);
}

std::optional<std::string> ContigResolver::resolve(std::string_view query) const {
    if (const auto found = exact_.find(query); found != exact_.end()) return found->second;
    if (const auto alias = aliases_.find(query); alias != aliases_.end()) {
        if (const auto found = exact_.find(alias->second); found != exact_.end()) return found->second;
    }
    if (const auto found = folded_.find(fold(query)); found != folded_.end()) return found->second;
    return std::nullopt;
}

void IntervalIndex::add(const std::string& contig, std::int64_t start, std::int64_t end, std::uint32_t record) {
    // Empty records never overlap anything (see GenomicInterval::overlaps).
    if (end <= start) return;
    auto found = contigs_.find(contig);
    if (found == contigs_.end()) found = contigs_.emplace(contig, Contig{}).first;
    found->second.entries.push_back({start, end, record});
}

void IntervalIndex::finish() {
    for (auto& [name, contig] : contigs_) {
        std::stable_sort(contig.entries.begin(), contig.entries.end(),
                         [](const Entry& a, const Entry& b) { return a.start < b.start; });
        contig.max_end.resize(contig.entries.size());
        std::int64_t running = std::numeric_limits<std::int64_t>::min();
        for (std::size_t i = 0; i < contig.entries.size(); ++i) {
            running = std::max(running, contig.entries[i].end);
            contig.max_end[i] = running;
        }
    }
}

void IntervalIndex::query(const GenomicInterval& interval, std::vector<std::uint32_t>& records) const {
    if (interval.end <= interval.start) return;
    const auto found = contigs_.find(interval.contig);
    if (found == contigs_.end()) return;
    const auto& contig = found->second;
    // max_end never decreases, so every entry before the first one whose
    // running maximum passes the query start ends at or before it.
    const auto first = std::upper_bound(contig.max_end.begin(), contig.max_end.end(), interval.start);
    const auto before = records.size();
    for (auto i = static_cast<std::size_t>(first - contig.max_end.begin()); i < contig.entries.size(); ++i) {
        const auto& entry = contig.entries[i];
        if (entry.start >= interval.end) break;
        if (entry.end > interval.start) records.push_back(entry.record);
    }
    std::sort(records.begin() + static_cast<std::ptrdiff_t>(before), records.end());
    records.erase(std::unique(records.begin() + static_cast<std::ptrdiff_t>(before), records.end()), records.end());
}

std::vector<std::string> IntervalIndex::contigs() const {
    std::vector<std::string> names;
    names.reserve(contigs_.size());
    for (const auto& [name, contig] : contigs_) names.push_back(name);
    return names;
}

}  // namespace igv::detail
