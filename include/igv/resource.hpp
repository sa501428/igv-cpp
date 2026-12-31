#pragma once

#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace igv {

struct Resource {
    std::string uri;
    std::optional<std::string> index_uri;
    std::optional<std::string> reference_uri;
    std::optional<std::string> format;
    // Sent with every HTTP(S) request for this resource and its index, for
    // example {"Authorization", "Bearer ..."}. Ignored for local files.
    std::vector<std::pair<std::string, std::string>> http_headers;
    // Extra contig names to accept in queries, as {query name, name in this
    // file}. Readers already match chr1/1, chrM/MT/M, and case differences on
    // their own; this covers anything else, such as NC_000001.11 -> chr1.
    std::vector<std::pair<std::string, std::string>> contig_aliases;

    [[nodiscard]] bool remote() const noexcept {
        return uri.starts_with("http://") || uri.starts_with("https://");
    }
};

}  // namespace igv
