#pragma once

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "igv/records.hpp"
#include "igv/resource.hpp"

namespace igv {

struct TdfMetadata {
    int version{};
    std::string track_line;
    std::string genome;
    std::vector<std::string> track_names;
    std::vector<std::string> window_functions;
    Attributes root_attributes;
    std::vector<std::string> datasets;
};

struct TdfTile {
    std::vector<std::int64_t> starts, ends;  // zero-based, half-open
    std::vector<std::vector<float>> values;  // one row per track name
};

class TdfReader {
public:
    virtual ~TdfReader() = default;
    // Raw scores for one sample; get(interval) selects the first track.
    [[nodiscard]] std::vector<SignalValue> get(const GenomicInterval& interval, std::size_t track = 0) const;
    [[nodiscard]] virtual const TdfMetadata& metadata() const noexcept = 0;
    [[nodiscard]] virtual std::optional<std::int64_t> tile_width(std::string_view dataset) const = 0;
    // Whole file tiles intersecting the inclusive position range. A missing dataset returns no tiles.
    [[nodiscard]] virtual std::vector<TdfTile> read_tiles(std::string_view dataset, std::int64_t first,
                                                          std::int64_t last) const = 0;
};

[[nodiscard]] std::unique_ptr<TdfReader> open_tdf(const Resource& resource);

}  // namespace igv
