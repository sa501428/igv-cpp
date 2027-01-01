#include "igv/tdf.hpp"

#include "binary_io.hpp"

#include <cmath>
#include <map>
#include <mutex>

#include <zlib.h>

namespace igv {
namespace {

using detail::ByteOrder;
using detail::Cursor;
using detail::RandomAccessFile;

constexpr std::size_t max_block_size = std::size_t{1} << 29;

[[noreturn]] void malformed(const char* message) { throw Error(ErrorCode::malformed_data, message); }

std::size_t count(Cursor& cursor, std::size_t minimum_item_size) {
    const auto size = cursor.read<std::int32_t>();
    if (size < 0 || static_cast<std::size_t>(size) > cursor.remaining() / minimum_item_size)
        malformed("invalid TDF item count");
    return static_cast<std::size_t>(size);
}

Attributes attributes(Cursor& cursor) {
    Attributes pairs;
    for (auto left = count(cursor, 2); left > 0; --left) {
        auto key = cursor.c_string();
        pairs[std::move(key)] = cursor.c_string();
    }
    return pairs;
}

std::vector<std::byte> decompress(std::vector<std::byte>& data) {
    z_stream stream{};
    if (inflateInit2(&stream, 15 + 32) != Z_OK) throw Error(ErrorCode::io_error, "could not initialize TDF decompression");
    const std::unique_ptr<z_stream, int (*)(z_streamp)> guard(&stream, inflateEnd);
    stream.next_in = reinterpret_cast<Bytef*>(data.data());
    stream.avail_in = static_cast<uInt>(data.size());
    std::vector<std::byte> decoded;
    std::array<std::byte, 32768> buffer{};
    for (;;) {
        stream.next_out = reinterpret_cast<Bytef*>(buffer.data());
        stream.avail_out = static_cast<uInt>(buffer.size());
        const int status = inflate(&stream, Z_NO_FLUSH);
        if (status != Z_OK && status != Z_STREAM_END) malformed("invalid compressed TDF tile");
        const auto used = buffer.size() - stream.avail_out;
        if (used > max_block_size - decoded.size()) malformed("decompressed TDF tile exceeds size limit");
        decoded.insert(decoded.end(), buffer.begin(), buffer.begin() + static_cast<std::ptrdiff_t>(used));
        if (status == Z_STREAM_END) return decoded;
    }
}

struct Extent {
    std::int64_t offset{};
    std::int32_t size{};
};

Extent read_extent(Cursor& cursor) { return {cursor.read<std::int64_t>(), cursor.read<std::int32_t>()}; }

struct Dataset {
    std::int64_t tile_width{};
    std::vector<Extent> tiles;
};

class TdfFile final : public TdfReader {
public:
    explicit TdfFile(const Resource& resource) : file_(resource, "TDF") {
        const auto prefix = file_.read(0, 24);
        Cursor cursor(prefix, ByteOrder::little, "TDF header");
        const auto magic = cursor.fixed_string(4);
        if (!magic.starts_with("TDF") && !magic.starts_with("IBF")) malformed("invalid TDF magic");
        metadata_.version = cursor.read<std::int32_t>();
        if (metadata_.version < 1) malformed("invalid TDF version");
        const auto index_extent = read_extent(cursor);
        const auto header_extent = Extent{24, cursor.read<std::int32_t>()};
        const auto header_bytes = block(header_extent);
        Cursor header(header_bytes, ByteOrder::little, "TDF metadata");
        if (metadata_.version >= 2) {
            for (auto left = count(header, 1); left > 0; --left) metadata_.window_functions.push_back(header.c_string());
        } else metadata_.window_functions = {"mean"};
        header.c_string();  // data type
        metadata_.track_line = header.c_string();
        for (auto left = count(header, 1); left > 0; --left) metadata_.track_names.push_back(header.c_string());
        if (metadata_.track_names.empty()) malformed("TDF file has no tracks");
        if (metadata_.version > 2) {
            metadata_.genome = header.c_string();
            compressed_ = (header.read<std::int32_t>() & 1) != 0;
        }
        const auto index_bytes = block(index_extent);
        Cursor index(index_bytes, ByteOrder::little, "TDF index");
        for (auto left = count(index, 13); left > 0; --left) {
            auto name = index.c_string();
            extents_.insert_or_assign(std::move(name), read_extent(index));
        }
        for (const auto& [name, extent] : extents_) metadata_.datasets.push_back(name);
        for (auto left = count(index, 13); left > 0; --left) {
            const auto name = index.c_string();
            const auto extent = read_extent(index);
            if (name != "/") continue;
            const auto bytes = block(extent);
            Cursor root(bytes, ByteOrder::little, "TDF group");
            metadata_.root_attributes = attributes(root);
        }
    }

    const TdfMetadata& metadata() const noexcept override { return metadata_; }

    std::optional<std::int64_t> tile_width(std::string_view name) const override {
        const std::lock_guard lock(mutex_);
        const auto* data = dataset(name);
        return data ? std::optional(data->tile_width) : std::nullopt;
    }

    std::vector<TdfTile> read_tiles(std::string_view name, std::int64_t first, std::int64_t last) const override {
        if (last < 0 || last < first) return {};
        const std::lock_guard lock(mutex_);
        const auto* data = dataset(name);
        if (!data || data->tiles.empty()) return {};
        const auto low = static_cast<std::uint64_t>(std::max<std::int64_t>(0, first) / data->tile_width);
        const auto high = std::min<std::uint64_t>(static_cast<std::uint64_t>(last / data->tile_width), data->tiles.size() - 1);
        std::vector<TdfTile> tiles;
        for (auto i = low; i <= high; ++i) {
            const auto& extent = data->tiles[static_cast<std::size_t>(i)];
            if (extent.offset < 0 || extent.size <= 0) continue;
            auto tile = read_tile(extent);
            if (!tile.starts.empty()) tiles.push_back(std::move(tile));
        }
        return tiles;
    }

private:
    std::vector<std::byte> block(const Extent& extent) const {
        if (extent.offset < 0 || extent.size < 0 || static_cast<std::size_t>(extent.size) > max_block_size)
            malformed("invalid TDF block extent");
        return file_.read(static_cast<std::uint64_t>(extent.offset), static_cast<std::size_t>(extent.size));
    }

    const Dataset* dataset(std::string_view name) const {
        if (const auto cached = datasets_.find(name); cached != datasets_.end()) return &cached->second;
        const auto extent = extents_.find(name);
        if (extent == extents_.end()) return nullptr;
        const auto bytes = block(extent->second);
        Cursor cursor(bytes, ByteOrder::little, "TDF dataset");
        const auto ignored_attributes = attributes(cursor);
        cursor.c_string();  // data type
        const double width = cursor.read<float>();
        if (!(width >= 1 && width <= 4e9)) malformed("invalid TDF tile width");
        Dataset decoded{static_cast<std::int64_t>(width), {}};
        const auto tiles = count(cursor, 12);
        decoded.tiles.reserve(tiles);
        for (std::size_t i = 0; i < tiles; ++i) decoded.tiles.push_back(read_extent(cursor));
        return &datasets_.emplace(extent->first, std::move(decoded)).first->second;
    }

    TdfTile read_tile(const Extent& extent) const {
        auto bytes = block(extent);
        if (compressed_) bytes = decompress(bytes);
        Cursor cursor(bytes, ByteOrder::little, "TDF tile");
        const auto kind = cursor.c_string();
        const auto samples = metadata_.track_names.size();
        TdfTile tile;
        if (kind == "fixedStep") {
            const auto positions = count(cursor, sizeof(float) * samples);
            const auto start = cursor.read<std::int32_t>();
            const double span = cursor.read<float>();
            if (!std::isfinite(span) || span <= 0 || span * static_cast<double>(positions) >= 0x1p62)
                malformed("invalid TDF fixed-step span");
            for (std::size_t i = 0; i < positions; ++i) {
                tile.starts.push_back(start + static_cast<std::int64_t>(static_cast<double>(i) * span));
                tile.ends.push_back(start + static_cast<std::int64_t>(static_cast<double>(i + 1) * span));
            }
        } else if (kind == "variableStep") {
            cursor.read<std::int32_t>();  // tile start
            const double span = cursor.read<float>();
            if (!std::isfinite(span) || span <= 0 || span >= 0x1p62) malformed("invalid TDF variable-step span");
            const auto positions = count(cursor, sizeof(std::int32_t));
            for (std::size_t i = 0; i < positions; ++i) {
                const auto start = cursor.read<std::int32_t>();
                tile.starts.push_back(start);
                tile.ends.push_back(static_cast<std::int64_t>(start + span));
            }
        } else if (kind == "bed" || kind == "bedWithName") {
            const auto positions = count(cursor, 2 * sizeof(std::int32_t));
            tile.starts.resize(positions);
            tile.ends.resize(positions);
            for (auto& position : tile.starts) position = cursor.read<std::int32_t>();
            for (auto& position : tile.ends) position = cursor.read<std::int32_t>();
        } else throw Error(ErrorCode::unsupported_format, "unsupported TDF tile type: " + kind);

        if (kind != "fixedStep" && cursor.read<std::int32_t>() != static_cast<std::int32_t>(samples))
            malformed("wrong track count in TDF tile");
        const auto positions = tile.starts.size();
        if (positions > cursor.remaining() / sizeof(float) / samples) malformed("truncated TDF values");
        tile.values.assign(samples, std::vector<float>(positions));
        for (auto& track : tile.values)
            for (auto& value : track) value = cursor.read<float>();
        return tile;
    }

    mutable RandomAccessFile file_;
    mutable std::mutex mutex_;
    TdfMetadata metadata_;
    bool compressed_{};
    std::map<std::string, Extent, std::less<>> extents_;
    mutable std::map<std::string, Dataset, std::less<>> datasets_;
};

}  // namespace

std::vector<SignalValue> TdfReader::get(const GenomicInterval& interval, std::size_t track) const {
    interval.validate();
    if (track >= metadata().track_names.size()) throw Error(ErrorCode::invalid_argument, "TDF track index out of range");
    if (interval.start >= interval.end) return {};
    std::vector<SignalValue> out;
    for (const auto& tile : read_tiles("/" + interval.contig + "/raw", interval.start, interval.end - 1)) {
        for (std::size_t i = 0; i < tile.starts.size(); ++i) {
            const double value = tile.values[track][i];
            const GenomicInterval cell{interval.contig, tile.starts[i], tile.ends[i]};
            if (std::isfinite(value) && cell.overlaps(interval)) out.push_back({cell, value});
        }
    }
    return out;
}

std::unique_ptr<TdfReader> open_tdf(const Resource& resource) { return std::make_unique<TdfFile>(resource); }

}  // namespace igv
