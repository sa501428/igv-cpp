#include "igv/igv.hpp"

#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <zlib.h>

namespace {

void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template <typename T>
void append_number(std::string& bytes, T value) {
    for (std::size_t i = 0; i < sizeof(T); ++i)
        bytes.push_back(static_cast<char>((value >> (8 * i)) & 0xff));
}

void append_string(std::string& bytes, std::string_view value) {
    bytes.append(value);
    bytes.push_back('\0');
}

std::string fixture(bool compressed) {
    std::string metadata;
    append_number<std::uint32_t>(metadata, 1);
    append_string(metadata, "mean");
    append_string(metadata, "COVERAGE");
    append_string(metadata, "track name=fixture");
    append_number<std::uint32_t>(metadata, 2);
    append_string(metadata, "A");
    append_string(metadata, "B");
    append_string(metadata, "hg19");
    append_number<std::uint32_t>(metadata, compressed ? 1 : 0);

    std::string tile;
    append_string(tile, "fixedStep");
    append_number<std::uint32_t>(tile, 2);
    append_number<std::uint32_t>(tile, 10);
    append_number(tile, std::bit_cast<std::uint32_t>(5.0f));
    for (const float value : {0.25f, 0.5f, 0.75f, 1.0f}) append_number(tile, std::bit_cast<std::uint32_t>(value));
    if (compressed) {
        auto size = compressBound(static_cast<uLong>(tile.size()));
        std::string zipped(size, '\0');
        check(compress2(reinterpret_cast<Bytef*>(zipped.data()), &size,
                        reinterpret_cast<const Bytef*>(tile.data()), static_cast<uLong>(tile.size()), Z_DEFAULT_COMPRESSION) == Z_OK,
              "could not compress fixture tile");
        zipped.resize(size);
        tile = std::move(zipped);
    }
    std::string dataset;
    append_number<std::uint32_t>(dataset, 0);
    append_string(dataset, "FLOAT");
    append_number(dataset, std::bit_cast<std::uint32_t>(100.0f));
    append_number<std::uint32_t>(dataset, 1);
    append_number<std::uint64_t>(dataset, 24 + metadata.size());
    append_number<std::uint32_t>(dataset, static_cast<std::uint32_t>(tile.size()));

    std::string index;
    append_number<std::uint32_t>(index, 1);
    append_string(index, "/chr1/raw");
    append_number<std::uint64_t>(index, 24 + metadata.size() + tile.size());
    append_number<std::uint32_t>(index, static_cast<std::uint32_t>(dataset.size()));
    append_number<std::uint32_t>(index, 0);

    std::string header("TDF3", 4);
    append_number<std::uint32_t>(header, 3);
    append_number<std::uint64_t>(header, 24 + metadata.size() + tile.size() + dataset.size());
    append_number<std::uint32_t>(header, static_cast<std::uint32_t>(index.size()));
    append_number<std::uint32_t>(header, static_cast<std::uint32_t>(metadata.size()));
    return header + metadata + tile + dataset + index;
}

}  // namespace

int main(int argc, char** argv) {
    check(argc == 2, "expected test directory");
    const auto dir = std::filesystem::path(argv[1]);
    for (const bool compressed : {false, true}) {
        const auto path = dir / (compressed ? "compressed-fixture.tdf" : "raw-fixture.tdf");
        std::ofstream(path, std::ios::binary) << fixture(compressed);
        auto reader = igv::open_tdf({.uri = path.string()});
        const auto& meta = reader->metadata();
        check(meta.genome == "hg19" && meta.version == 3 && meta.track_names == std::vector<std::string>{"A", "B"}, "incorrect metadata");
        check(reader->tile_width("/chr1/raw") == 100 && !reader->tile_width("/chr2/raw"), "incorrect index");
        const auto tiles = reader->read_tiles("/chr1/raw", 10, 11);
        check(tiles.size() == 1 && tiles[0].starts == std::vector<std::int64_t>{10, 15} &&
              tiles[0].ends == std::vector<std::int64_t>{15, 20} && tiles[0].values[1][1] == 1, "incorrect tile");
        check(reader->read_tiles("/chr1/raw", 100, 101).empty(), "incorrect out-of-range tile");
        const auto scores = reader->get({"chr1", 10, 11}, 1);
        check(scores.size() == 1 && scores[0].value == 0.75, "wrong raw track value");
        check(igv::detect_format({.uri = path.string()}) == igv::Format::tdf, "TDF extension was not recognized");
        {
            const auto generic = igv::open_reader({.uri = path.string()});
            check(std::holds_alternative<std::unique_ptr<igv::TdfReader>>(generic), "factory did not open TDF");
        }
        reader.reset();
        std::filesystem::remove(path);
    }
    const auto bad = dir / "invalid-fixture.tdf";
    std::ofstream(bad, std::ios::binary) << std::string(24, '.') << "invalid";
    bool rejected = false;
    try {
        (void)igv::open_tdf({.uri = bad.string()});
    } catch (const igv::Error& error) {
        rejected = error.code() == igv::ErrorCode::malformed_data;
    }
    std::filesystem::remove(bad);
    check(rejected, "invalid TDF accepted");
}
