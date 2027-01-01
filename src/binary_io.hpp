#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include <htslib/hfile.h>

#include "igv/error.hpp"
#include "igv/resource.hpp"

namespace igv::detail {

enum class ByteOrder { little, big };

class Cursor {
public:
    Cursor(std::span<const std::byte> data, ByteOrder order, std::string_view format = "big binary")
        : data_(data), order_(order), format_(format) {}

    template <typename T>
    T read() {
        static_assert(std::is_trivially_copyable_v<T>);
        if (sizeof(T) > remaining()) truncated();
        T value{};
        std::memcpy(&value, data_.data() + position_, sizeof(T));
        position_ += sizeof(T);
        if constexpr (sizeof(T) > 1) {
            if ((order_ == ByteOrder::little) != (std::endian::native == std::endian::little)) {
                auto bytes = std::bit_cast<std::array<std::byte, sizeof(T)>>(value);
                std::reverse(bytes.begin(), bytes.end());
                value = std::bit_cast<T>(bytes);
            }
        }
        return value;
    }

    std::string fixed_string(std::size_t size) {
        if (size > remaining()) truncated();
        const auto* chars = reinterpret_cast<const char*>(data_.data() + position_);
        std::size_t length = 0;
        while (length < size && chars[length] != '\0') ++length;
        position_ += size;
        return std::string(chars, length);
    }

    std::string c_string() {
        const auto begin = position_;
        while (position_ < data_.size() && data_[position_] != std::byte{0}) ++position_;
        if (position_ == data_.size()) truncated();
        const auto* chars = reinterpret_cast<const char*>(data_.data() + begin);
        std::string value(chars, position_ - begin);
        ++position_;
        return value;
    }

    [[nodiscard]] std::size_t remaining() const noexcept { return data_.size() - position_; }

private:
    [[noreturn]] void truncated() const {
        throw Error(ErrorCode::malformed_data, "truncated " + std::string(format_) + " structure");
    }

    std::span<const std::byte> data_;
    ByteOrder order_;
    std::string_view format_;
    std::size_t position_{};
};

class RandomAccessFile {
public:
    explicit RandomAccessFile(const Resource& resource, std::string_view format = "big binary") : format_(format) {
        if (!resource.http_headers.empty()) {
            throw Error(ErrorCode::unsupported_format, "custom headers are not supported for " + std::string(format_) + " resources");
        }
        file_.reset(hopen(resource.uri.c_str(), "r"));
        if (!file_) {
            const auto code = errno == ENOENT ? ErrorCode::not_found : ErrorCode::io_error;
            throw Error(code, "could not open " + std::string(format_) + " resource");
        }
    }

    std::vector<std::byte> read(std::uint64_t offset, std::size_t size) {
        if (offset > static_cast<std::uint64_t>(std::numeric_limits<off_t>::max())) {
            throw Error(ErrorCode::io_error, std::string(format_) + " offset exceeds platform limits");
        }
        if (hseek(file_.get(), static_cast<off_t>(offset), SEEK_SET) < 0) {
            throw Error(ErrorCode::io_error, "could not seek in " + std::string(format_) + " resource");
        }
        std::vector<std::byte> result(size);
        std::size_t completed = 0;
        while (completed < size) {
            const auto count = hread(file_.get(), result.data() + completed, size - completed);
            if (count <= 0) throw Error(ErrorCode::io_error, "short read in " + std::string(format_) + " resource");
            completed += static_cast<std::size_t>(count);
        }
        return result;
    }

private:
    struct Deleter {
        void operator()(hFILE* file) const noexcept { if (file != nullptr) (void)hclose(file); }
    };
    std::unique_ptr<hFILE, Deleter> file_;
    std::string_view format_;
};

}  // namespace igv::detail
