#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "sources.hpp"

namespace igv::detail {

// Splits the interval into min(bins, length) bins of near-equal size.
[[nodiscard]] std::vector<SignalBin> make_bins(const GenomicInterval& interval, std::size_t bins);

// Adds a constant value over [start, end), weighted by the bases each bin overlaps.
void add_value(std::vector<SignalBin>& bins, std::int64_t start, std::int64_t end, double value);

// Adds a precomputed summary of [start, end), split between bins in
// proportion to how much of the range each one overlaps.
void add_summary(std::vector<SignalBin>& bins, std::int64_t start, std::int64_t end, const SignalStatistics& summary);

// Adds feature depth: each base's value is the number of features covering it.
void add_depth(std::vector<SignalBin>& bins, const std::vector<Feature>& features);

}  // namespace igv::detail
