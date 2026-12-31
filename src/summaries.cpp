#include "summaries.hpp"

#include <algorithm>

#include "igv/readers.hpp"

namespace igv {
namespace detail {
namespace {

__extension__ using Wide = __int128;

// Index of the first bin that ends after `position`.
std::size_t first_bin(const std::vector<SignalBin>& bins, std::int64_t position) {
    const auto found = std::upper_bound(bins.begin(), bins.end(), position, [](std::int64_t value, const SignalBin& bin) {
        return value < bin.interval.end;
    });
    return static_cast<std::size_t>(found - bins.begin());
}

void merge(SignalStatistics& target, double covered, double minimum, double maximum, double sum, double sum_squares) {
    if (covered <= 0) return;
    if (target.empty()) {
        target.minimum = minimum;
        target.maximum = maximum;
    } else {
        target.minimum = std::min(target.minimum, minimum);
        target.maximum = std::max(target.maximum, maximum);
    }
    target.covered_bases += covered;
    target.sum += sum;
    target.sum_squares += sum_squares;
}

}  // namespace

std::vector<SignalBin> make_bins(const GenomicInterval& interval, std::size_t bins) {
    interval.validate();
    if (bins == 0) throw Error(ErrorCode::invalid_argument, "summaries need at least one bin");
    const auto length = interval.end - interval.start;
    const auto count = static_cast<std::int64_t>(std::min<std::uint64_t>(bins, static_cast<std::uint64_t>(length)));
    std::vector<SignalBin> result;
    result.reserve(static_cast<std::size_t>(count));
    for (std::int64_t i = 0; i < count; ++i) {
        const auto start = interval.start + static_cast<std::int64_t>(Wide{length} * i / count);
        const auto end = interval.start + static_cast<std::int64_t>(Wide{length} * (i + 1) / count);
        result.push_back({{interval.contig, start, end}, {}});
    }
    return result;
}

void add_value(std::vector<SignalBin>& bins, std::int64_t start, std::int64_t end, double value) {
    for (auto i = first_bin(bins, start); i < bins.size() && bins[i].interval.start < end; ++i) {
        const auto overlap = static_cast<double>(std::min(end, bins[i].interval.end) -
                                                 std::max(start, bins[i].interval.start));
        merge(bins[i].statistics, overlap, value, value, value * overlap, value * value * overlap);
    }
}

void add_summary(std::vector<SignalBin>& bins, std::int64_t start, std::int64_t end, const SignalStatistics& summary) {
    if (end <= start) return;
    const auto span = static_cast<double>(end - start);
    for (auto i = first_bin(bins, start); i < bins.size() && bins[i].interval.start < end; ++i) {
        const auto overlap = static_cast<double>(std::min(end, bins[i].interval.end) -
                                                 std::max(start, bins[i].interval.start));
        const auto fraction = overlap / span;
        merge(bins[i].statistics, summary.covered_bases * fraction, summary.minimum, summary.maximum,
              summary.sum * fraction, summary.sum_squares * fraction);
    }
}

void add_depth(std::vector<SignalBin>& bins, const std::vector<Feature>& features) {
    if (bins.empty()) return;
    const auto low = bins.front().interval.start;
    const auto high = bins.back().interval.end;
    std::vector<std::pair<std::int64_t, int>> events;
    events.reserve(features.size() * 2);
    for (const auto& feature : features) {
        const auto start = std::max(low, feature.interval.start);
        const auto end = std::min(high, feature.interval.end);
        if (start >= end) continue;
        events.emplace_back(start, 1);
        events.emplace_back(end, -1);
    }
    std::sort(events.begin(), events.end());
    int depth = 0;
    for (std::size_t i = 0; i < events.size(); ++i) {
        depth += events[i].second;
        const auto next = i + 1 < events.size() ? events[i + 1].first : events[i].first;
        if (depth > 0 && next > events[i].first) add_value(bins, events[i].first, next, depth);
    }
}

}  // namespace detail

std::vector<SignalBin> SignalReader::summarize(const GenomicInterval& interval, std::size_t bins) const {
    auto result = detail::make_bins(interval, bins);
    if (result.empty()) return result;
    for (const auto& value : get(interval)) {
        detail::add_value(result, value.interval.start, value.interval.end, value.value);
    }
    return result;
}

std::vector<SignalBin> FeatureReader::summarize(const GenomicInterval& interval, std::size_t bins) const {
    auto result = detail::make_bins(interval, bins);
    detail::add_depth(result, get(interval));
    return result;
}

}  // namespace igv
