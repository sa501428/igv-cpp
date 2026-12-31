// Feature formats added to match IGV Java's data support: bedMethyl, SEG,
// MUT/MAF mutations, GWAS, splice junctions, Picard interval_list, eQTL,
// and RepeatMasker. Column layouts follow IGV's codecs (see formats.yaml),
// with their known bugs left out.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "feature_readers.hpp"

namespace igv {
namespace {

std::vector<std::string_view> split_whitespace(std::string_view value) {
    std::vector<std::string_view> fields;
    std::size_t begin = 0;
    while (begin < value.size()) {
        while (begin < value.size() && std::isspace(static_cast<unsigned char>(value[begin])) != 0) ++begin;
        if (begin == value.size()) break;
        auto end = begin;
        while (end < value.size() && std::isspace(static_cast<unsigned char>(value[end])) == 0) ++end;
        fields.push_back(value.substr(begin, end - begin));
        begin = end;
    }
    return fields;
}

std::string_view trimmed(std::string_view value) {
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.front())) != 0) value.remove_prefix(1);
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.back())) != 0) value.remove_suffix(1);
    return value;
}

bool skippable(std::string_view line) {
    return trimmed(line).empty() || line.front() == '#' || line.starts_with("track") || line.starts_with("browser");
}

std::int64_t integer(std::string_view value, std::string_view field) {
    return detail::parse_integer<std::int64_t>(trimmed(value), field);
}

// SEG coordinates are sometimes written as 1.5e+06.
std::int64_t loose_integer(std::string_view value, std::string_view field) {
    const auto parsed = detail::parse_double(trimmed(value), field);
    if (!std::isfinite(parsed)) throw Error(ErrorCode::malformed_data, "invalid " + std::string(field));
    return static_cast<std::int64_t>(parsed);
}

bool missing(std::string_view value) {
    const auto lowered = detail::lower(std::string(trimmed(value)));
    return lowered.empty() || lowered == "na" || lowered == "nan" || lowered == ".";
}

Feature located(std::string_view contig, std::int64_t start, std::int64_t end, std::string type, std::string_view line) {
    Feature feature;
    feature.interval = {std::string(contig), start, end};
    feature.interval.validate();
    feature.type = std::move(type);
    feature.raw_record = std::string(line);
    return feature;
}

// The first line that is not blank and does not start with '#'.
std::optional<std::string> first_data_line(const Resource& resource, std::vector<std::string>* comments = nullptr) {
    auto file = detail::open_hts(resource);
    detail::KString line;
    while (detail::next_text_line(file.get(), line)) {
        const auto value = line.view();
        if (trimmed(value).empty()) continue;
        if (value.front() == '#') {
            if (comments != nullptr) comments->emplace_back(value);
            continue;
        }
        return std::string(value);
    }
    return std::nullopt;
}

std::map<std::string, std::size_t, std::less<>> column_index(const std::vector<std::string>& header) {
    std::map<std::string, std::size_t, std::less<>> index;
    for (std::size_t i = 0; i < header.size(); ++i) index[detail::lower(header[i])] = i;
    return index;
}

std::optional<std::size_t> find_column(const std::map<std::string, std::size_t, std::less<>>& index,
                                       std::initializer_list<std::string_view> names) {
    for (const auto name : names) {
        if (const auto found = index.find(name); found != index.end()) return found->second;
    }
    return std::nullopt;
}

std::vector<std::string> strings(const std::vector<std::string_view>& views) {
    std::vector<std::string> result;
    result.reserve(views.size());
    for (const auto view : views) result.emplace_back(trimmed(view));
    return result;
}

// ---- bedMethyl (modkit pileup) ----

std::optional<Feature> parse_bedmethyl(std::string_view line) {
    if (skippable(line)) return std::nullopt;
    // modkit separates the trailing count columns with spaces, so any
    // whitespace separates columns here.
    const auto fields = split_whitespace(line);
    if (fields.size() < 3) throw Error(ErrorCode::malformed_data, "bedMethyl record requires at least three columns");
    auto feature = located(fields[0], integer(fields[1], "chromStart"), integer(fields[2], "chromEnd"), "bedMethyl", line);
    if (fields.size() > 3 && fields[3] != ".") feature.name = std::string(fields[3]);
    if (fields.size() > 4) feature.score = detail::optional_score(fields[4]);
    if (fields.size() > 5) feature.strand = parse_strand(fields[5]);
    if (fields.size() > 6) feature.thick_start = integer(fields[6], "thickStart");
    if (fields.size() > 7) feature.thick_end = integer(fields[7], "thickEnd");
    if (fields.size() > 8) feature.color = std::string(fields[8]);
    static constexpr std::string_view names[] = {
        "Coverage", "% Showing Methylation", "N-mod", "N-canonical", "N-other mod",
        "N-delete", "N-fail", "N-diff", "N-nocall"};
    for (std::size_t i = 9; i < fields.size(); ++i) {
        const auto key = i - 9 < std::size(names) ? std::string(names[i - 9]) : "column" + std::to_string(i + 1);
        feature.attributes.emplace(key, fields[i]);
    }
    return feature;
}

// ---- Splice junctions (TopHat junctions.bed) ----

std::optional<Feature> parse_junction(std::string_view line) {
    auto feature = detail::parse_bed_record(line);
    if (!feature) return feature;
    feature->type = "junction";
    const auto fields = detail::split_columns(line);
    // Columns 13 and 14 hold per-position flanking depths, not peak values.
    for (const auto* key : {"signalValue", "pValue", "qValue", "peak", "extra"}) feature->attributes.erase(key);
    if (fields.size() > 12) feature->attributes["start_flanking_depth"] = std::string(fields[12]);
    if (fields.size() > 13) feature->attributes["end_flanking_depth"] = std::string(fields[13]);
    if (feature->score) {
        feature->attributes["depth"] = std::to_string(static_cast<std::int64_t>(*feature->score));
    }
    if (feature->blocks.size() >= 2) {
        // The intron: from the end of the first block to the start of the last.
        feature->attributes["junction_start"] = std::to_string(feature->blocks.front().end);
        feature->attributes["junction_end"] = std::to_string(feature->blocks.back().start);
    }
    return feature;
}

// ---- Picard interval_list ----

std::optional<Feature> parse_interval_list(std::string_view line) {
    if (trimmed(line).empty() || line.front() == '@' || line.front() == '#') return std::nullopt;
    const auto fields = split_whitespace(line);
    if (fields.size() < 3) throw Error(ErrorCode::malformed_data, "interval_list record requires three columns");
    // One-based, closed coordinates.
    auto feature = located(fields[0], integer(fields[1], "start") - 1, integer(fields[2], "end"), "interval", line);
    if (fields.size() > 3) {
        const auto strand = detail::lower(std::string(fields[3]));
        if (strand == "+" || strand == "positive") feature.strand = Strand::forward;
        else if (strand == "-" || strand == "negative") feature.strand = Strand::reverse;
    }
    if (fields.size() > 4) feature.name = std::string(fields[4]);
    return feature;
}

// ---- RepeatMasker (UCSC rmsk table) ----

std::optional<Feature> parse_repeatmasker(std::string_view line) {
    if (skippable(line)) return std::nullopt;
    const auto fields = line.find('\t') != std::string_view::npos ? detail::split(line, '\t') : split_whitespace(line);
    if (fields.size() < 2) return std::nullopt;
    if (fields.size() >= 15) {
        // bin swScore milliDiv milliDel milliIns genoName genoStart genoEnd
        // genoLeft strand repName repClass repFamily repStart repEnd ...
        auto feature = located(fields[5], integer(fields[6], "genoStart"), integer(fields[7], "genoEnd"), "repeat", line);
        feature.strand = parse_strand(fields[9]);
        feature.name = std::string(fields[10]);
        feature.attributes.emplace("Smith Waterman score", fields[1]);
        feature.attributes.emplace("base mismatches per thousand", fields[2]);
        feature.attributes.emplace("bases deleted per thousand", fields[3]);
        feature.attributes.emplace("bases inserted per thousand", fields[4]);
        feature.attributes.emplace("repeat class", fields[11]);
        feature.attributes.emplace("repeat family", fields[12]);
        feature.attributes.emplace("repeat start", fields[13]);
        feature.attributes.emplace("repeat end", fields[14]);
        return feature;
    }
    const auto start = integer(fields[1], "start");
    const auto end = fields.size() > 2 ? integer(fields[2], "end") : start + 1;
    auto feature = located(fields[0], start, end, "repeat", line);
    if (fields.size() > 3) feature.strand = parse_strand(fields[3]);
    if (fields.size() > 4) {
        auto name = std::string(fields[4]);
        std::erase(name, '"');
        feature.name = std::move(name);
    }
    return feature;
}

// ---- Readers whose columns come from a header line ----

// SEG: sample, chromosome, start, end, ..., value (the last column). Start
// and end are one-based and closed, as CBS and GDC write them.
std::unique_ptr<FeatureReader> make_seg_reader(const Resource& resource) {
    std::vector<std::string> comments;
    const auto header_line = first_data_line(resource, &comments);
    if (!header_line) throw Error(ErrorCode::malformed_data, "SEG file has no column header: " + resource.uri);
    const auto header = strings(detail::split(*header_line, '\t'));
    if (header.size() < 5) throw Error(ErrorCode::malformed_data, "SEG header needs at least five columns");
    const auto value_column = header.size() - 1;
    auto parse = [header, value_column, header_line = *header_line](std::string_view line) -> std::optional<Feature> {
        if (trimmed(line).empty() || line.front() == '#' || line == header_line) return std::nullopt;
        const auto fields = detail::split(line, '\t');
        if (fields.size() <= value_column || fields.size() < 5) return std::nullopt;
        if (missing(fields[value_column])) return std::nullopt;
        auto feature = located(trimmed(fields[1]), loose_integer(fields[2], "start") - 1,
                               loose_integer(fields[3], "end"), "seg", line);
        feature.name = std::string(trimmed(fields[0]));
        feature.score = detail::parse_double(trimmed(fields[value_column]), "segment value");
        feature.attributes.emplace("sample", feature.name);
        for (std::size_t i = 4; i < value_column; ++i) feature.attributes.emplace(header[i], trimmed(fields[i]));
        return feature;
    };
    comments.push_back(*header_line);
    return std::make_unique<detail::TextFeatureReader>(resource, std::move(parse), std::move(comments));
}

// MAF (header lookup) or MUT (chr, start, end, sample, type). MAF positions
// are one-based and closed; MUT positions are zero-based and half-open unless
// the file says "#coords=1" or a record has start == end.
std::unique_ptr<FeatureReader> make_mutation_reader(const Resource& resource) {
    std::vector<std::string> comments;
    const auto header_line = first_data_line(resource, &comments);
    if (!header_line) throw Error(ErrorCode::malformed_data, "mutation file has no column header: " + resource.uri);
    bool one_based = false;
    for (const auto& comment : comments) {
        if (comment.starts_with("#coords=")) one_based = trimmed(std::string_view(comment).substr(8)) == "1";
    }
    const auto header = strings(detail::split(*header_line, '\t'));
    if (header.size() < 5) throw Error(ErrorCode::malformed_data, "mutation header needs at least five columns");
    const auto index = column_index(header);
    const bool maf_lite = index.contains("build") && index.contains("chr") && index.contains("start") &&
                          index.contains("end") && index.contains("ref_allele") && index.contains("alt_allele");
    const bool maf = detail::lower(header[0]) == "hugo_symbol" || maf_lite;

    std::size_t chr = 0, start = 1, end = 2;
    std::optional<std::size_t> sample = 3, type = 4;
    if (maf) {
        chr = find_column(index, {"chromosome", "chr"}).value_or(0);
        start = find_column(index, {"start_position", "start"}).value_or(0);
        end = find_column(index, {"end_position", "end"}).value_or(0);
        sample = find_column(index, {"tumor_sample_barcode", "tumor_barcode"});
        type = find_column(index, {"variant_classification"});
    }
    const auto needed = std::max({chr, start, end});
    auto parse = [=, header_line = *header_line](std::string_view line) -> std::optional<Feature> {
        if (trimmed(line).empty() || line.front() == '#' || line == header_line) return std::nullopt;
        if (detail::lower(std::string(line.substr(0, 11))) == "hugo_symbol") return std::nullopt;
        const auto fields = detail::split(line, '\t');
        if (fields.size() <= needed) throw Error(ErrorCode::malformed_data, "mutation record has too few columns");
        auto first = integer(fields[start], "start");
        const auto last = integer(fields[end], "end");
        if (maf || one_based || first == last) first -= 1;
        auto feature = located(trimmed(fields[chr]), first, last, "Unknown", line);
        feature.name = sample && *sample < fields.size() && !trimmed(fields[*sample]).empty()
                           ? std::string(trimmed(fields[*sample])) : "Unknown";
        if (type && *type < fields.size() && !trimmed(fields[*type]).empty()) {
            feature.type = std::string(trimmed(fields[*type]));
        }
        for (std::size_t i = 0; i < std::min(header.size(), fields.size()); ++i) {
            const auto value = trimmed(fields[i]);
            if (!value.empty()) feature.attributes.emplace(header[i], value);
        }
        return feature;
    };
    comments.push_back(*header_line);
    return std::make_unique<detail::TextFeatureReader>(resource, std::move(parse), std::move(comments));
}

// -log10(p), keeping precision for p-values too small for a double, such
// as 1e-400.
std::optional<double> minus_log10(std::string_view text) {
    text = trimmed(text);
    if (missing(text)) return std::nullopt;
    double p = 0;
    try {
        p = detail::parse_double(text, "p-value");
    } catch (const Error&) {
        // strtod reports underflow as an error; fall through to the exponent.
        p = 0;
    }
    if (p > 0) return -std::log10(p);
    const auto exponent = text.find_first_of("eE");
    if (exponent == std::string_view::npos) return std::nullopt;
    try {
        const auto mantissa = detail::parse_double(text.substr(0, exponent), "p-value mantissa");
        const auto power = detail::parse_integer<std::int64_t>(text.substr(exponent + 1).starts_with('+')
                                                                   ? text.substr(exponent + 2)
                                                                   : text.substr(exponent + 1),
                                                               "p-value exponent");
        if (mantissa <= 0) return std::nullopt;
        return -(std::log10(mantissa) + static_cast<double>(power));
    } catch (const Error&) {
        return std::nullopt;
    }
}

// GWAS (PLINK and similar): columns found by header name. Score is
// -log10(p); the raw p-value stays in the attributes.
std::unique_ptr<FeatureReader> make_gwas_reader(const Resource& resource) {
    const auto header_line = first_data_line(resource);
    if (!header_line) throw Error(ErrorCode::malformed_data, "GWAS file has no column header: " + resource.uri);
    auto header_text = std::string_view(*header_line);
    while (header_text.starts_with('#')) header_text.remove_prefix(1);
    const bool tabs = header_text.find('\t') != std::string_view::npos;
    const auto header = strings(tabs ? detail::split(trimmed(header_text), '\t') : split_whitespace(header_text));
    if (header.size() < 4) throw Error(ErrorCode::malformed_data, "GWAS header needs at least four columns");
    const auto index = column_index(header);
    const auto chr = find_column(index, {"chr", "chromosome", "chr_id", "chrom"}).value_or(1);
    const auto position = find_column(index, {"bp", "pos", "position", "chr_pos"}).value_or(2);
    const auto p = find_column(index, {"p", "pval", "p-value", "pvalue", "p.value", "p_value"}).value_or(3);
    const auto snp = find_column(index, {"snp", "snps", "rs", "rsid", "rsnum", "id", "marker", "markername"});
    const auto needed = std::max({chr, position, p});
    auto parse = [=, header_line = *header_line](std::string_view line) -> std::optional<Feature> {
        if (trimmed(line).empty() || line.front() == '#' || line == header_line) return std::nullopt;
        const auto fields = tabs ? detail::split(trimmed(line), '\t') : split_whitespace(line);
        if (fields.size() <= needed) throw Error(ErrorCode::malformed_data, "GWAS record has too few columns");
        std::int64_t base = 0;
        try {
            base = integer(fields[position], "position");
        } catch (const Error&) {
            return std::nullopt;
        }
        const auto score = minus_log10(fields[p]);
        if (!score || base <= 0) return std::nullopt;
        auto feature = located(trimmed(fields[chr]), base - 1, base, "gwas", line);
        feature.score = *score;
        if (snp && *snp < fields.size()) feature.name = std::string(trimmed(fields[*snp]));
        for (std::size_t i = 0; i < std::min(header.size(), fields.size()); ++i) {
            feature.attributes.emplace(header[i], trimmed(fields[i]));
        }
        return feature;
    };
    return std::make_unique<detail::TextFeatureReader>(resource, std::move(parse), std::vector<std::string>{*header_line});
}

// eQTL (GTEx): SNP, chromosome, one-based position, gene id, gene name, ...
// The p-value column is found by name when there is a "SNP" header line,
// and is column 9 (GTEx's 12-column layout) otherwise. Score is the raw
// p-value, as in IGV.
std::unique_ptr<FeatureReader> make_eqtl_reader(const Resource& resource) {
    const auto first = first_data_line(resource);
    std::vector<std::string> header;
    std::optional<std::string> header_line;
    if (first && first->starts_with("SNP\t")) {
        header_line = *first;
        header = strings(detail::split(*first, '\t'));
    }
    std::size_t p = 8;
    if (!header.empty()) {
        p = find_column(column_index(header), {"p_val", "pvalue", "p_value", "pval", "p-value", "p"}).value_or(8);
    }
    auto parse = [=](std::string_view line) -> std::optional<Feature> {
        if (trimmed(line).empty() || line.front() == '#' || (header_line && line == *header_line)) return std::nullopt;
        const auto fields = detail::split(line, '\t');
        if (fields.size() < 5) throw Error(ErrorCode::malformed_data, "eQTL record requires at least five columns");
        const auto base = integer(fields[2], "position");
        auto feature = located(trimmed(fields[1]), base - 1, base, "eQTL", line);
        feature.name = std::string(trimmed(fields[0]));
        feature.attributes.emplace("snp", feature.name);
        feature.attributes.emplace("geneId", trimmed(fields[3]));
        feature.attributes.emplace("geneName", trimmed(fields[4]));
        if (p < fields.size() && !missing(fields[p])) {
            feature.score = detail::parse_double(trimmed(fields[p]), "p-value");
            feature.attributes.emplace("pValue", trimmed(fields[p]));
        }
        for (std::size_t i = 0; i < std::min(header.size(), fields.size()); ++i) {
            feature.attributes.emplace(header[i], trimmed(fields[i]));
        }
        return feature;
    };
    std::vector<std::string> headers;
    if (header_line) headers.push_back(*header_line);
    return std::make_unique<detail::TextFeatureReader>(resource, std::move(parse), std::move(headers));
}

}  // namespace

std::unique_ptr<FeatureReader> open_bedmethyl(const Resource& resource) {
    return std::make_unique<detail::TextFeatureReader>(resource, &parse_bedmethyl);
}

std::unique_ptr<FeatureReader> open_junctions(const Resource& resource) {
    return std::make_unique<detail::TextFeatureReader>(resource, &parse_junction);
}

std::unique_ptr<FeatureReader> open_interval_list(const Resource& resource) {
    return std::make_unique<detail::TextFeatureReader>(resource, &parse_interval_list);
}

std::unique_ptr<FeatureReader> open_repeatmasker(const Resource& resource) {
    return std::make_unique<detail::TextFeatureReader>(resource, &parse_repeatmasker);
}

std::unique_ptr<FeatureReader> open_seg(const Resource& resource) { return make_seg_reader(resource); }
std::unique_ptr<FeatureReader> open_mutations(const Resource& resource) { return make_mutation_reader(resource); }
std::unique_ptr<FeatureReader> open_gwas(const Resource& resource) { return make_gwas_reader(resource); }
std::unique_ptr<FeatureReader> open_eqtl(const Resource& resource) { return make_eqtl_reader(resource); }

}  // namespace igv
