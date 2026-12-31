#include "igv/format.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <cstring>
#include <string>

#include <htslib/hfile.h>

#include "internal.hpp"

namespace igv {
namespace {

std::string normalized_name(const Resource& resource) {
    std::string name = resource.format.value_or(resource.uri);
    if (const auto query = name.find('?'); query != std::string::npos) name.resize(query);
    name = detail::lower(std::move(name));
    for (const std::string_view suffix : {".gz", ".bgz", ".bgzf"}) {
        if (name.ends_with(suffix)) {
            name.resize(name.size() - suffix.size());
            break;
        }
    }
    // As IGV does, look through a trailing .txt (sample.seg.txt, cytoBand.txt).
    if (name.ends_with(".txt") && name.size() > 4) name.resize(name.size() - 4);
    return name;
}

bool is(std::string_view name, std::string_view extension) {
    return name == extension || name.ends_with(std::string(".") + std::string(extension));
}

Format from_name(std::string_view name) {
    if (is(name, "fa") || is(name, "fasta") || is(name, "fna") || is(name, "fai")) return Format::fasta;
    if (is(name, "2bit")) return Format::two_bit;
    if (is(name, "sam")) return Format::sam;
    if (is(name, "bam")) return Format::bam;
    if (is(name, "cram")) return Format::cram;
    if (is(name, "vcf") || is(name, "gvcf")) return Format::vcf;
    if (is(name, "bcf")) return Format::bcf;
    if (is(name, "bedgraph") || is(name, "bdg")) return Format::bedgraph;
    if (is(name, "wig") || is(name, "wiggle")) return Format::wig;
    if (is(name, "bw") || is(name, "bigwig")) return Format::bigwig;
    if (is(name, "bb") || is(name, "bigbed")) return Format::bigbed;
    if (is(name, "cytoband") || is(name, "cytobandideogram")) return Format::cytoband;
    if (is(name, "gff") || is(name, "gff2") || is(name, "gff3") || is(name, "gvf")) return Format::gff;
    if (is(name, "gtf")) return Format::gtf;
    if (is(name, "bedpe")) return Format::bedpe;
    if (is(name, "interact")) return Format::interact;
    if (is(name, "genepred") || is(name, "genepredext") || is(name, "refflat")) return Format::genepred;
    if (is(name, "psl") || is(name, "pslx")) return Format::psl;
    if (is(name, "paf")) return Format::paf;
    if (is(name, "bedmethyl")) return Format::bedmethyl;
    if (is(name, "seg") || is(name, "cbs")) return Format::seg;
    if (is(name, "mut") || is(name, "maf.annotated")) return Format::mutation;
    if (is(name, "gwas") || is(name, "logistic") || is(name, "linear") || is(name, "assoc") || is(name, "qassoc")) {
        return Format::gwas;
    }
    if (is(name, "junctions") || name.ends_with("junctions.bed")) return Format::junctions;
    if (is(name, "interval_list")) return Format::interval_list;
    if (is(name, "eqtl")) return Format::eqtl;
    if (is(name, "rmask") || is(name, "repmask")) return Format::repeatmasker;
    if (is(name, "narrowpeak")) return Format::narrowpeak;
    if (is(name, "broadpeak") || is(name, "gappedpeak")) return Format::broadpeak;
    if (is(name, "bed")) return Format::bed;
    return Format::unknown;
}

std::uint32_t read_u32(const std::array<unsigned char, 4>& bytes) {
    std::uint32_t value{};
    std::memcpy(&value, bytes.data(), sizeof(value));
    return value;
}

bool integer(std::string_view value) {
    std::int64_t parsed{};
    const auto result = std::from_chars(value.data(), value.data() + value.size(), parsed);
    return result.ec == std::errc{} && result.ptr == value.data() + value.size();
}

bool number(std::string_view value) {
    try {
        (void)detail::parse_double(value, "value");
        return true;
    } catch (const Error&) {
        return false;
    }
}

Format infer_text_format(const Resource& resource) {
    auto file = detail::open_hts(resource);
    detail::KString line;
    while (detail::next_text_line(file.get(), line)) {
        auto value = line.view();
        if (value.empty() || value.front() == '#' || value.starts_with("browser")) continue;
        const auto lowered = detail::lower(std::string(value));
        if (value.starts_with("track")) {
            if (lowered.find("bedgraph") != std::string::npos) return Format::bedgraph;
            if (lowered.find("wiggle") != std::string::npos || lowered.find("type=wig") != std::string::npos) {
                return Format::wig;
            }
            continue;
        }
        if (value.starts_with("fixedStep") || value.starts_with("variableStep")) return Format::wig;
        const auto fields = detail::split_columns(value);
        if (fields.size() >= 6 && integer(fields[1]) && integer(fields[2]) &&
            integer(fields[4]) && integer(fields[5])) {
            return Format::bedpe;
        }
        if (fields.size() >= 4 && integer(fields[1]) && integer(fields[2]) && number(fields[3])) {
            return Format::bedgraph;
        }
        if (fields.size() >= 3 && integer(fields[1]) && integer(fields[2])) return Format::bed;
        return Format::unknown;
    }
    return Format::unknown;
}

// ".maf" is both the mutation annotation format and the multiple alignment
// format; only the first is a genomics track IGV reads by position.
Format infer_maf(const Resource& resource) {
    auto file = detail::open_hts(resource);
    detail::KString line;
    while (detail::next_text_line(file.get(), line)) {
        const auto value = line.view();
        if (value.empty() || value.front() == '#') continue;
        const auto fields = detail::split(value, '\t');
        if (!fields.empty() && detail::lower(std::string(fields[0])) == "hugo_symbol") return Format::mutation;
        const auto has = [&](std::string_view name) {
            return std::find(fields.begin(), fields.end(), name) != fields.end();
        };
        if (has("build") && has("chr") && has("start") && has("end") && has("ref_allele") && has("alt_allele")) {
            return Format::mutation;
        }
        return Format::unknown;
    }
    return Format::unknown;
}

}  // namespace

Format detect_format(const Resource& resource) {
    const auto name = normalized_name(resource);
    const auto named = from_name(name);
    if (named != Format::unknown) return named;
    if (is(name, "maf")) return resource.format ? Format::mutation : infer_maf(resource);
    if (resource.format) return named;

    auto file = detail::open_hfile(resource);
    std::array<unsigned char, 4> magic{};
    if (hread(file.get(), magic.data(), magic.size()) != static_cast<ssize_t>(magic.size())) {
        return Format::unknown;
    }
    if (std::memcmp(magic.data(), "CRAM", 4) == 0) return Format::cram;
    if (std::memcmp(magic.data(), "BCF", 3) == 0) return Format::bcf;
    const auto value = read_u32(magic);
    if (value == 0x888FFC26U || value == 0x26FC8F88U) return Format::bigwig;
    if (value == 0x8789F2EBU || value == 0xEBF28987U) return Format::bigbed;
    if (value == 0x1A412743U || value == 0x4327411AU) return Format::two_bit;
    return infer_text_format(resource);
}

std::string_view format_name(Format format) noexcept {
    switch (format) {
        case Format::fasta: return "FASTA";
        case Format::two_bit: return "2bit";
        case Format::sam: return "SAM";
        case Format::bam: return "BAM";
        case Format::cram: return "CRAM";
        case Format::vcf: return "VCF/gVCF";
        case Format::bcf: return "BCF";
        case Format::bed: return "BED";
        case Format::bedgraph: return "bedGraph";
        case Format::wig: return "Wiggle";
        case Format::bigwig: return "bigWig";
        case Format::bigbed: return "bigBed";
        case Format::cytoband: return "UCSC cytoband";
        case Format::gff: return "GFF/GVF";
        case Format::gtf: return "GTF";
        case Format::bedpe: return "BEDPE";
        case Format::interact: return "UCSC interact";
        case Format::genepred: return "genePred/refFlat";
        case Format::psl: return "PSL/PSLX";
        case Format::paf: return "PAF";
        case Format::narrowpeak: return "narrowPeak";
        case Format::broadpeak: return "broadPeak/gappedPeak";
        case Format::bedmethyl: return "bedMethyl";
        case Format::seg: return "SEG";
        case Format::mutation: return "MUT/MAF";
        case Format::gwas: return "GWAS";
        case Format::junctions: return "splice junctions";
        case Format::interval_list: return "Picard interval_list";
        case Format::eqtl: return "eQTL";
        case Format::repeatmasker: return "RepeatMasker";
        case Format::unknown: return "unknown";
    }
    return "unknown";
}

}  // namespace igv
