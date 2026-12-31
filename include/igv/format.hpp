#pragma once

#include <string_view>

#include "igv/resource.hpp"

namespace igv {

enum class Format {
    unknown,
    fasta,
    two_bit,
    sam,
    bam,
    cram,
    vcf,
    bcf,
    bed,
    bedgraph,
    wig,
    bigwig,
    bigbed,
    cytoband,
    gff,
    gtf,
    bedpe,
    interact,
    genepred,
    psl,
    paf,
    narrowpeak,
    broadpeak,
    bedmethyl,
    seg,
    mutation,
    gwas,
    junctions,
    interval_list,
    eqtl,
    repeatmasker,
};

[[nodiscard]] Format detect_format(const Resource& resource);
[[nodiscard]] std::string_view format_name(Format format) noexcept;

}  // namespace igv
