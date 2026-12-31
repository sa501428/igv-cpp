#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <variant>
#include <vector>

#include "igv/records.hpp"
#include "igv/resource.hpp"

namespace igv {

// Every reader opens its file once and keeps what it needs between queries:
// the open file and its index when the file is indexed, or every record in
// memory (loaded on the first query) when it is not. Readers are safe to share
// between threads; queries on one reader run one at a time.
//
// Query contigs are matched to the file's own names: an exact match first,
// then Resource::contig_aliases, then chr1/1, chrM/MT/M, and case
// differences. Returned records use the query's contig name wherever the file
// used the matched name.

class ReferenceReader {
public:
    virtual ~ReferenceReader() = default;
    [[nodiscard]] virtual const std::vector<SequenceInfo>& sequences() const noexcept = 0;
    [[nodiscard]] virtual std::string get(const GenomicInterval& interval) const = 0;
};

class FeatureReader {
public:
    virtual ~FeatureReader() = default;
    [[nodiscard]] virtual const std::vector<std::string>& header_lines() const noexcept = 0;
    [[nodiscard]] virtual std::vector<Feature> get(const GenomicInterval& interval) const = 0;
    [[nodiscard]] virtual RecordBatch<Feature> read_all(
        std::size_t max_records = std::numeric_limits<std::size_t>::max()) const = 0;

    // Feature depth over `bins` equal parts of the interval (fewer when the
    // interval is shorter than `bins` bases). bigBed files answer large
    // regions from their zoom levels; other formats count the features.
    [[nodiscard]] virtual std::vector<SignalBin> summarize(const GenomicInterval& interval, std::size_t bins) const;
    // Whole-file depth summary, when the format stores one (bigBed).
    [[nodiscard]] virtual std::optional<SignalStatistics> total_summary() const { return std::nullopt; }
};

class SignalReader {
public:
    virtual ~SignalReader() = default;
    [[nodiscard]] virtual std::vector<SignalValue> get(const GenomicInterval& interval) const = 0;
    [[nodiscard]] virtual RecordBatch<SignalValue> read_all(
        std::size_t max_records = std::numeric_limits<std::size_t>::max()) const = 0;

    // Signal statistics over `bins` equal parts of the interval (fewer when the
    // interval is shorter than `bins` bases). bigWig files answer large regions
    // from their zoom levels instead of reading every value.
    [[nodiscard]] virtual std::vector<SignalBin> summarize(const GenomicInterval& interval, std::size_t bins) const;
    // Whole-file summary, when the format stores one (bigWig).
    [[nodiscard]] virtual std::optional<SignalStatistics> total_summary() const { return std::nullopt; }
};

struct AlignmentOptions {
    // Keep only reads with all of required_flags set and none of
    // excluded_flags set, e.g. excluded_flags = 0x704 drops unmapped,
    // secondary, QC-fail, and duplicate reads.
    std::uint16_t required_flags = 0;
    std::uint16_t excluded_flags = 0;
    std::uint8_t minimum_mapping_quality = 0;
    bool include_sequence = true;
    bool include_qualities = true;
    bool include_tags = true;
    // The record as SAM text. Formatting it costs about as much as decoding
    // the rest of the read, so turn it off unless you need it.
    bool include_raw_record = true;
};

// Called once per alignment, in file order. Return false to stop early. The
// reader is locked while the visitor runs, so do not query the same reader
// from inside it.
using AlignmentVisitor = std::function<bool(const Alignment&)>;

class AlignmentReader {
public:
    virtual ~AlignmentReader() = default;
    [[nodiscard]] virtual const std::vector<SequenceInfo>& sequences() const noexcept = 0;
    [[nodiscard]] virtual const std::string& header_text() const noexcept = 0;
    [[nodiscard]] virtual bool indexed() const noexcept = 0;
    [[nodiscard]] virtual std::vector<Alignment> get(const GenomicInterval& interval) const = 0;

    // get() with filtering and leaner records.
    [[nodiscard]] virtual std::vector<Alignment> query(
        const GenomicInterval& interval, const AlignmentOptions& options) const;
    // Streams alignments without collecting them all first.
    virtual void for_each(
        const GenomicInterval& interval, const AlignmentOptions& options, const AlignmentVisitor& visitor) const;
};

class InteractionReader {
public:
    virtual ~InteractionReader() = default;
    // Returns interactions for which either anchor overlaps the query interval.
    [[nodiscard]] virtual std::vector<Interaction> get(const GenomicInterval& interval) const = 0;
    [[nodiscard]] virtual RecordBatch<Interaction> read_all(
        std::size_t max_records = std::numeric_limits<std::size_t>::max()) const = 0;
};

struct VariantOptions {
    // Per-sample genotype fields. Skipping them is much faster for files with
    // many samples.
    bool include_calls = true;
    bool include_raw_record = true;
};

class VariantReader {
public:
    virtual ~VariantReader() = default;
    [[nodiscard]] virtual const std::vector<SequenceInfo>& sequences() const noexcept = 0;
    [[nodiscard]] virtual const std::vector<std::string>& samples() const noexcept = 0;
    [[nodiscard]] virtual const std::string& header_text() const noexcept = 0;
    [[nodiscard]] virtual bool indexed() const noexcept = 0;
    [[nodiscard]] virtual std::vector<Variant> get(const GenomicInterval& interval) const = 0;

    // get() with leaner records.
    [[nodiscard]] virtual std::vector<Variant> query(
        const GenomicInterval& interval, const VariantOptions& options) const;
};

[[nodiscard]] std::unique_ptr<ReferenceReader> open_fasta(const Resource& resource);
[[nodiscard]] std::unique_ptr<ReferenceReader> open_twobit(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_bed(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_gff(const Resource& resource);
// GFF3/GTF with exon, CDS, and UTR rows folded into their transcripts, as IGV
// shows them: one Feature per transcript with its exons as blocks and its
// coding span as thick_start/thick_end. Rows that are not transcript parts,
// such as genes, are returned as they are.
[[nodiscard]] std::unique_ptr<FeatureReader> open_gff_transcripts(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_peak(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_genepred(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_psl(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_paf(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_bedmethyl(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_seg(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_mutations(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_gwas(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_junctions(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_interval_list(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_eqtl(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_repeatmasker(const Resource& resource);
[[nodiscard]] std::unique_ptr<InteractionReader> open_bedpe(const Resource& resource);
[[nodiscard]] std::unique_ptr<InteractionReader> open_interact(const Resource& resource);
[[nodiscard]] std::unique_ptr<SignalReader> open_bedgraph(const Resource& resource);
[[nodiscard]] std::unique_ptr<SignalReader> open_wig(const Resource& resource);
[[nodiscard]] std::unique_ptr<SignalReader> open_bigwig(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_bigbed(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_cytoband(const Resource& resource);
[[nodiscard]] std::unique_ptr<AlignmentReader> open_alignments(const Resource& resource);
[[nodiscard]] std::unique_ptr<VariantReader> open_variants(const Resource& resource);

using AnyReader = std::variant<
    std::unique_ptr<ReferenceReader>,
    std::unique_ptr<FeatureReader>,
    std::unique_ptr<SignalReader>,
    std::unique_ptr<InteractionReader>,
    std::unique_ptr<AlignmentReader>,
    std::unique_ptr<VariantReader>>;

[[nodiscard]] AnyReader open_reader(const Resource& resource);

}  // namespace igv
