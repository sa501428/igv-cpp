# igv-cpp

`igv-cpp` is a C++20 library for repeatedly querying common genomics files from local storage or public HTTP(S) URLs. It takes its format compatibility target from the IGV Java source in this repository, but contains no visualization or session-state code.

Records and query intervals use zero-based, half-open coordinates. Readers are reusable: opening a resource parses its header once, and the reader keeps the open file and its index for later `get()` calls. A text file with no index is read once on the first query and then answered from memory, so later queries do not reread it. Feature, signal, and interaction readers also provide a bounded `read_all(max_records)` operation for consumers that need a whole-resource view; its `RecordBatch::truncated` flag reports when the limit was reached.

## Implemented formats

| Family | Formats | Random access |
|---|---|---|
| Reference | FASTA/FAI, BGZF FASTA/FAI/GZI, UCSC 2bit | Native indexes |
| Alignment | SAM, BAM, CRAM | BAI, CSI, CRAI through HTSlib; loaded once into memory when unindexed |
| Variant | VCF, gVCF, BCF | TBI/CSI through HTSlib; loaded once into memory when unindexed |
| Annotation | BED3–BED12, UCSC cytoband, narrow/broad/gappedPeak, GFF2/GFF3/GTF, genePred/refFlat, PSL/PSLX, PAF, bigBed, bedMethyl, splice junctions, Picard interval_list, RepeatMasker, SEG, MUT/MAF, GWAS, eQTL | TBI/CSI for BGZF files, or native cirTree; loaded once into memory otherwise |
| Signal | Wiggle fixedStep/variableStep, bedGraph, bigWig | TBI/CSI for BGZF bedGraph, or native cirTree; loaded once into memory otherwise |
| Interaction | BEDPE, UCSC interact | Loaded once into memory; queries match either anchor |

bigBed autoSQL custom fields are retained in `Feature::attributes`. SAM optional fields and VCF INFO/FORMAT/sample fields are retained in typed record collections as well as a lossless textual record representation.

Notes on the formats added beyond IGV's core set:

- **SEG** uses the last column as the value and subtracts 1 from the start, as igv.js does (IGV Java keeps the start as written). Rows with `NA` values are skipped.
- **GWAS** (`.gwas`, PLINK `.assoc`/`.qassoc`/`.logistic`/`.linear`) sets `Feature::score` to −log10(p). Columns are found by header name, with IGV's defaults.
- **eQTL** sets `Feature::score` to the raw p-value, and stores `snp`, `geneId`, `geneName`, and `pValue` as attributes.
- **MUT/MAF**: a `.maf` file is read as a mutation annotation file only when its header looks like one; multiple alignment `.maf` files are reported as unknown.
- **RepeatMasker** accepts both the UCSC `rmsk` table layout and the older layout without the bin column.
- A trailing `.txt` is ignored when detecting the format, so `sample.seg.txt` is read as SEG.

## Contig names

Every reader matches a query's contig to the file's own name even when the two use different styles: `chr1` finds `1` and the reverse, `chrM`, `MT`, and `M` match one another, and case is ignored. An exact match always wins, and records come back with the contig name the query used. For names these rules do not cover, list query-name to file-name pairs in `Resource::contig_aliases`:

```cpp
igv::Resource resource{.uri = "sample.bam"};
resource.contig_aliases = {{"chr23", "X"}};
```

## Remote files and HTTP headers

`Resource::http_headers` is sent with every HTTP(S) request, for example a bearer token or a requester-pays header. Headers work for every format except FASTA, which throws `igv::unsupported_format` when headers are set: use a 2bit reference or a signed URL instead. When headers are set and a tabix, BAM, or BCF index has to be fetched, it is downloaded once to a temporary file that the reader deletes when it is destroyed.

## Alignment and variant options

`AlignmentReader::query(interval, options)` filters by SAM flags and mapping quality, and can leave out the sequence, base qualities, tags, or the SAM text in `raw_record`. Building `raw_record` is the most expensive step, so turn it off when you do not need it. `for_each` passes each alignment to a callback instead of building a vector, and stops early when the callback returns `false`:

```cpp
igv::AlignmentOptions options;
options.excluded_flags = 0x4 | 0x100 | 0x200 | 0x400; // unmapped, secondary, QC fail, duplicate
options.minimum_mapping_quality = 20;
options.include_raw_record = false;

reader->for_each({"chr7", 55'000'000, 55'010'000}, options, [&](const igv::Alignment& read) {
    depth += 1;
    return true; // return false to stop
});
```

Tags are decoded straight from the binary record, and BCF records are converted directly rather than through VCF text. `VariantReader::query(interval, options)` can likewise leave out per-sample calls and `raw_record`.

`get()` keeps its existing behaviour and returns everything. On a 400,000-read BAM, one 10 Mb `get()` takes about 410 ms, `query` without `raw_record` 250 ms, and `for_each` with only the sequence 115 ms (Apple M-series, Release build).

## Signal summaries

`SignalReader::summarize(interval, bins)` and `FeatureReader::summarize(interval, bins)` split an interval into up to `bins` equal bins and return, for each bin, the covered bases, minimum, maximum, sum, and sum of squares (`SignalStatistics::mean()` gives the mean). bigWig and bigBed files answer from their stored zoom levels when a bin is wide enough, choosing the level the way UCSC's `bigWigSummary` does, so a whole-chromosome overview reads only a few kilobytes. Other formats compute the same values from their records; for features, the value is the feature depth. `total_summary()` returns the summary stored in a bigWig or bigBed header, and `std::nullopt` for other formats.

```cpp
for (const auto& bin : reader->summarize({"chr1", 0, 248'956'422}, 1000)) {
    if (!bin.statistics.empty()) plot(bin.interval, bin.statistics.mean());
}
```

## GFF transcripts

`open_gff` returns one feature per GFF row. `open_gff_transcripts` combines rows the way IGV does: exon, CDS, and UTR rows are joined to their parent transcript (by `Parent`, or by `transcript_id` in GTF), rows sharing an `ID` are merged, and each transcript gets its exons as blocks and its CDS as the thick region. Parts whose parent is missing get a synthesized transcript. GFF3 attribute values are percent-decoded, so `Note=alpha%3Bbeta` reads as `alpha;beta`.

Built-in primary chromosome dictionaries are provided for `hg19`, `hg38`, `mm9`, and `mm10`. Any assembly can be supplied with a standard `chrom.sizes` resource, and reference bases remain external FASTA or 2bit resources rather than being copied into the repository.

## Example

```cpp
#include <igv/igv.hpp>

auto reader = igv::open_bigwig({
    .uri = "https://example.org/sample.bigWig",
});

auto first = reader->get({"chr1", 1'000'000, 1'010'000});
auto second = reader->get({"chr7", 55'000'000, 55'100'000});
auto overview = reader->read_all(1'000'000);
```

For CRAM, set `Resource::reference_uri`. For nonstandard index locations, set `Resource::index_uri`. HTTP servers must support byte-range requests for indexed binary access.

## Build

The current Unix build requires CMake 3.24+, a C++20 compiler, HTSlib 1.17+, zlib, and pkg-config.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
cmake --install build --prefix /desired/prefix
```

Set `IGVCPP_BUILD_BENCHMARKS=ON` to build `igv_cpp_query_benchmark`, which measures repeated locus queries against one open reader.

The detailed [testing guide](TESTING.md) covers unit and sanitizer runs, C++ versus IGV Java differential checks, checksum-pinned ENCODE datasets, direct HTTP queries, and comparable repeated-query speed tests.

Consumers can use `find_package(igv-cpp CONFIG REQUIRED)` and link `igv::igv`.

To build against a tagged release without installing it first, fetch its source archive. An installed igv-cpp of a compatible version is used instead when CMake finds one:

```cmake
include(FetchContent)
set(IGVCPP_BUILD_TESTS OFF)
FetchContent_Declare(igv-cpp
    URL https://github.com/sa501428/igv-cpp/releases/download/v0.1.0/igv-cpp-0.1.0.tar.gz
    URL_HASH SHA256=<from igv-cpp-0.1.0.tar.gz.sha256>
    FIND_PACKAGE_ARGS 0.1 CONFIG)
FetchContent_MakeAvailable(igv-cpp)
target_link_libraries(my_app PRIVATE igv::igv)
```

Pass `-DFETCHCONTENT_SOURCE_DIR_IGV-CPP=/path/to/igv-cpp` to build against a local checkout instead.

## Continuous integration and releases

[CI](.github/workflows/ci.yml) builds and tests every push to `main` and every pull request on Linux and macOS, runs the tests again under AddressSanitizer and UndefinedBehaviorSanitizer, and checks that an installed copy works through `find_package` ([tests/package_consumer](tests/package_consumer)). It fetches the few IGV Java test files the bigWig, bigBed, and 2bit tests read from a pinned commit of [igvteam/igv](https://github.com/igvteam/igv).

To release, set `project(igv_cpp VERSION x.y.z)` in `CMakeLists.txt`, merge it, then push a matching tag:

```sh
git tag v0.1.0
git push origin v0.1.0
```

The [release workflow](.github/workflows/release.yml) checks the tag against that version, runs CI, and publishes a GitHub release with `igv-cpp-x.y.z.tar.gz` and its SHA-256. The installed package accepts requests for any version with the same major number, so raise the major version for incompatible API changes. Tags with a suffix such as `v0.2.0-rc1` become prereleases.

## Scope

IGV sessions, preferences, rendering, cloud-provider authentication (beyond the HTTP headers above), and IGV-specific legacy formats are intentionally excluded. The remaining commonly used annotation and interaction formats are tracked in [formats.yaml](formats.yaml).
