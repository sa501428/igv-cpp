# Testing and performance suite

The test strategy has four layers. Only the first two run with ordinary `ctest`; the network and Java-oracle layers are deliberately opt-in.

1. **Unit and generated-fixture tests** cover format detection, coordinate semantics, repeated queries, parsing, local indexes, and error handling.
2. **Local HTTP range tests** serve IGV fixtures from localhost and verify remote random access without relying on an external service.
3. **Differential conformance tests** run identical zero-based, half-open queries through `igv-cpp` and this repository's IGV Java source tree. Both sides emit normalized NDJSON; the runner sorts records, compares common semantic fields, and applies a configurable floating-point tolerance. A mismatch retains both outputs and a structured diff.
4. **Performance tests** measure reader construction, first query latency, and repeated warm-query mean/p50/p95 inside each C++ or Java process. The timed operation includes decoding plus the same normalized semantic projection used for comparison. It excludes process startup and, importantly, excludes Gradle/JVM startup from the reported query timings.

## Prerequisites

- CMake 3.24+, a C++20 compiler, HTSlib, zlib
- Python 3.9+
- `samtools`, `bgzip`, and `tabix` for generated/indexed alignment and variant fixtures
- Java 21 for the IGV oracle (the included Gradle wrapper handles the build)
- Network access only for the real-data profiles and the first Gradle dependency resolution

The Java oracle is compiled from `tests/conformance/java` against `igv-main`; it does not change the Java source tree. It compares semantic records, not rendered IGV state.

## Fast default tests

```bash
cmake -S . -B build -DIGVCPP_BUILD_TESTS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

This runs three test programs:

- `igv_cpp_tests`: the original unit and fixture tests.
- `igv_cpp_extended_tests`: reader state and in-memory caching, tabix BED and bedGraph files built during the test, contig-name matching and `contig_aliases` for every reader, alignment tag decoding (checked against SAM text parsing of `tests/data/tags.sam`), alignment and variant options, BCF conversion checked against the same file as VCF, signal summaries (bigWig zoom levels checked against raw data and against IGV Java's expected values), GFF transcript combining, and the formats added beyond IGV's core set.
- `igv_cpp_remote_tests`: serves the fixtures from a local HTTP server with range support. Paths under `/auth/` return 403 unless the request carries the test header, which checks that `Resource::http_headers` reaches the server for BED, VCF, tabix VCF, SAM, BAM, 2bit, bigWig, and format detection, and that FASTA with headers is refused. It is registered only when Python 3 and `igv-main/test/data` are found.

The bigWig, bigBed, and 2bit tests read a few files from IGV Java's `test/data`. They look for them in `igv-main/` at the top of this checkout, which can be a symlink to an IGV Java checkout; CI fetches them from a pinned commit instead. Without that folder, the tests that need it are left out of the build.

Sanitizer build:

```bash
cmake -S . -B build-asan -DIGVCPP_BUILD_TESTS=ON -DIGVCPP_ENABLE_SANITIZERS=ON -DCMAKE_BUILD_TYPE=Debug
cmake --build build-asan -j
ctest --test-dir build-asan --output-on-failure
```

## Local C++ versus IGV Java conformance

This uses the small repository fixtures and is the best first oracle check:

```bash
python3 tests/conformance/run_suite.py --profile local --build
```

Add internal repeat-query timing:

```bash
python3 tests/conformance/run_suite.py --profile local --build --benchmark --iterations 100 --warmup 10
```

If only the C++ normalization/query driver is wanted:

```bash
python3 tests/conformance/run_suite.py --profile local --build --no-java
```

## Pinned ENCODE smoke profile

The smoke set downloads about 6.7 MB across a released GRCh38 bigWig, GRCh38 bigBed, compressed narrowPeak BED, and a small mm10 BAM. Every download is checked against the MD5 published by ENCODE; BAM indexes are created locally.

Prepare the cache without running queries:

```bash
python3 tests/conformance/run_suite.py --profile smoke --download --prepare-only
```

Run C++/Java accuracy comparisons:

```bash
python3 tests/conformance/run_suite.py --profile smoke --build --download
```

Run accuracy plus repeat-query timing:

```bash
python3 tests/conformance/run_suite.py --profile smoke --build --download --benchmark --iterations 100 --warmup 10
```

For bigWig, bigBed, and BED only, exercise HTTP/HTTPS readers directly instead of downloading. BAM is skipped because the suite intentionally does not guess an unpinned remote index URL.

```bash
python3 tests/conformance/run_suite.py --profile smoke --build --remote --no-java
```

## Long profile

The long profile includes all smoke inputs plus a 111 MB bigWig and a 393 MB BAM. It is intended for throughput/regression runs, not normal CI.

```bash
python3 tests/conformance/run_suite.py --profile long --download --prepare-only
python3 tests/conformance/run_suite.py --profile long --build --benchmark --iterations 200 --warmup 20
```

Use `--profile all` to select the union of smoke and long datasets. Cached files are checksum-verified on every run. Override storage locations with `--cache PATH` and `--results PATH`.

## Results and interpretation

The default results directory is `conformance-results/`:

- `<case>/cpp.ndjson` and `<case>/java.ndjson`: normalized oracle output
- `<case>/diff.json`: full structured mismatch, created only on a comparison failure
- `<case>/failure.txt`: command/stdout/stderr for an execution failure
- `benchmarks.json`: raw C++ and Java timing metrics with dataset/query identity

`open_ms` and `first_query_ms` are useful within one implementation over time. Cross-language comparisons should emphasize `warm_mean_us`, `warm_p50_us`, and `warm_p95_us`, because JVM class loading and runtime initialization affect open/first-query timing. Run benchmarks on an otherwise idle machine, from a warmed filesystem cache, and retain the JSON plus CPU/OS/compiler/HTSlib/JDK metadata in any published result.

The differential schema intentionally compares fields with compatible semantics across the two APIs: interval, name, score/strand, signal value, core alignment fields, core variant alleles/quality, and reference sequence. Format-specific attributes, visualization-derived values, headers, and sample presentation strings remain covered by C++ fixture assertions rather than treated as universally equivalent Java API output.

## Dataset maintenance

Pinned real inputs live in `tests/conformance/datasets.json`. Each entry records accession, exact download URL, expected size, assembly, MD5, profile, preparation rule, and fixed queries. When replacing a dataset, update all of these fields together and verify metadata against the ENCODE file record. Never weaken or remove checksum validation to accommodate a changed download.
