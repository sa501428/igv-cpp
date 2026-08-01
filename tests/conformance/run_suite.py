#!/usr/bin/env python3
"""Opt-in IGV Java differential tests and real-data repeated-query benchmarks."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
DEFAULT_CACHE = ROOT / ".cache" / "conformance"
DEFAULT_RESULTS = ROOT / "conformance-results"


def run(command: list[str], *, env: dict[str, str] | None = None, capture: bool = False) -> subprocess.CompletedProcess[str]:
    print("+", " ".join(command), flush=True)
    return subprocess.run(command, cwd=ROOT, env=env, text=True, check=True,
                          stdout=subprocess.PIPE if capture else None,
                          stderr=subprocess.PIPE if capture else None)


def configure_and_build(build_dir: Path) -> None:
    run(["cmake", "-S", str(ROOT), "-B", str(build_dir),
         "-DIGVCPP_BUILD_TESTS=ON", "-DIGVCPP_BUILD_BENCHMARKS=ON",
         "-DCMAKE_BUILD_TYPE=Release"])
    run(["cmake", "--build", str(build_dir), "--target", "igv_cpp_oracle", "-j"])


def md5(path: Path) -> str:
    digest = hashlib.md5()  # nosec B324 - required to verify publisher-provided file identity
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def download(dataset: dict[str, Any], cache: Path) -> Path:
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / dataset["filename"]
    if target.exists() and md5(target) == dataset["md5"]:
        print(f"verified cached {dataset['id']}: {target}")
        return target
    if target.exists():
        target.unlink()
    partial = target.with_suffix(target.suffix + ".part")
    request = urllib.request.Request(dataset["url"], headers={"User-Agent": "igv-cpp-conformance/1"})
    print(f"downloading {dataset['accession']} ({dataset['size_bytes'] / 1_000_000:.1f} MB)")
    try:
        with urllib.request.urlopen(request) as response, partial.open("wb") as output:
            shutil.copyfileobj(response, output, length=1024 * 1024)
        actual = md5(partial)
        if actual != dataset["md5"]:
            raise RuntimeError(f"MD5 mismatch for {dataset['id']}: expected {dataset['md5']}, got {actual}")
        partial.replace(target)
    finally:
        if partial.exists():
            partial.unlink()
    return target


def prepare(dataset: dict[str, Any], path: Path) -> str | None:
    if dataset.get("prepare") != "samtools_index":
        return None
    if shutil.which("samtools") is None:
        raise RuntimeError("samtools is required to index downloaded BAM files")
    index = Path(str(path) + ".bai")
    if not index.exists() or index.stat().st_mtime < path.stat().st_mtime:
        run(["samtools", "index", "-@", str(max(1, (os.cpu_count() or 2) // 2)), str(path), str(index)])
    return str(index)


def local_datasets(build_dir: Path) -> list[dict[str, Any]]:
    generated = build_dir / "tests" / "generated"
    igv_data = ROOT / "igv-main" / "test" / "data"
    datasets: list[dict[str, Any]] = [
        {"id": "local_fasta", "format": "fasta", "path": ROOT / "tests/data/reference.fa",
         "index": ROOT / "tests/data/reference.fa.fai", "queries": [{"contig": "chr1", "start": 1, "end": 10}]},
        {"id": "local_bed", "format": "bed", "path": ROOT / "tests/data/features.bed",
         "queries": [{"contig": "chr1", "start": 0, "end": 12}]},
        {"id": "local_narrowpeak", "format": "narrowpeak", "path": ROOT / "tests/data/peaks.narrowPeak",
         "queries": [{"contig": "chr1", "start": 0, "end": 12}]},
        {"id": "local_sam", "format": "sam", "path": ROOT / "tests/data/reads.sam",
         "queries": [{"contig": "chr1", "start": 0, "end": 12}]},
        {"id": "local_vcf", "format": "vcf", "path": ROOT / "tests/data/variants.vcf",
         "queries": [{"contig": "chr1", "start": 0, "end": 12}]},
    ]
    optional = [
        {"id": "local_bam", "format": "bam", "path": generated / "reads.bam",
         "index": generated / "reads.bam.bai", "queries": [{"contig": "chr1", "start": 0, "end": 12}]},
        {"id": "igv_bigwig", "format": "bigwig", "path": igv_data / "wig/test_fixedStep.bigwig",
         "queries": [{"contig": "chr19", "start": 5930725, "end": 5930764}]},
        {"id": "igv_bigbed", "format": "bigbed", "path": igv_data / "bed/Unigene.sample.nolong.bigbed",
         "queries": [{"contig": "chr2", "start": 178711403, "end": 179189620}]},
        {"id": "igv_twobit", "format": "2bit", "path": igv_data / "twobit/foo.2bit",
         "queries": [{"contig": "chr1", "start": 5, "end": 100}]},
    ]
    datasets.extend(item for item in optional if Path(item["path"]).exists())
    for item in datasets:
        item["path"] = Path(item["path"]).resolve()
        if item.get("index"):
            item["index"] = Path(item["index"]).resolve()
    return datasets


def cpp_command(executable: Path, mode: str, dataset: dict[str, Any], query: dict[str, Any],
                uri: str, iterations: int, warmup: int) -> list[str]:
    command = [str(executable), mode, dataset["format"], uri, query["contig"],
               str(query["start"]), str(query["end"])]
    if mode == "benchmark":
        command += [str(iterations), str(warmup)]
    index = dataset.get("index")
    reference = dataset.get("reference")
    if index or reference:
        command.append(str(index or ""))
    if reference:
        command.append(str(reference))
    return command


def java_command(mode: str, dataset: dict[str, Any], query: dict[str, Any], uri: str,
                 iterations: int, warmup: int) -> tuple[list[str], dict[str, str], Path]:
    arguments = [mode, dataset["format"], uri, query["contig"], str(query["start"]), str(query["end"])]
    if mode == "benchmark":
        arguments += [str(iterations), str(warmup)]
    if dataset.get("index") or dataset.get("reference"):
        arguments.append(str(dataset.get("index", "")))
    if dataset.get("reference"):
        arguments.append(str(dataset["reference"]))
    handle, name = tempfile.mkstemp(prefix="igv-oracle-args-", suffix=".txt")
    os.close(handle)
    args_file = Path(name)
    args_file.write_text("\n".join(arguments) + "\n", encoding="utf-8")
    env = os.environ.copy()
    env["IGV_ORACLE_ARGS_FILE"] = str(args_file)
    env.setdefault("GRADLE_USER_HOME", str(ROOT / ".cache" / "gradle"))
    command = [str(ROOT / "igv-main/gradlew"), "-p", str(ROOT / "igv-main"), "-q",
               "-I", str(HERE / "java-oracle.init.gradle"), "runIgvOracle"]
    return command, env, args_file


def parse_records(output: str) -> list[dict[str, Any]]:
    records = []
    for line in output.splitlines():
        line = line.strip()
        if line.startswith("{"):
            value = json.loads(line)
            if "kind" in value:
                if value.get("strand") == "":
                    value["strand"] = "."
                records.append(value)
    return sorted(records, key=lambda item: json.dumps(item, sort_keys=True))


def values_equal(left: Any, right: Any, tolerance: float) -> bool:
    if isinstance(left, (int, float)) and isinstance(right, (int, float)):
        return math.isclose(float(left), float(right), rel_tol=tolerance, abs_tol=tolerance)
    if type(left) is not type(right):
        return False
    if isinstance(left, dict):
        if left.keys() != right.keys():
            return False
        for key in left:
            # IGV's BED codec uses the BED display default of 1000 when a score
            # column is absent/dot; igv-cpp retains that state as null.
            if (key == "score" and left.get("kind") == "feature" and
                    {left[key], right[key]} == {None, 1000.0}):
                continue
            if not values_equal(left[key], right[key], tolerance):
                return False
        return True
    if isinstance(left, list):
        return len(left) == len(right) and all(values_equal(a, b, tolerance) for a, b in zip(left, right))
    return left == right


def parse_metric(output: str) -> dict[str, Any]:
    candidates = [json.loads(line) for line in output.splitlines() if line.strip().startswith("{")]
    for value in reversed(candidates):
        if "implementation" in value:
            return value
    raise RuntimeError(f"benchmark output did not contain metrics:\n{output}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=["local", "smoke", "long", "all"], default="local")
    parser.add_argument("--build-dir", type=Path, default=ROOT / "build-conformance")
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--results", type=Path, default=DEFAULT_RESULTS)
    parser.add_argument("--build", action="store_true", help="configure and build the C++ oracle first")
    parser.add_argument("--download", action="store_true", help="download/verify real files into the cache")
    parser.add_argument("--remote", action="store_true", help="query HTTP URLs directly (indexed BAMs are skipped)")
    parser.add_argument("--prepare-only", action="store_true", help="download, checksum, and index without querying")
    parser.add_argument("--no-java", action="store_true", help="run C++ only; do not compare to IGV Java")
    parser.add_argument("--benchmark", action="store_true", help="also collect internal repeated-query timings")
    parser.add_argument("--iterations", type=int, default=50)
    parser.add_argument("--warmup", type=int, default=5)
    parser.add_argument("--float-tolerance", type=float, default=1e-6)
    args = parser.parse_args()

    if args.build:
        configure_and_build(args.build_dir)
    executable = args.build_dir / "tests" / "igv_cpp_oracle"
    if not executable.exists() and not args.prepare_only:
        parser.error(f"missing {executable}; pass --build or build target igv_cpp_oracle")
    args.results.mkdir(parents=True, exist_ok=True)

    with (HERE / "datasets.json").open(encoding="utf-8") as stream:
        manifest = json.load(stream)
    if args.profile == "local":
        datasets = local_datasets(args.build_dir)
    else:
        selected = {"smoke", "long"} if args.profile == "all" else {args.profile}
        datasets = [item.copy() for item in manifest["datasets"] if selected.intersection(item["profiles"])]

    failures = 0
    benchmark_rows: list[dict[str, Any]] = []
    for dataset in datasets:
        if "path" in dataset:
            path = Path(dataset["path"])
            if not path.exists():
                print(f"SKIP {dataset['id']}: missing {path}")
                continue
            uri = str(path)
        elif args.remote:
            if dataset.get("prepare"):
                print(f"SKIP {dataset['id']}: direct remote mode has no pinned remote index")
                continue
            uri = dataset["url"]
        else:
            cached = args.cache / dataset["filename"]
            if args.download:
                cached = download(dataset, args.cache)
            elif not cached.exists():
                print(f"SKIP {dataset['id']}: not cached (pass --download)")
                continue
            elif md5(cached) != dataset["md5"]:
                raise RuntimeError(f"cached checksum mismatch: {cached}")
            uri = str(cached)
            index = prepare(dataset, cached)
            if index:
                dataset["index"] = index
        if args.prepare_only:
            continue

        for query_number, query in enumerate(dataset["queries"], start=1):
            case_name = f"{dataset['id']}-{query_number}"
            case_dir = args.results / case_name
            case_dir.mkdir(parents=True, exist_ok=True)
            try:
                cpp = run(cpp_command(executable, "dump", dataset, query, uri,
                                      args.iterations, args.warmup), capture=True)
                (case_dir / "cpp.ndjson").write_text(cpp.stdout, encoding="utf-8")
                cpp_records = parse_records(cpp.stdout)
                if not args.no_java:
                    command, env, args_file = java_command("dump", dataset, query, uri,
                                                           args.iterations, args.warmup)
                    try:
                        java = run(command, env=env, capture=True)
                    finally:
                        args_file.unlink(missing_ok=True)
                    (case_dir / "java.ndjson").write_text(java.stdout, encoding="utf-8")
                    java_records = parse_records(java.stdout)
                    if not values_equal(cpp_records, java_records, args.float_tolerance):
                        diff = {"dataset": dataset["id"], "query": query,
                                "cpp_count": len(cpp_records), "java_count": len(java_records),
                                "cpp": cpp_records, "java": java_records}
                        (case_dir / "diff.json").write_text(json.dumps(diff, indent=2), encoding="utf-8")
                        print(f"FAIL {case_name}: C++ and Java differ; see {case_dir / 'diff.json'}")
                        failures += 1
                    else:
                        print(f"PASS {case_name}: {len(cpp_records)} normalized records")
                else:
                    print(f"PASS {case_name}: C++ read {len(cpp_records)} normalized records")

                if args.benchmark:
                    cpp_bench = run(cpp_command(executable, "benchmark", dataset, query, uri,
                                                args.iterations, args.warmup), capture=True)
                    metric = parse_metric(cpp_bench.stdout)
                    metric.update(dataset=dataset["id"], query=query_number)
                    benchmark_rows.append(metric)
                    if not args.no_java:
                        command, env, args_file = java_command("benchmark", dataset, query, uri,
                                                               args.iterations, args.warmup)
                        try:
                            java_bench = run(command, env=env, capture=True)
                        finally:
                            args_file.unlink(missing_ok=True)
                        metric = parse_metric(java_bench.stdout)
                        metric.update(dataset=dataset["id"], query=query_number)
                        benchmark_rows.append(metric)
            except subprocess.CalledProcessError as error:
                failures += 1
                (case_dir / "failure.txt").write_text(
                    f"command: {' '.join(error.cmd)}\nstdout:\n{error.stdout}\nstderr:\n{error.stderr}\n", encoding="utf-8")
                print(f"ERROR {case_name}: see {case_dir / 'failure.txt'}")

    if benchmark_rows:
        output = args.results / "benchmarks.json"
        output.write_text(json.dumps({"created_unix": time.time(), "iterations": args.iterations,
                                      "warmup": args.warmup,
                                      "environment": {"platform": platform.platform(),
                                                      "processor": platform.processor(),
                                                      "python": platform.python_version()},
                                      "results": benchmark_rows}, indent=2), encoding="utf-8")
        print(f"benchmark results: {output}")
    print(f"suite complete: {failures} failure(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
