package org.igv.ucsc.bb;

import htsjdk.samtools.util.CloseableIterator;
import htsjdk.tribble.Feature;
import htsjdk.tribble.NamedFeature;
import org.igv.alignment.Alignment;
import org.igv.alignment.reader.AlignmentReader;
import org.igv.alignment.reader.AlignmentReaderFactory;
import org.igv.feature.IGVFeature;
import org.igv.feature.LocusScore;
import org.igv.feature.genome.Sequence;
import org.igv.feature.genome.fasta.FastaIndexedSequence;
import org.igv.track.TribbleFeatureSource;
import org.igv.ucsc.twobit.TwoBitSequence;
import org.igv.util.ResourceLocator;
import org.igv.variant.Allele;
import org.igv.variant.Variant;
import org.igv.variant.vcf.VCFVariant;

import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.Iterator;
import java.util.List;
import java.util.Locale;
import java.util.StringJoiner;

/** A headless, normalized query oracle compiled against the IGV source tree. */
public final class IgvOracle {
    private record Region(String contig, int start, int end) {}

    @FunctionalInterface
    private interface Query extends AutoCloseable {
        List<String> run() throws Exception;
        default void close() throws Exception {}
    }

    private static String json(String value) {
        if (value == null) value = "";
        StringBuilder out = new StringBuilder("\"");
        for (int i = 0; i < value.length(); i++) {
            char c = value.charAt(i);
            switch (c) {
                case '"' -> out.append("\\\"");
                case '\\' -> out.append("\\\\");
                case '\b' -> out.append("\\b");
                case '\f' -> out.append("\\f");
                case '\n' -> out.append("\\n");
                case '\r' -> out.append("\\r");
                case '\t' -> out.append("\\t");
                default -> {
                    if (c < 0x20) out.append(String.format(Locale.ROOT, "\\u%04x", (int)c));
                    else out.append(c);
                }
            }
        }
        return out.append('"').toString();
    }

    private static String number(double value) {
        return Double.isFinite(value) ? String.format(Locale.ROOT, "%.12g", value) : "null";
    }

    private static Query open(String format, String uri, Region region, String index, String reference) throws Exception {
        return switch (format.toLowerCase(Locale.ROOT)) {
            case "bigwig" -> openBigBinary(uri, region, true);
            case "bigbed" -> openBigBinary(uri, region, false);
            case "bam", "cram", "sam" -> openAlignments(format, uri, region, index, reference);
            case "fasta", "fa" -> openReference(new FastaIndexedSequence(uri, blankToNull(index)), region);
            case "2bit", "twobit" -> openReference(new TwoBitSequence(uri), region);
            default -> openTribble(format, uri, region, index);
        };
    }

    private static String blankToNull(String value) {
        return value == null || value.isBlank() ? null : value;
    }

    private static Query openReference(Sequence sequence, Region region) {
        return () -> {
            byte[] bases = sequence.getSequence(region.contig, region.start, region.end);
            String value = bases == null ? "" : new String(bases, StandardCharsets.US_ASCII);
            return List.of("{\"kind\":\"reference\",\"contig\":" + json(region.contig) +
                    ",\"start\":" + region.start + ",\"end\":" + region.end +
                    ",\"sequence\":" + json(value) + "}");
        };
    }

    private static Query openBigBinary(String uri, Region region, boolean signal) throws Exception {
        BBFile reader = new BBFile(uri, null);
        Integer chrId = reader.getIdForChr(region.contig);
        return () -> {
            if (chrId == null) return List.of();
            List<byte[]> chunks = reader.getLeafChunks(chrId, region.start, chrId, region.end,
                    reader.getHeader().fullIndexOffset);
            List<String> result = new ArrayList<>();
            if (signal) {
                List<LocusScore> records = new ArrayList<>();
                for (byte[] chunk : chunks) reader.decodeWigData(chunk, chrId, region.start, region.end, records);
                for (LocusScore record : records) {
                    // BBFile's low-level decoder includes a record whose end is
                    // exactly query.start; enforce the public half-open contract.
                    if (record.getStart() >= region.end || region.start >= record.getEnd()) continue;
                    result.add("{\"kind\":\"signal\",\"contig\":" + json(region.contig) +
                            ",\"start\":" + record.getStart() + ",\"end\":" + record.getEnd() +
                            ",\"value\":" + number(record.getScore()) + "}");
                }
            } else {
                List<IGVFeature> records = new ArrayList<>();
                for (byte[] chunk : chunks) records.addAll(reader.decodeFeatures(region.contig, chunk,
                        chrId, region.start, region.end));
                for (IGVFeature record : records) {
                    if (record.getContig().equals(region.contig) && record.getStart() < region.end &&
                            region.start < record.getEnd()) result.add(featureJson(record));
                }
            }
            Collections.sort(result);
            return result;
        };
    }

    private static Query openAlignments(String format, String uri, Region region, String index, String reference)
            throws Exception {
        ResourceLocator locator = new ResourceLocator(uri);
        locator.setFormat(format);
        if (blankToNull(index) != null) locator.setIndexPath(index);
        // IGV resolves CRAM references through its genome/reference infrastructure rather
        // than ResourceLocator. The argument is retained for CLI parity with C++.
        AlignmentReader<?> reader = AlignmentReaderFactory.getReader(locator, false);
        boolean indexed = !format.equalsIgnoreCase("sam") && reader.hasIndex();
        return new Query() {
            public List<String> run() throws Exception {
                List<String> result = new ArrayList<>();
                try (CloseableIterator<?> iterator = indexed
                        ? reader.query(region.contig, region.start, region.end, false)
                        : reader.iterator()) {
                    while (iterator.hasNext()) {
                        Alignment record = (Alignment) iterator.next();
                        if (!indexed && (!record.getChr().equals(region.contig) ||
                                record.getAlignmentEnd() <= region.start || record.getAlignmentStart() >= region.end)) continue;
                        result.add("{\"kind\":\"alignment\",\"contig\":" + json(record.getChr()) +
                                ",\"start\":" + record.getAlignmentStart() + ",\"end\":" + record.getAlignmentEnd() +
                                ",\"name\":" + json(record.getReadName()) + ",\"mapq\":" + record.getMappingQuality() +
                                ",\"cigar\":" + json(record.getCigarString()) +
                                ",\"sequence\":" + json(record.getReadSequence()) + "}");
                    }
                }
                Collections.sort(result);
                return result;
            }
            public void close() throws Exception { reader.close(); }
        };
    }

    private static Query openTribble(String format, String uri, Region region, String index) throws Exception {
        ResourceLocator locator = new ResourceLocator(uri);
        locator.setFormat(format);
        if (blankToNull(index) != null) locator.setIndexPath(index);
        TribbleFeatureSource source = TribbleFeatureSource.getFeatureSource(locator, null, false);
        return () -> {
            List<String> result = new ArrayList<>();
            Iterator<Feature> iterator = source.getFeatures(region.contig, region.start, region.end);
            while (iterator.hasNext()) {
                Feature record = iterator.next();
                result.add(record instanceof Variant variant ? variantJson(variant) : featureJson(record));
            }
            Collections.sort(result);
            return result;
        };
    }

    private static String featureJson(Feature record) {
        String name = record instanceof NamedFeature named ? named.getName() : "";
        String score = "null";
        String strand = ".";
        if (record instanceof IGVFeature igvFeature) {
            score = number(igvFeature.getScore());
            strand = igvFeature.getStrand().toString();
        } else if (record instanceof LocusScore locusScore) {
            score = number(locusScore.getScore());
        }
        return "{\"kind\":\"feature\",\"contig\":" + json(record.getContig()) +
                ",\"start\":" + record.getStart() + ",\"end\":" + record.getEnd() +
                ",\"name\":" + json(name) + ",\"score\":" + score +
                ",\"strand\":" + json(strand) + "}";
    }

    private static String variantJson(Variant record) {
        StringJoiner alternates = new StringJoiner(",", "[", "]");
        for (Allele allele : record.getAlternateAlleles()) alternates.add(json(allele.getDisplayString()));
        int start = record.getStart();
        int end = record.getEnd();
        String reference = record.getReference();
        String id = record.getID();
        double quality = record.getPhredScaledQual();
        if (record instanceof VCFVariant vcf) {
            start = vcf.getVariantContext().getStart() - 1;
            end = vcf.getVariantContext().getEnd();
            reference = vcf.getVariantContext().getReference().getBaseString();
            if (!vcf.getVariantContext().hasLog10PError()) quality = Double.NaN;
        }
        if (id == null || id.equals(".")) id = "";
        return "{\"kind\":\"variant\",\"contig\":" + json(record.getContig()) +
                ",\"start\":" + start + ",\"end\":" + end +
                ",\"id\":" + json(id) + ",\"reference\":" + json(reference) +
                ",\"alternates\":" + alternates + ",\"quality\":" + number(quality) + "}";
    }

    private static double percentile(List<Double> values, double fraction) {
        List<Double> sorted = new ArrayList<>(values);
        sorted.sort(Comparator.naturalOrder());
        int index = Math.max(0, (int)Math.ceil(fraction * sorted.size()) - 1);
        return sorted.get(Math.min(index, sorted.size() - 1));
    }

    public static void main(String[] args) throws Exception {
        System.setProperty("java.awt.headless", "true");
        if (args.length < 6) throw new IllegalArgumentException(
                "usage: MODE FORMAT URI CONTIG START END [ITERATIONS WARMUP] [INDEX_URI] [REFERENCE_URI]");
        String mode = args[0];
        String format = args[1];
        String uri = args[2];
        Region region = new Region(args[3], Integer.parseInt(args[4]), Integer.parseInt(args[5]));
        int cursor = 6;
        int iterations = 0;
        int warmup = 0;
        if (mode.equals("benchmark")) {
            iterations = Integer.parseInt(args[cursor++]);
            warmup = Integer.parseInt(args[cursor++]);
        }
        String index = args.length > cursor ? args[cursor++] : null;
        String reference = args.length > cursor ? args[cursor] : null;
        long openStart = System.nanoTime();
        try (Query query = open(format, uri, region, index, reference)) {
            double openMs = (System.nanoTime() - openStart) / 1_000_000.0;
            if (mode.equals("dump")) {
                for (String line : query.run()) System.out.println(line);
                return;
            }
            long firstStart = System.nanoTime();
            List<String> first = query.run();
            double firstMs = (System.nanoTime() - firstStart) / 1_000_000.0;
            for (int i = 0; i < warmup; i++) query.run();
            List<Double> timings = new ArrayList<>();
            long records = 0;
            for (int i = 0; i < iterations; i++) {
                long start = System.nanoTime();
                records += query.run().size();
                timings.add((System.nanoTime() - start) / 1_000.0);
            }
            double mean = timings.stream().mapToDouble(Double::doubleValue).average().orElse(0.0);
            System.out.printf(Locale.ROOT,
                    "{\"implementation\":\"java\",\"format\":%s,\"open_ms\":%.3f," +
                            "\"first_query_ms\":%.3f,\"warm_mean_us\":%.3f,\"warm_p50_us\":%.3f," +
                            "\"warm_p95_us\":%.3f,\"records_per_query\":%d,\"first_query_records\":%d}%n",
                    json(format), openMs, firstMs, mean, percentile(timings, 0.50), percentile(timings, 0.95),
                    records / iterations, first.size());
        }
    }
}
