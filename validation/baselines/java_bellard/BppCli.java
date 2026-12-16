/** CLI-only adapter for the unchanged upstream Bpp implementation. */
public final class BppCli {
    public static void main(String[] args) {
        if (args.length < 1 || args.length > 3) {
            throw new IllegalArgumentException(
                "Usage: BppCli POSITION [--warmup=COUNT] [--warmup-position=POSITION]");
        }
        long position = Long.parseLong(args[0]);
        long warmupPosition = 1000;
        int warmupCount = 0;
        for (int i = 1; i < args.length; ++i) {
            if (args[i].startsWith("--warmup=")) {
                warmupCount = Integer.parseInt(args[i].substring(9));
            } else if (args[i].startsWith("--warmup-position=")) {
                warmupPosition = Long.parseLong(args[i].substring(18));
            } else {
                throw new IllegalArgumentException("Unknown argument: " + args[i]);
            }
        }
        if (position < 1 || position > 1000000 || warmupPosition < 1 ||
            warmupPosition > 1000000 || warmupCount < 0 || warmupCount > 10000) {
            throw new IllegalArgumentException("Unsupported position or repetition count");
        }
        Bpp extractor = new Bpp();
        long warmupChecksum = 0;
        for (int i = 0; i < warmupCount; ++i) {
            warmupChecksum += extractor.getDecimal(warmupPosition);
        }
        long start = System.nanoTime();
        int digits = extractor.getDecimal(position);
        long elapsed = System.nanoTime() - start;
        System.out.printf(java.util.Locale.ROOT, "%09d%n", digits);
        System.err.printf(java.util.Locale.ROOT,
            "{\"kernel_seconds\":%.9f,\"position\":%d,\"width\":9," +
            "\"warmup_count\":%d,\"warmup_position\":%d,\"warmup_checksum\":%d}%n",
            elapsed / 1e9, position, warmupCount, warmupPosition, warmupChecksum);
    }
}
