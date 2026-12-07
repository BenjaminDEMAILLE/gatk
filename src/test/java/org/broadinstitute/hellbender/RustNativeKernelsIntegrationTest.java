package org.broadinstitute.hellbender;

import com.intel.gkl.compression.IntelDeflaterFactory;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.samtools.util.BlockGunzipper;
import htsjdk.samtools.util.zip.DeflaterFactory;
import htsjdk.samtools.util.zip.InflaterFactory;
import io.github.ipnpbipn.gatkrs.RustDeflaterFactory;
import io.github.ipnpbipn.gatkrs.RustInflaterFactory;
import io.github.ipnpbipn.gatkrs.RustNativeLibrary;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.engine.spark.GATKSparkTool;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.testutils.ArgumentsBuilder;
import org.broadinstitute.hellbender.testutils.SamAssertionUtils;
import org.broadinstitute.hellbender.tools.spark.bwa.BwaArgumentCollection;
import org.broadinstitute.hellbender.utils.RandomDNA;
import org.testng.Assert;
import org.testng.SkipException;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.io.File;
import java.util.Arrays;
import java.util.zip.Deflater;
import java.util.zip.Inflater;

/**
 * GATK with the Rust kernels of gatk-rs-native: the BGZF deflater and inflater, and BWA-MEM. PairHMM,
 * Smith-Waterman and fermi-lite are tested beside their Java and GKL implementations
 * ({@code VectorPairHMMUnitTest}, {@code SmithWatermanRustAlignerUnitTest},
 * {@code FindBreakpointEvidenceSparkIntegrationTest}).
 */
public class RustNativeKernelsIntegrationTest extends CommandLineProgramTest {

    private static final String INPUT_FILE = "CEUTrio.HiSeq.WGS.b37.NA12878.20.21.tiny.md.bam";
    /** htsjdk's largest uncompressed BGZF block. */
    private static final int BLOCK = 64 * 1024 - 26 - 12;

    @Override
    public String getTestedToolName() {
        return "PrintReads";
    }

    private static void requireRust() {
        if (!RustNativeLibrary.isSupported()) {
            throw new SkipException("The gatk-rs-native library is not available on this platform");
        }
    }

    @DataProvider(name = "RustFlags")
    public Object[][] rustFlags() {
        return new Object[][]{{true, false}, {false, true}, {true, true}};
    }

    @Test(dataProvider = "RustFlags")
    public void testPrintReadsWithRustInflaterAndDeflater(final boolean rustInflater, final boolean rustDeflater) throws Exception {
        requireRust();
        final File original = new File(largeFileTestDir, INPUT_FILE);
        final File output = GATKBaseTest.createTempFile(INPUT_FILE, ".bam");
        final ArgumentsBuilder args = new ArgumentsBuilder().addInput(relative(original)).addOutput(output);
        if (rustInflater) args.addRaw("--" + StandardArgumentDefinitions.USE_RUST_INFLATER_LONG_NAME);
        else args.addRaw("--" + StandardArgumentDefinitions.USE_JDK_INFLATER_LONG_NAME);
        if (rustDeflater) args.addRaw("--" + StandardArgumentDefinitions.USE_RUST_DEFLATER_LONG_NAME);
        else args.addRaw("--" + StandardArgumentDefinitions.USE_JDK_DEFLATER_LONG_NAME);

        final InflaterFactory inflaters = BlockGunzipper.getDefaultInflaterFactory();
        final DeflaterFactory deflaters = BlockCompressedOutputStream.getDefaultDeflaterFactory();
        BlockGunzipper.setDefaultInflaterFactory(new InflaterFactory());
        BlockCompressedOutputStream.setDefaultDeflaterFactory(new DeflaterFactory());
        try {
            runCommandLine(args);
            Assert.assertEquals(BlockGunzipper.getDefaultInflaterFactory() instanceof RustInflaterFactory, rustInflater);
            Assert.assertEquals(BlockCompressedOutputStream.getDefaultDeflaterFactory() instanceof RustDeflaterFactory, rustDeflater);
        } finally {
            BlockGunzipper.setDefaultInflaterFactory(inflaters);
            BlockCompressedOutputStream.setDefaultDeflaterFactory(deflaters);
        }
        SamAssertionUtils.assertSamsEqual(output, original);
    }

    @Test
    public void testRustDeflaterRoundTripsAtEveryLevel() throws Exception {
        requireRust();
        final byte[] input = new RandomDNA(1).nextBases(BLOCK);
        final byte[] compressed = new byte[2 * BLOCK];
        final byte[] result = new byte[BLOCK];
        for (int level = 0; level <= 9; level++) {
            final Deflater deflater = new RustDeflaterFactory().makeDeflater(level, true);
            deflater.setInput(input);
            deflater.finish();
            final int n = deflater.deflate(compressed, 0, compressed.length);
            Assert.assertTrue(deflater.finished(), "level " + level);
            deflater.end();
            for (final Inflater inflater : new Inflater[]{new Inflater(true), new RustInflaterFactory().makeInflater(true)}) {
                Arrays.fill(result, (byte) 0);
                inflater.setInput(compressed, 0, n);
                Assert.assertEquals(inflater.inflate(result), BLOCK);
                inflater.end();
                Assert.assertEquals(result, input, "level " + level);
            }
        }
    }

    /**
     * Where GKL runs, the Rust deflater must write its bytes, compressed and all, at every level.
     */
    @Test
    public void testRustDeflaterWritesIntelDeflaterBytes() throws Exception {
        requireRust();
        final IntelDeflaterFactory intel = new IntelDeflaterFactory();
        if (!intel.usingIntelDeflater()) {
            throw new SkipException("IntelDeflater is not available on this platform");
        }
        final byte[][] inputs = {new RandomDNA(2).nextBases(BLOCK), Arrays.copyOf("ACGT\tread\t60M\t*\n".repeat(BLOCK / 15).getBytes(), BLOCK)};
        for (final byte[] input : inputs) {
            for (int level = 0; level <= 9; level++) {
                Assert.assertEquals(deflate(new RustDeflaterFactory(), level, input), deflate(intel, level, input), "level " + level);
            }
        }
    }

    private static byte[] deflate(final DeflaterFactory factory, final int level, final byte[] input) {
        final Deflater deflater = factory.makeDeflater(level, true);
        deflater.setInput(input);
        deflater.finish();
        final byte[] out = new byte[2 * input.length];
        final int n = deflater.deflate(out, 0, out.length);
        Assert.assertTrue(deflater.finished());
        deflater.end();
        return Arrays.copyOf(out, n);
    }

    @DataProvider(name = "BwaSpark")
    public Object[][] bwaSpark() {
        return new Object[][]{{true, "bwa.sam", "R.bam"}, {false, "seBwa.bam", "seR.bam"}};
    }

    /** {@code BwaSparkIntegrationTest} with the Rust BWA-MEM, against the same expected output. */
    @Test(dataProvider = "BwaSpark")
    public void testBwaSparkWithRustBwa(final boolean paired, final String expected, final String input) throws Exception {
        requireRust();
        final File dir = new File(toolsTestDir, "spark/bwa/BwaSpark");
        final File output = createTempFile("bwa", ".bam");
        Assert.assertTrue(output.delete());
        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.add(StandardArgumentDefinitions.REFERENCE_LONG_NAME, relative(new File(dir, "ref.fa")));
        args.add(StandardArgumentDefinitions.INPUT_LONG_NAME, relative(new File(dir, input)));
        args.add(GATKSparkTool.SHARDED_OUTPUT_LONG_NAME, true);
        args.add(GATKSparkTool.NUM_REDUCERS_LONG_NAME, "1");
        args.addOutput(output);
        if (paired) {
            args.add(BwaArgumentCollection.BWA_MEM_INDEX_IMAGE_FULL_NAME, relative(new File(dir, "ref.fa.img")));
        } else {
            args.addRaw("--" + BwaArgumentCollection.SINGLE_END_ALIGNMENT_FULL_NAME);
        }
        args.addRaw("--" + StandardArgumentDefinitions.USE_RUST_BWA_LONG_NAME);
        try {
            runCommandLine(Arrays.asList(args.getArgsArray()), "BwaSpark");
        } catch (final UserException.HardwareFeatureException e) {
            throw new SkipException("The Rust BWA-MEM cannot be selected in this JVM", e);
        }
        SamAssertionUtils.assertSamsEqual(new File(output, "part-r-00000.bam"), new File(dir, expected));
    }

    /** A path relative to the working directory: ArgumentsBuilder splits values on whitespace, which absolute paths may contain. */
    private static String relative(final File file) {
        return new File("").getAbsoluteFile().toPath().relativize(file.getAbsoluteFile().toPath()).toString();
    }
}
