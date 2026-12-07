package org.broadinstitute.hellbender.utils.pairhmm;

import htsjdk.variant.variantcontext.Allele;
import org.broadinstitute.gatk.nativebindings.pairhmm.PairHMMNativeArguments;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;
import org.testng.Assert;
import org.testng.SkipException;
import org.testng.annotations.Test;
import picard.util.BasicInputParser;

import java.io.FileInputStream;
import java.io.FileNotFoundException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

public final class VectorPairHMMUnitTest extends GATKBaseTest {

    private static final String pairHMMTestData = publicTestDir + "pairhmm-testdata.txt";

    // This method originally used a DataProvider to individually test each available implementation,
    // but was refactored to avoid resultant intermittent failures
    // (possibly caused by concurrency issues when loading libraries;
    // see https://github.com/broadinstitute/gatk/pull/5026#issuecomment-607596205).
    @Test
    public void testLikelihoodsFromHaplotypesForAvailableImplementations() {
        final PairHMMNativeArguments args = new PairHMMNativeArguments();
        args.useDoublePrecision = false;
        args.maxNumberOfThreads = 1;

        // Skip this test on Java 11. Re-enable when https://github.com/broadinstitute/gatk/issues/6649 is fixed.
        final String jvmVersionString = System.getProperty("java.version");
        if (jvmVersionString.startsWith("1.11")) {
            throw new SkipException("testLikelihoodsFromHaplotypesForAvailableImplementations on Java 11");
        }

        for (final VectorLoglessPairHMM.Implementation imp : VectorLoglessPairHMM.Implementation.values()) {
            PairHMM hmm;
            try {
                hmm = new VectorLoglessPairHMM(imp, args);
                //hmm.doNotUseTristateCorrection();
            } catch (final UserException.HardwareFeatureException e ) {
                logger.warn(String.format("PairHMM implementation %s not available, skipping test...", imp.name()));
                continue;
            }

            BasicInputParser parser = null;
            try {
                parser = new BasicInputParser(true, new FileInputStream(pairHMMTestData));
            } catch (final FileNotFoundException e) {
                Assert.fail("PairHMM test data not found : " + pairHMMTestData);
            }

            while (parser.hasNext()) {
                final String[] tokens = parser.next();

                final Haplotype hap = new Haplotype(tokens[0].getBytes(), true);

                final byte[] bases = tokens[1].getBytes();
                final byte[] baseQuals = normalize(tokens[2].getBytes(), 6);
                final byte[] insertionQuals = normalize(tokens[3].getBytes());
                final byte[] deletionQuals = normalize(tokens[4].getBytes());
                final byte[] gcp = normalize(tokens[5].getBytes());
                final double expectedResult = Double.parseDouble(tokens[6]);

                final int readLength = bases.length;
                final GATKRead read = ArtificialReadUtils.createArtificialRead(bases, baseQuals, readLength + "M");
                ReadUtils.setInsertionBaseQualities(read, insertionQuals);
                ReadUtils.setDeletionBaseQualities(read, deletionQuals);

                final PairHMMInputScoreImputator inputScoreImputator = (r_) ->
                    new PairHMMInputScoreImputation() {

                        @Override
                        public byte[] delOpenPenalties() {
                            return deletionQuals;
                        }

                        @Override
                        public byte[] insOpenPenalties() {
                            return insertionQuals;
                        }

                        @Override
                        public byte[] gapContinuationPenalties() {
                            return gcp;
                        }
                    };

                hmm.initialize(Collections.singletonList(hap), null, 0, 0);
                hmm.computeLog10Likelihoods(matrix(Collections.singletonList(hap)), Collections.singletonList(read), inputScoreImputator);

                final double[] la = hmm.getLogLikelihoodArray();

                Assert.assertEquals(la[0], expectedResult, 1e-5,
                        String.format("Likelihood not in expected range for PairHMM implementation: %s.", imp.name()));
            }

            hmm.close();
        }
    }

    /**
     * The Rust PairHMM is LOGLESS_CACHING's arithmetic in Rust: every likelihood of the test data must have the same bits,
     * with all reads against all haplotypes in one call.
     */
    @Test
    public void testRustLikelihoodsAreBitIdenticalToLoglessCaching() throws FileNotFoundException {
        final PairHMMNativeArguments args = new PairHMMNativeArguments();
        args.maxNumberOfThreads = 1;
        final PairHMM rust;
        try {
            rust = new VectorLoglessPairHMM(VectorLoglessPairHMM.Implementation.RUST, args);
        } catch (final UserException.HardwareFeatureException e) {
            throw new SkipException("The Rust PairHMM library is not available on this platform", e);
        }
        final PairHMM java = new LoglessPairHMM();
        final List<Haplotype> haplotypes = new ArrayList<>();
        final List<GATKRead> reads = new ArrayList<>();
        final Map<GATKRead, byte[][]> penalties = new LinkedHashMap<>();
        final BasicInputParser parser = new BasicInputParser(true, new FileInputStream(pairHMMTestData));
        while (parser.hasNext()) {
            final String[] tokens = parser.next();
            final Haplotype hap = new Haplotype(tokens[0].getBytes(), haplotypes.isEmpty());
            final byte[] bases = tokens[1].getBytes();
            final GATKRead read = ArtificialReadUtils.createArtificialRead(bases, normalize(tokens[2].getBytes(), 6), bases.length + "M");
            final byte[] ins = normalize(tokens[3].getBytes());
            final byte[] del = normalize(tokens[4].getBytes());
            ReadUtils.setInsertionBaseQualities(read, ins);
            ReadUtils.setDeletionBaseQualities(read, del);
            penalties.put(read, new byte[][]{ins, del, normalize(tokens[5].getBytes())});
            if (!haplotypes.contains(hap)) {
                haplotypes.add(hap);
            }
            reads.add(read);
        }
        final PairHMMInputScoreImputator imputator = read -> new PairHMMInputScoreImputation() {
            @Override public byte[] delOpenPenalties() { return penalties.get(read)[1]; }
            @Override public byte[] insOpenPenalties() { return penalties.get(read)[0]; }
            @Override public byte[] gapContinuationPenalties() { return penalties.get(read)[2]; }
        };
        final int maxRead = reads.stream().mapToInt(GATKRead::getLength).max().getAsInt();
        final int maxHap = haplotypes.stream().mapToInt(Haplotype::length).max().getAsInt();
        final Map<String, List<GATKRead>> perSample = Collections.singletonMap("sample", reads);
        rust.initialize(haplotypes, perSample, maxRead, maxHap);
        java.initialize(haplotypes, perSample, maxRead, maxHap);
        final double[][] rustValues = new double[haplotypes.size()][reads.size()];
        final double[][] javaValues = new double[haplotypes.size()][reads.size()];
        rust.computeLog10Likelihoods(matrix(haplotypes, reads, rustValues), reads, imputator);
        java.computeLog10Likelihoods(matrix(haplotypes, reads, javaValues), reads, imputator);
        for (int h = 0; h < haplotypes.size(); h++) {
            for (int r = 0; r < reads.size(); r++) {
                Assert.assertEquals(Double.doubleToRawLongBits(rustValues[h][r]), Double.doubleToRawLongBits(javaValues[h][r]),
                        "haplotype " + h + ", read " + r + ": " + rustValues[h][r] + " != " + javaValues[h][r]);
            }
        }
        rust.close();
        java.close();
    }

    /** {@link #matrix(List)} that keeps what is set in {@code values}, for comparing two implementations. */
    @SuppressWarnings("unchecked")
    private LikelihoodMatrix<GATKRead, Haplotype> matrix(final List<Haplotype> haplotypes, final List<GATKRead> reads, final double[][] values) {
        final LikelihoodMatrix<GATKRead, Haplotype> alleles = matrix(haplotypes);
        return (LikelihoodMatrix<GATKRead, Haplotype>) java.lang.reflect.Proxy.newProxyInstance(
                LikelihoodMatrix.class.getClassLoader(), new Class<?>[]{LikelihoodMatrix.class}, (proxy, method, a) -> {
                    switch (method.getName()) {
                        case "set": values[(int) a[0]][(int) a[1]] = (double) a[2]; return null;
                        case "get": return values[(int) a[0]][(int) a[1]];
                        case "evidence": return reads;
                        case "evidenceCount": return reads.size();
                        default:
                            try {
                                return method.invoke(alleles, a);
                            } catch (final java.lang.reflect.InvocationTargetException e) {
                                throw e.getCause();
                            }
                    }
                });
    }

    private static byte[] normalize(byte[] scores) {
        return normalize(scores, 0);
    }

    private static byte[] normalize(byte[] scores, int min) {
        for (int i = 0; i < scores.length; i++) {
            scores[i] -= 33;
            scores[i] = scores[i] < min ? (byte)min : scores[i];
        }
        return scores;
    }

    private LikelihoodMatrix<GATKRead, Haplotype> matrix(final List<Haplotype> haplotypes) {
        return new LikelihoodMatrix<GATKRead, Haplotype>() {
            @Override
            public List<GATKRead> evidence() {
                throw new UnsupportedOperationException();
            }

            @Override
            public List<Haplotype> alleles() {
                return haplotypes;
            }

            @Override
            public void set(int alleleIndex, int evidenceIndex, double value) {
//                throw new UnsupportedOperationException();
            }

            @Override
            public double get(int alleleIndex, int evidenceIndex) {
                throw new UnsupportedOperationException();
            }

            @Override
            public int indexOfAllele(final Allele allele) {
                throw new UnsupportedOperationException();
            }

            @Override
            public int indexOfEvidence(GATKRead evidence) {
                throw new UnsupportedOperationException();
            }

            @Override
            public int numberOfAlleles() {
                return haplotypes.size();
            }

            @Override
            public int evidenceCount() {
                throw new UnsupportedOperationException();
            }

            @Override
            public Haplotype getAllele(int alleleIndex) {
                throw new UnsupportedOperationException();
            }

            @Override
            public GATKRead getEvidence(int evidenceIndex) {
                throw new UnsupportedOperationException();
            }

            @Override
            public void copyAlleleLikelihoods(int alleleIndex, double[] dest, int offset) {
                throw new UnsupportedOperationException();
            }
        };
    }

}
