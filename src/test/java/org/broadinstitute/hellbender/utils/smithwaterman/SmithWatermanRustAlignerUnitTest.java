package org.broadinstitute.hellbender.utils.smithwaterman;

import org.broadinstitute.hellbender.exceptions.UserException;
import org.testng.SkipException;

/**
 * Runs every alignment of {@link SmithWatermanAlignerAbstractUnitTest} through the Rust aligner of gatk-rs-native.
 */
public class SmithWatermanRustAlignerUnitTest extends SmithWatermanAlignerAbstractUnitTest {
    @Override
    protected SmithWatermanAligner getAligner() {
        try {
            return SmithWatermanAligner.getAligner(SmithWatermanAligner.Implementation.RUST);
        } catch (final UserException.HardwareFeatureException e) {
            throw new SkipException("The Rust SmithWaterman library is not available on this platform", e);
        }
    }
}
