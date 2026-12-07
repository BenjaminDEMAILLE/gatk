package org.broadinstitute.hellbender.utils;

import io.github.ipnpbipn.gatkrs.RustNativeLibrary;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.utils.bwa.BwaMemIndex;
import org.broadinstitute.hellbender.utils.fermi.FermiLiteAssembler;

import java.util.ArrayList;
import java.util.List;
import java.util.function.Supplier;

/**
 * Selects the Rust BWA-MEM and fermi-lite of gatk-rs-native in place of gatk-bwamem-jni and
 * gatk-fermilite-jni.
 *
 * Both JNI jars load the native library that the system properties {@code LIBBWA_PATH} and
 * {@code LIBFML_PATH} name, and gatk-rs-native's library exports their JNI functions with the same
 * buffer layouts. Selecting the Rust kernel is therefore setting that property before the first
 * index or assembler is made. A selection is a system property of its own, so that
 * {@link org.broadinstitute.hellbender.engine.spark.SparkContextFactory} can pass it to Spark
 * executors, which apply it where they open an index or make an assembler.
 */
public final class RustNativeKernels {
    private static final Logger logger = LogManager.getLogger(RustNativeKernels.class);

    public static final String BWA_PROPERTY = "gatk.rust.bwa";
    public static final String FERMI_LITE_PROPERTY = "gatk.rust.fermilite";

    private static boolean bwaInstalled;
    private static boolean fermiLiteInstalled;

    private RustNativeKernels() {}

    /** Selects the Rust BWA-MEM in this JVM and in the Spark executors it starts. */
    public static void selectBwa() {
        System.setProperty(BWA_PROPERTY, "true");
        applyBwa();
    }

    /** Selects the Rust fermi-lite in this JVM and in the Spark executors it starts. */
    public static void selectFermiLite() {
        System.setProperty(FERMI_LITE_PROPERTY, "true");
        applyFermiLite();
    }

    /** Installs the Rust BWA-MEM if it is selected; a no-op otherwise. Call before opening an index. */
    public static synchronized void applyBwa() {
        if (!bwaInstalled && Boolean.getBoolean(BWA_PROPERTY)) {
            install("LIBBWA_PATH", "BWA-MEM", BwaMemIndex::getBWAVersion);
            bwaInstalled = true;
        }
    }

    /** Installs the Rust fermi-lite if it is selected; a no-op otherwise. Call before making an assembler. */
    public static synchronized void applyFermiLite() {
        if (!fermiLiteInstalled && Boolean.getBoolean(FERMI_LITE_PROPERTY)) {
            install("LIBFML_PATH", "fermi-lite", FermiLiteAssembler::getFermiLiteVersion);
            fermiLiteInstalled = true;
        }
    }

    /** The {@code -D} options that carry the selections of this JVM to another, empty if none. */
    public static List<String> javaOptions() {
        final List<String> options = new ArrayList<>(2);
        for (final String property : new String[]{BWA_PROPERTY, FERMI_LITE_PROPERTY}) {
            if (Boolean.getBoolean(property)) {
                options.add("-D" + property + "=true");
            }
        }
        return options;
    }

    private static void install(final String libraryProperty, final String kernel, final Supplier<String> version) {
        final String requested;
        try {
            requested = RustNativeLibrary.load().getAbsolutePath();
        } catch (final IllegalStateException e) {
            throw new UserException.HardwareFeatureException("The Rust " + kernel + " of gatk-rs-native cannot be used here: " + e.getMessage());
        }
        if (System.getProperty(libraryProperty) == null) {
            System.setProperty(libraryProperty, requested);
        }
        // The JNI class loads its library once per JVM: if it already did, the property came too late.
        final String loaded = version.get();
        if (!loaded.contains("gatk-native")) {
            throw new UserException.HardwareFeatureException("The Rust " + kernel + " was selected, but this JVM had already loaded "
                    + kernel + " " + loaded + " (" + libraryProperty + "=" + System.getProperty(libraryProperty) + ").");
        }
        logger.info("Using the Rust " + kernel + " of gatk-rs-native: " + loaded);
    }
}
