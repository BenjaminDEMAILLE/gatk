#!/usr/bin/env bash
# gatk-rs CI only: runs BwaSpark, MarkDuplicatesSpark and HaplotypeCallerSpark on a standalone Spark cluster
# (one master, two workers, in containers), each tool once with the Rust kernels and once with the default
# kernels on the same cluster, and compares the decompressed output.
#
# Usage: spark-cluster-check.sh <gatk checkout> <gatk-spark.jar>   (samtools and docker compose on PATH)
set -euo pipefail
W=$(cd "$1" && pwd); JAR=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
OUT="$W/cluster-out"; rm -rf "$OUT"; mkdir -p "$OUT"
COMPOSE="$OUT/spark-compose.yml"
# The large test files, mounted where they really are in case src/test/resources/large is a symlink.
LARGE=$(cd "$W/src/test/resources/large" && pwd -P)
# GATK builds against Spark 3.5.0 for Scala 2.13, which has no official image: Apache's distribution of it,
# mounted over the Spark of a JDK 17 image. SPARK_DIST names an unpacked copy; otherwise it is downloaded and checked.
# A JDK 17 image whose own Spark the mount below replaces.
IMAGE=apache/spark:3.5.10-scala2.12-java17-ubuntu
SPARK_URL=https://archive.apache.org/dist/spark/spark-3.5.0/spark-3.5.0-bin-hadoop3-scala2.13.tgz
if [ -z "${SPARK_DIST:-}" ]; then
  SPARK_DIST="$OUT/spark-3.5.0-bin-hadoop3-scala2.13"
  (cd "$OUT" && curl -sfLO "$SPARK_URL" && curl -sfL "$SPARK_URL.sha512" | shasum -a 512 -c - && tar xzf "$(basename "$SPARK_URL")")
fi
SPARK_DIST=$(cd "$SPARK_DIST" && pwd -P)
VOLUMES="\"$W:$W\", \"$SPARK_DIST:/opt/spark:ro\""; case "$LARGE" in "$W"/*) ;; *) VOLUMES="$VOLUMES, \"$LARGE:$LARGE\"";; esac
WORKER_MEMORY=${WORKER_MEMORY:-3g}; EXECUTOR_MEMORY=${EXECUTOR_MEMORY:-2g}

cat > "$COMPOSE" <<EOF
services:
  master:
    image: $IMAGE
    user: root
    working_dir: /tmp
    hostname: master
    command: /opt/spark/bin/spark-class org.apache.spark.deploy.master.Master
    ports: ["18080:8080"]
    volumes: [$VOLUMES]
  worker1: &worker
    image: $IMAGE
    user: root
    working_dir: /tmp
    command: /opt/spark/bin/spark-class org.apache.spark.deploy.worker.Worker --work-dir /spark-work --cores 2 --memory $WORKER_MEMORY spark://master:7077
    depends_on: [master]
    volumes: [$VOLUMES]
  worker2: *worker
EOF
dc() { docker compose -f "$COMPOSE" -p gatkrs-spark "$@"; }
trap 'dc logs > "$OUT/cluster.log" 2>&1 || true; dc down -t 1 >/dev/null 2>&1 || true' EXIT
dc up -d
for _ in $(seq 60); do
  alive=$(curl -s localhost:18080/json/ | grep -o '"aliveworkers" *: *[0-9]*' | grep -o '[0-9]*$' || true)
  [ "${alive:-0}" = 2 ] && break; sleep 2
done
[ "${alive:-0}" = 2 ] || { echo "the two workers did not register"; exit 1; }

# Runs a GATK Spark tool with its driver in the master container and its executors on the two workers.
cluster() {
  dc exec -T -w "$W" master /opt/spark/bin/spark-submit \
    --master spark://master:7077 --deploy-mode client \
    --conf spark.executor.cores=1 --conf spark.executor.memory="$EXECUTOR_MEMORY" \
    --class org.broadinstitute.hellbender.Main "$JAR" "$@" --spark-master spark://master:7077
}
# The executor logs of every application so far, from both workers.
executor_logs() { for w in worker1 worker2; do dc exec -T "$w" sh -c 'cat /spark-work/*/*/stderr 2>/dev/null' || true; done; }
# Fails unless executors on both workers ran an application.
both_workers_ran() { for w in worker1 worker2; do dc exec -T "$w" sh -c 'ls /spark-work/*/*/stderr >/dev/null 2>&1' || { echo "no executor ran on $w"; exit 1; }; done; }
same_records() { diff <(samtools view "$1") <(samtools view "$2") > /dev/null && echo "identical records: $1 $2" || { echo "records differ: $1 $2"; return 1; }; }

BWA="$W/src/test/resources/org/broadinstitute/hellbender/tools/spark/bwa/BwaSpark"

# BWA-MEM: the Rust aligner on the executors, against the expected output of BwaSparkIntegrationTest and,
# where gatk-bwamem-jni has a library for this platform, against it on the same cluster.
cluster BwaSpark -R "$BWA/ref.fa" -I "$BWA/R.bam" --bwa-mem-index-image "$BWA/ref.fa.img" -O "$OUT/bwa.rust.bam" --use-rust-bwa
both_workers_ran
executor_logs | grep -q "Using the Rust BWA-MEM of gatk-rs-native" || { echo "no executor used the Rust BWA-MEM"; exit 1; }
# bwa.sam was made outside Spark: compare alignments as BwaSparkIntegrationTest does, ignoring record order, tag
# order and the input's read group, which bwa.sam lacks. The strict comparison is the one against gatk-bwamem-jni.
same_alignments() {
  norm() { samtools view "$1" | python3 -c 'import sys
for l in sys.stdin:
    f = l.rstrip("\n").split("\t")
    print("\t".join(f[:11] + sorted(t for t in f[11:] if not t.startswith("RG:"))))' | sort; }
  diff <(norm "$1") <(norm "$2") > /dev/null && echo "same alignments: $1 $2" || { echo "alignments differ: $1 $2"; return 1; }
}
same_alignments "$OUT/bwa.rust.bam" "$BWA/bwa.sam"
if cluster BwaSpark -R "$BWA/ref.fa" -I "$BWA/R.bam" --bwa-mem-index-image "$BWA/ref.fa.img" -O "$OUT/bwa.jni.bam"; then
  same_records "$OUT/bwa.rust.bam" "$OUT/bwa.jni.bam"
else
  echo "gatk-bwamem-jni has no library on $(uname -m): compared with the expected output only"
fi

# BGZF codec: the driver's inflater and deflater (GATK sets them on the driver only, as for GKL).
MD_IN="$LARGE/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.tiny.md.bam"
cluster MarkDuplicatesSpark -I "$MD_IN" -O "$OUT/md.rust.bam" --use-rust-inflater --use-rust-deflater
cluster MarkDuplicatesSpark -I "$MD_IN" -O "$OUT/md.default.bam"
same_records "$OUT/md.rust.bam" "$OUT/md.default.bam"

# PairHMM and Smith-Waterman: RUST must give Java LOGLESS_CACHING + Java Smith-Waterman's calls. RUST never
# falls back: if the library cannot load on an executor, the tool fails.
HC=(-R "$LARGE/human_g1k_v37.20.21.fasta" -I "$LARGE/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam" -L 20:10000000-10100000)
cluster HaplotypeCallerSpark "${HC[@]}" -O "$OUT/hc.rust.vcf" --pair-hmm-implementation RUST --smith-waterman RUST
executor_logs | grep -q "Using the Rust native SmithWaterman implementation" || { echo "no executor used the Rust Smith-Waterman"; exit 1; }
cluster HaplotypeCallerSpark "${HC[@]}" -O "$OUT/hc.java.vcf" --pair-hmm-implementation LOGLESS_CACHING --smith-waterman JAVA
diff <(grep -v '^##' "$OUT/hc.rust.vcf") <(grep -v '^##' "$OUT/hc.java.vcf") > /dev/null || { echo "records differ: hc.rust.vcf hc.java.vcf"; exit 1; }
echo "identical: hc.rust.vcf hc.java.vcf ($(grep -vc '^#' "$OUT/hc.rust.vcf") records)"

# Against the default kernels (GKL AVX where available): reported, not required, since RUST targets the
# double-precision Java bits and GKL's AVX PairHMM works in single precision first.
cluster HaplotypeCallerSpark "${HC[@]}" -O "$OUT/hc.default.vcf"
if diff <(grep -v '^##' "$OUT/hc.rust.vcf") <(grep -v '^##' "$OUT/hc.default.vcf") > "$OUT/hc.rust-vs-default.diff"; then
  echo "identical: hc.rust.vcf hc.default.vcf"
else
  echo "differs from the default kernels: $(grep -c '^<' "$OUT/hc.rust-vs-default.diff") lines (see hc.rust-vs-default.diff)"
fi
echo "cluster check passed"
