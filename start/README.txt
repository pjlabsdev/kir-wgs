kir-wgs: KIR copy number and alleles from whole-genome sequencing. Research use only.

Start
  macOS    double-click kir-wgs-start.command
           (first time: System Settings > Privacy & Security > "Open Anyway")
  Linux    ./kir-wgs-start.command in a terminal
  Windows  double-click kir-wgs-start.bat

On the first start the IPD-KIR database is downloaded and built (about a minute). Then drag a BAM,
CRAM or FASTQ (R1) into the window. The results go to Downloads/kir-wgs-<sample>:
  <sample>.html          result page, German and English
  <sample>.tsv, .json    copy number and alleles of every KIR gene
  <sample>.report.json   report part for Genome
  <sample>.log.txt       run log

By hand:
  kir-wgs build-db kir.dat ref/kirdb
  kir-wgs ref/kirdb SAMPLE.bam OUT/SAMPLE 8
  kir-wgs ref/kirdb SAMPLE.cram OUT/SAMPLE 8 GRCh38.fa
  kir-wgs ref/kirdb R1.fq.gz R2.fq.gz OUT/SAMPLE 8

Manual: https://github.com/pjlabsdev/kir-wgs/tree/main/docs/manual
IPD-KIR data (CC BY-ND) are not part of this package; they are downloaded and built on your computer.
