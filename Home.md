Welcome to the LGBBMetabarcoding wiki!
### Duplex basecalling
For multiplex kits, first sort by barcode by basecalling simplex reads.
```
raw_files="/path/to/pod5"
mkdir -p 0-Basecall/simplex 0-Basecall/demux 0-Basecall/pod5 0-Basecall/duplex 
dorado basecaller sup $raw_files ---recursive --device cuda:0 --no-trim --output-dir  0-Basecall/simplex/
dorado demux --kit-name SQK-NBD114-96 --output-dir 0-Basecall/demux --emit-summary 0-Basecall/simplex/*.bam
```
For each barcode, filter the original pod5 files and basecall duplex reads.
```
seq_kit="SQK-NBD114-96"
for file in $(ls 0-Basecall/demux/ | grep ".bam")
do
  barcode=$(echo $file | grep -oP 'barcode\d+')
  samtools view -h 0-Basecall_simplex/demux/file | cut -f1 | grep -v "@" > 0-Basecall/pod5/$barcode.readids
  pod5 filter --recursive $raw_files -i 0-Basecall/pod5/$barcode.readids --threads 4 --missing-ok --duplicate-ok --output 0-Basecall/pod5/$barcode.pod5
  dorado duplex sup --device cuda:0 0-Basecall/pod5/$barcode.pod5 > 0-Basecall/duplex/$barcode.untrimmed.bam
  dorado trim --threads 4 --sequencing kit $seq_kit > 0-Basecall/duplex/$barcode.duplex.bam
  samtools view -@ 4 -O fastq -d dx:1 0-Basecall/duplex/$barcode.duplex.bam | pigz -9 > 0-Basecall/duplex/$barcode.duplex.fastq.gz
  samtools view -@ 4 -O fastq -d dx:0 0-Basecall/duplex/$barcode.duplex.bam | pigz -9 > 0-Basecall/duplex/$barcode.simplex.fastq.gz
done
```
Convert bam files to fastq
```
bedtools bamtofastq -i ${date}_${raw_files_pod5%.pod5}_sorted.bam -fq ${date}_${raw_files_pod5%.pod5}_sorted.fastq
```
### Step 2: Quality control
Do the following for each sample. Can be done iterating through a sample list, for example.
```
ls *.fastq | sed 's/.fastq//' > sample_list.txt
while read sample; do some_command ${sample}.fastq > ${sample}_processed.fastq; done < sample_list.txt
```
Get statistics before anything:
```
seqkit stats --all --tabular *.fastq > ${date}_stats_all.txt
```
Remove duplicates (by name first, reads duplicated for some reason), and then by sequence (exact clones).
```
seqkit rmdup --by-name $sample.fastq > ${sample}_rmdup.fastq
seqkit rmdup --by-seq ${sample}_rmdup.fastq -d ${sample}_duplicate_seqs.fastq -D ${sample}_duplicate_counts.txt -o ${sample}_rmdup2.fastq
```
Get statistics after deduplication:
```
seqkit stats --all --tabular *_rmdup2.fastq > ${date}_stats_rmdup.txt
```
Remove very short (length < 100) and poor-quality (q < 7) reads.
```
seqkit seq -m 100 -Q7 ${sample}_rmdup2.fastq > ${sample}_rmdup2_l100_q7.fastq
```
Get statistics after quality control:
```
seqkit stats --all --tabular *_rmdup2_l100_q7.fastq > ${date}_stats_rmdup_l100_q7.txt
```
Change lecture names for easier downstream interpretation.
```
seqkit fx2tab ${sample}_rmdup2_l100_q7.fastq | awk -v sample}="$sample" '{print sample "_" NR "\t" $0}' | cut -f1,3,4 | seqkit tab2fx > ${sample}_rmdup2_l100_q7_names.fastq
```