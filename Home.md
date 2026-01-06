Welcome to the LGBBMetabarcoding wiki!
## Simplex basecalling
For multiplex kits, first sort by barcode by basecalling **simplex** reads.
```
# Path to raw POD5 files and sequencing kit name
raw_files="/path/to/pod5"
seq_kit="SQK-NBD114-96"

# Create output directories
mkdir -p 0-Basecall/simplex 0-Basecall/demux 0-Basecall/pod5 0-Basecall/duplex 

# Simplex basecalling (no trimming)
dorado basecaller sup $raw_files --recursive --device cuda:0 --no-trim --output-dir  0-Basecall/simplex/

# Demultiplex BAM files by barcode
dorado demux --kit-name $seq_kit --output-dir 0-Basecall/demux --emit-summary 0-Basecall/simplex/*.bam
```
## Duplex basecalling per barcode
For each barcode:
1. Extract read IDs
2. Filter original POD5 files
3. Basecall duplex reads
4. Trim adapters
5. Separate duplex and simplex reads
```
seq_kit="SQK-NBD114-96"
for file in $(ls 0-Basecall/demux/ | grep ".bam")
do
  # Extract barcode name
  barcode=$(echo $file | grep -oP 'barcode\d+')

  # Extract read IDs from demultiplexed BAM
  samtools view -h 0-Basecall/demux/$file | cut -f1 | grep -v "@" > 0-Basecall/pod5/$barcode.readids

  # Filter POD5 files for this barcode
  pod5 filter --recursive $raw_files -i 0-Basecall/pod5/$barcode.readids --threads 4 --missing-ok --duplicate-ok --force-overwrite --output 0-Basecall/pod5/$barcode.pod5

  # Duplex basecalling
  dorado duplex sup --device cuda:0 0-Basecall/pod5/$barcode.pod5 > 0-Basecall/duplex/$barcode.untrimmed.bam

  # Adapter trimming
  dorado trim --threads 4 --sequencing-kit $seq_kit 0-Basecall/duplex/$barcode.untrimmed.bam > 0-Basecall/duplex/$barcode.duplex.bam

  # Export duplex reads
  samtools view -@ 4 -O fastq -d dx:1 0-Basecall/duplex/$barcode.duplex.bam | pigz -9 > 0-Basecall/duplex/$barcode.duplex.fastq.gz

  # Export simplex reads
  samtools view -@ 4 -O fastq -d dx:0 0-Basecall/duplex/$barcode.duplex.bam | pigz -9 > 0-Basecall/duplex/$barcode.simplex.fastq.gz
done
```
## Mapping DNA Control Strand (if used)
```
zcat 0-Basecall/duplex/barcodeXX.duplex.fastq.gz 0-Basecall/duplex/barcodeXX.simplex.fastq.gz > 1-Mapping/barcodeXX.fastq

minimap2 -ax map-ont ONT_DCS.fasta 1-Mapping/barcodeXX.fastq > 1-Mapping/barcodeXX.sam

avg_depth=$(samtools sort -@ 4 -O sam 1-Mapping/barcodeXX.sam | samtools depth - | awk '{s+=$3}END{print s/NR}')
printf "barcodeXX\t$avg_depth\n" >> 1-Mapping/DCS_avg_depths.txt
```
## Primer trimming
Run per sample (can be looped over a sample list.)  

Notes:
* Modify adapters depending on orientation (forward...reverseRevComp / reverse...forwardRevComp).
* Overlap ≈ 50% primer length.
* Length filters should be ±50-100bp from expected amplicon.
```
cd 2-Trimming
cutadapt --adapter "ATCACRACCATCATYAAYATRAARCC;min_overlap=7...TGRTTYTTYGGCCACCCAGAAGTCTA;min_overlap=7" --error-rate 0.1 --times 2 --revcom --action trim --minimum-length 100 --maximum-length 500 --cores 10 --output barcodeXX.trim.fastq --untrimmed-output barcodeXX.untrim.fastq --info-file barcodeXX.trim.info ../1-Mapping/barcodeXX.fastq > barcodeXX.trim.log
```
## Quality control and merge
Run per sample, then merge all samples.
```
cd ../3-QC-merge
# Quality filtering
seqkit seq --min-qual 9 ../2-Trimming/barcodeXX.trim.fastq > barcodeXX.trim.q9.fastq

# Statistics
seqkit stats --all barcodeXX.fastq > barcode.stats
seqkit stats --all barcodeXX.trim.fastq > barcode.trim.stats
seqkit stats --all barcodeXX.trim.q9.fastq > barcode.trim.q9.stats

# Rename reads with barcode prefix
barcode="XX"
seqkit fx2tab barcodeXX.trim.q9.fastq | awk -F"\t" -v barcode="$barcode" '{print "barcode" barcode "_tread" NR "\t" $2 "\t" $3}' | seqkit tab2fx > barcodeXX.trim.q9.name.fastq

# Merge all samples
cat *.trim.q9.name.fastq > merge.trim.q9.name.fastq
seqkit stats --all --tabular merge.trim.q9.name.fastq > merge.trim.q9.name.stats

# QC plots
NanoPlot
```
## Cluster reads from all samples
```
cd ../4-cluster

# Output directories
mkdir -p clusters99 clusters99_singletons clusters99_centroids clusters99_subreads clusters99_medaka

# Clustering
vsearch --cluster_fast ../3-QC-merge/merge.trim.q9.name.fastq --id 0.9 --strand both --threads 20 --clusters clusters99/cluster --centroids merge.centroids.fasta

# Cluster summary
for file in clusters99/cluster*
do
  a=$(echo $file | cut -d'/' -f2)
  b=$(head -n1 $file | sed 's/>//')
  c=$(grep -c ">" $file); printf "$a\t$b\t$c\n"
done > clusters99_data.txt

# Move singletons
while read line
do
  mv clusters99/$line clusters99_singletons/.
done < <(cat clusters99_data.txt | awk -F"\t" '$3 == 1'| cut -f1)

# Sort clusters by size
sort -k3,3 -rn clusters99_data.txt | awk '$3 != 1' > clusters99_data_nosingle_sort.txt

# Extract the centroid name, count reads per barcode in each cluster
while read line
do
  # Extract centroid header (cluster ID)
  a=$(sed -n '1s/^>//p' clusters99_centroids/$line.centroid.fasta)

  # Count reads per barcode in the cluster
  grep ">" clusters99/$line | sed 's/>//' | cut -d'_' -f1 | sort | uniq -c | sort -rn | tr -s ' ' | sed 's/ //' | awk -F" " '{print $2 "\t" $1}' > $line.temp

  # Ensure all samples are present and transpose table
  cut -f1 $line.temp | grep -v -f - sample_names.txt | cat - $line.temp | sort -k1,1 | cut -f2 | sed "1 i $line\n$a" | csvtk -t transpose

  # Cleanup
  rm $line.temp
done < <(cut -f1 clusters99_data_nosingle_sort.txt) > clusters99_data_nosingle_sort_counts.txt
```
## Get centroids and the rest of samples for all clusters
```
# Extract centroid sequences
while read line
do
  nseqs=$(grep -c ">" clusters99/$line)
  let nseqs=nseqs/2+1

  seqkit range -r $nseqs:$nseqs clusters99/$line -w 0 | awk '{if ($0 ~ /^>/) {print $0} else {print toupper($0)}}' > clusters99_centroids/$line.centroid.fasta
done < <(cut -f1 clusters99_data_nosingle_sort_counts.txt)

# Extract subreads (excluding centroid)
while read line
do
  head -n1 clusters99_centroids/$line.centroid.fasta | sed 's/>//' | seqkit grep --by-name -v -f - clusters99/$line | seqkit sample -n 500 | awk '{if ($0 ~ /^>/) {print $0} else {print toupper($0)}}' > clusters99_subreads/$line.subreads.fasta
done < <(cut -f1 clusters99_data_nosingle_sort_counts.txt)
```
## Medaka polishing
```
# Generate medaka commands
while read name
do
  echo "medaka_consensus -d clusters99_centroids/$name.centroid.fasta -i clusters99_subreads/$name.subreads.fasta -b 100 -t 2 -m r1041_e82_400bps_hac_v5.2.0 -o clusters99_medaka/$name"
done < <(cut -f1 clusters99_data_nosingle_sort_counts.txt) > medaka_commands.txt

# Run in parallel
parallel --jobs=10 --bar < medaka_commands.txt # Aprox 45 cores
```
## Chimera detection
```
# Add cluster size to FASTA headers
while read line
do
  clust=$(echo $line | cut -d' ' -f1)
  file=$(echo clusters99_medaka/$clust/consensus.fasta)
  seqname=$(head -n1 $file | sed 's/>//')
  clustsize=$(echo $line | cut -d' ' -f3)

  sed "s/$seqname/$seqname;size=$clustsize/" $file
done < clusters99_data_nosingle_sort_counts.txt > clusters99_medaka_consensus_sortsize.fasta

# Chimera removal
vsearch --uchime_denovo medaka_consensus_sortsize.fasta --nonchimeras medaka_consensus_sortsize_nochimera.fasta
```
## Taxonomic classification
```
cd ../5-blast
# BLAST
blastn -query ../4-cluster/clusters99_medaka_consensus_sortsize_nochimera.fasta -db COInr_Vert_blast -out clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6 -perc_identity 70 -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp" -num_threads 10 -max_hsps 10 -num_alignments 10

# If filtering by coverage
awk '$13 > 70' clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6 | cut -f1-12 > clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6

cd ../6-LCA
# Create taxid map (for custom DBs)
awk 'NF>=2 {print $1 "\t" $2}' COInr_Vert.tsv > COInr_Vert_seqid2taxid.map.tab

# Create BASTA database
basta create_db COInr_Vert_seqid2taxid.map.tab COInr_Vert_seqid2taxid_mapping.db 0 1

# Run BASTA
basta sequence -l 150 -i 90 -b True -p 90 ../5-blast/clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6 clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta COInr_Vert_seqid2taxid
```
## Cluster barcode counts and taxonomic summary
Attach taxonomic classification to barcode counts.
```
while read line
do
  # Extract barcode name
  barcode=$(echo $line | cut -d' ' -f2)

  # Find matching taxonomy
  match=$(grep -w $barcode clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta)

  # Print combined result
  printf "$line\t$match\n"
done < ../4-cluster/clusters99_data_nosingle_sort_counts.txt > clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta.counts

awk 'NF--' clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta.counts | sed 's/ /\t/g' > clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta.counts2

while read line
do
  # Sum counts across samples for this taxon
  a=$(grep -w $line clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta.counts2 | cut -f3-33 | numsum -c)

  # Output summed counts with taxon name
  printf "$a\t$line\n"
done < <(clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta | cut -f2 | sort | uniq) > clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta.counts2.taxa
```
## For singleton
```
cd ../4-cluster
for file in $(ls clusters99_singletons/)
do
  cat clusters99_singletons/$file >> clusters99_singletons.fasta
done

for file in $(ls clusters99_singletons/)
do
 a=$(sed -n '1s/^>//p' clusters99_singletons/$file)
 b=$(echo $a | cut -d'_' -f1)
 echo $b | grep -v -f - ../sample_names.txt | sed "1 i $b\t1" | sort -k1,1 | cut -f2 | csvtk -t transpose | sed "s/^/$file\t$a\t/"
done < <(grep ">" clusters99_singletons.fasta | sed 's/>//') > clusters99_singletons_counts.txt

cd ../5-blast
blastn -query ../4-cluster/clusters99_singletons.fasta -db COInr_Vert_blast -out clusters99_singletons.fasta_COInr_Vert_blast_0070_10aln.blastn6 -perc_identity 70 -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp" -num_threads 10 -max_hsps 10 -num_alignments 10

awk '$13 > 70' clusters99_singletons.fasta_COInr_Vert_blast_0070_10aln.blastn6 | cut -f1-12 > clusters99_singletons.fasta_COInr_Vert_blast_7070_10aln.blastn6

cd ../6-LCA
basta sequence -l 150 -i 90 -b True -p 90 ../5-blast/clusters99_singletons.fasta_COInr_Vert_blast_7070_10aln.blastn6 clusters99_singletons.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta COInr_Vert_seqid2taxid

while read line
do
  barcode=$(echo $line | cut -d' ' -f2)
  match=$(grep -w $barcode clusters99_singletons.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta)
  printf "$line\t$match\n"
done < ../4-cluster/clusters99_singletons_counts.txt > clusters99_singletons.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta.counts

awk 'NF--' clusters99_singletons.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta.counts | sed 's/ /\t/g' > clusters99_singletons.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta.counts2

while read line
do
  a=$(grep -w $line clusters99_singletons.fasta_COInr_Vert_blast_0070_10aln.blastn6.basta.counts2 | cut -f3-33 | numsum -c)
  printf "$a\t$line\n"
done < <(clusters99_singletons.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta | cut -f2 | sort | uniq) > clusters99_singletons.fasta_COInr_Vert_blast_7070_10aln.blastn6.basta.counts2.taxa
```