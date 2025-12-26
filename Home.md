Welcome to the LGBBMetabarcoding wiki!
## Duplex basecalling
For multiplex kits, first sort by barcode by basecalling simplex reads.
```
raw_files="/path/to/pod5"
mkdir -p 0-Basecall/simplex 0-Basecall/demux 0-Basecall/pod5 0-Basecall/duplex 
dorado basecaller sup $raw_files --recursive --device cuda:0 --no-trim --output-dir  0-Basecall/simplex/
dorado demux --kit-name SQK-NBD114-96 --output-dir 0-Basecall/demux --emit-summary 0-Basecall/simplex/*.bam
```
For each barcode, filter the original pod5 files and basecall duplex reads.
```
seq_kit="SQK-NBD114-96"
for file in $(ls 0-Basecall/demux/ | grep ".bam")
do
  barcode=$(echo $file | grep -oP 'barcode\d+')
  samtools view -h 0-Basecall/demux/$file | cut -f1 | grep -v "@" > 0-Basecall/pod5/$barcode.readids
  pod5 filter --recursive $raw_files -i 0-Basecall/pod5/$barcode.readids --threads 4 --missing-ok --duplicate-ok --force-overwrite --output 0-Basecall/pod5/$barcode.pod5
  dorado duplex sup --device cuda:0 0-Basecall/pod5/$barcode.pod5 > 0-Basecall/duplex/$barcode.untrimmed.bam
  dorado trim --threads 4 --sequencing-kit $seq_kit 0-Basecall/duplex/$barcode.untrimmed.bam > 0-Basecall/duplex/$barcode.duplex.bam
  samtools view -@ 4 -O fastq -d dx:1 0-Basecall/duplex/$barcode.duplex.bam | pigz -9 > 0-Basecall/duplex/$barcode.duplex.fastq.gz
  samtools view -@ 4 -O fastq -d dx:0 0-Basecall/duplex/$barcode.duplex.bam | pigz -9 > 0-Basecall/duplex/$barcode.simplex.fastq.gz
done
```
## Primer trimming
Do the following for each sample. Can be done iterating through a sample list, for example.
Modify the linked adapters to forward...reverseRevComp or reverse...forwardsRevComp. Also, overlap to 50% the primer length. Min and max lengths should be +- 50 to 100 bp the expected amplicon length. Overlap for 16S = 6
```
cutadapt --adapter "ATCACRACCATCATYAAYATRAARCC;min_overlap=7...TGRTTYTTYGGCCACCCAGAAGTCTA;min_overlap=7" --error-rate 0.1 --times 2 --revcom --action trim --minimum-length 100 --maximum-length 500 --cores 10 --output barcodeXX.trim.fastq --untrimmed-output barcodeXX.untrim.fastq --info-file barcodeXX.trim.info barcodeXX.fastq > barcodeXX.trim.log
```
## Quality control and merge
Do the following for each sample. Can be done iterating through a sample list, for example.
```
seqkit seq --min-qual 9 barcodeXX.trim.fastq > barcodeXX.trim.q9.fastq
seqkit stats --all barcodeXX.fastq > barcode.stats
seqkit stats --all barcodeXX.trim.fastq > barcode.trim.stats
seqkit stats --all barcodeXX.trim.q9.fastq > barcode.trim.q9.stats
barcode="XX"; seqkit fx2tab barcodeXX.trim.q9.fastq | awk -F"\t" -v barcode="$barcode" '{print "barcode" barcode "_tread" NR "\t" $2 "\t" $3}' | seqkit tab2fx > barcodeXX.trim.q9.name.fastq
cat *.trim.q9.name.fastq > merge.trim.q9.name.fastq
NanoPlot
```
## Cluster reads from all samples
```
mkdir -p clusters99 clusters99_singletons clusters99_centroids

vsearch --cluster_fast merge.trim.q9.name.fastq --id 0.9 --strand both --threads 20 --clusters clusters99/cluster --centroids merge.centroids.fasta

for file in clusters99/cluster*; do a=$(echo $file | cut -d'/' -f2); b=$(head -n1 $file | sed 's/>//'); c=$(grep -c ">" $file); printf "$a\t$b\t$c\n"; done > clusters99_data.txt

while read line; do mv clusters99/$line clusters99_singletons/.; done < <(cat clusters99_data.txt | awk -F"\t" '$3 == 1'| cut -f1)

sort -k3,3 -rn clusters99_data.txt | awk '$3 != 1' > clusters99_data_nosingle_sort.txt
```
## Get centroids and the rest of samples for all clusters
```
while read line
do
  nseqs=$(grep -c ">" clusters99/$line)
  let nseqs=nseqs/2+1; seqkit range -r $nseqs:$nseqs clusters99/$line -w 0 | awk '{if ($0 ~ /^>/) {print $0} else {print toupper($0)}}' > clusters99_centroids/$line.centroid.fasta
done < <(cut -f1 clusters99_data_nosingle_sort.txt)

while read line
do
  head -n1 clusters99_centroids/$line.centroid.fasta | sed 's/>//' | seqkit grep --by-name -v -f - clusters99/$line | seqkit sample -n 500 | awk '{if ($0 ~ /^>/) {print $0} else {print toupper($0)}}' > clusters99_subreads/$line.subreads.fasta
done < <(cut -f1 clusters99_data_nosingle_sort.txt)
```
## Medaka polishing
```
while read name
do
  echo "medaka_consensus -d clusters99_centroids/$name.centroid.fasta -i clusters99_subreads/$name.subreads.fasta -b 100 -t 2 -m r1041_e82_400bps_hac_v5.2.0 -o clusters99_medaka/$name"
done < <(cut -f1 clusters99_data_nosingle_sort.txt) > medaka_commands.txt

parallel --jobs=10 --bar < medaka_commands.txt
```
## Chimera detection
```
while read line
do
  file=$(echo $line | cut -d' ' -f1)
  seqname=$(echo $line | cut -d' ' -f2)
  clustsize=$(echo $line | cut -d' ' -f3)
  sed "s/$seqname/$seqname;size=$clustsize/" vsearch/centroid_vsearch/${file}_centroid_medaka.fasta/consensus.fasta
done < vsearch_clustdata_sort.txt | tee medaka_consensus_sortsize.fasta

vsearch --uchime_denovo medaka_consensus_sortsize.fasta --nonchimeras medaka_consensus_sortsize_nochimera.fasta
```
## Taxonomic classification
```
blastn -query clusters99_medaka_consensus_sortsize_nochimera.fasta -db COInr_Vert_blast -out clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6 -perc_identity 70 -outfmt 6 -num_threads 10 -max_hsps 10 -num_alignments 10

awk 'NF>=2 {print $1 "\t" $2}' COInr_Vert.tsv > COInr_Vert_seqid2taxid.map.tab

basta create_db COInr_Vert_seqid2taxid.map.tab COInr_Vert_seqid2taxid_mapping.db 0 1

basta sequence -l 150 -i 90 -b True -p 90 clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6 clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6.basta COInr_Vert_seqid2taxid

while read line
  do a=$(sed -n '1s/^>//p' clusters99_centroids/$line.centroid.fasta)
  grep ">" clusters99/$line | sed 's/>//' | cut -d'_' -f1 | sort | uniq -c | sort -rn | tr -s ' ' | sed 's/ //' | awk -F" " '{print $2 "\t" $1}' > $line.temp
  cut -f1 $line.temp | grep -v -f - sample_names.txt | cat - $line.temp | sort -k1,1 | cut -f2 | sed "1 i $a" | csvtk -t transpose
  rm $line.temp
done < <(cut -f1 clusters99_data_nosingle_sort.txt) > clusters99_data_nosingle_sort_barcodecounts.txt

while read line
  do barcode=$(echo $line | cut -d' ' -f2)
  match=$(grep -w $barcode clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6.basta)
  printf "$line\t$match\n"
done < 4-cluster/clusters99_data_nosingle_sort_counts.txt > clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6.basta.counts

while read line
do
  a=$(grep -w $line clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6.basta.counts2 | cut -f3-33 | numsum -c)
  printf "$a\t$line\n"; done < <(clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6.basta | cut -f2 | sort | uniq) > clusters99_medaka_consensus_sortsize_nochimera.fasta_COInr_Vert_blast_0070_10aln.blastn6.basta.counts.taxa
```
