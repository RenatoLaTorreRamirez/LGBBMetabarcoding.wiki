Welcome to the LGBBMetabarcoding wiki!
## Duplex basecalling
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
  pod5 filter --recursive $raw_files -i 0-Basecall/pod5/$barcode.readids --threads 4 --missing-ok --duplicate-ok --force-overwrite --output 0-Basecall/pod5/$barcode.pod5
  dorado duplex sup --device cuda:0 0-Basecall/pod5/$barcode.pod5 > 0-Basecall/duplex/$barcode.untrimmed.bam
  dorado trim --threads 4 --sequencing kit $seq_kit > 0-Basecall/duplex/$barcode.duplex.bam
  samtools view -@ 4 -O fastq -d dx:1 0-Basecall/duplex/$barcode.duplex.bam | pigz -9 > 0-Basecall/duplex/$barcode.duplex.fastq.gz
  samtools view -@ 4 -O fastq -d dx:0 0-Basecall/duplex/$barcode.duplex.bam | pigz -9 > 0-Basecall/duplex/$barcode.simplex.fastq.gz
done
```
## Primer trimming
Do the following for each sample. Can be done iterating through a sample list, for example.
Modify the linked adapters to forward...reverseRevComp or reverse...forwardsRevComp. Also, overlap to 50% the primer length. Min and max lengths should be +- 50 to 100 bp the expected amplicon length. Overlap for 16S = 6
```
cutadapt --adapter "ATCACRACCATCATYAAYATRAARCC;min_overlap=7...TGRTTYTTYGGCCACCCAGAAGTCTA;min_overlap=7" --error-rate 0.1 --times 2--action trim --minimum-length 100 --maximum-length 500 --cores 10 --output trimmed1.fastq --info-file trimmed1.info reads.fastq

cutadapt --adapter "GGYTTYATRTTRATGATGGTYGTGAT;min_overlap=7...TAGACTTCTGGGTGGCCRAARAAYCA;min_overlap=7" --error-rate 0.1 --revcom --times 2--action trim --minimum-length 100 --maximum-length 500 --cores 10 --untrimmed-output untrimmed2.fastq --output trimmed2.fastq --info-file trimmed2.info trimmed1.fastq
```
## Quality control
Do the following for each sample. Can be done iterating through a sample list, for example.
```
NanoPlot
seqkit stats --all trimmed.fastq > trimmed.stats
seqkit seq --min-qual 9 trimmed.fastq > trimmed_q9.fastq
seqkit stats --all > trimmed_q9.stats
```
## Merge samples
```
cat *.fastq > Merged_trimmed_q9.fastq
NanoPlot
seqkit stats --all Merged_trimmed_q9.fastq
seqkit rmdup Merged_trimmed_q9.fastq > Merged_trimmed_q9_dedup.fastq
seqkit stats --all Merged_trimmed_q9_dedup.fastq
```
## Cluster reads from all samples
```
vsearch --cluster_fast Merged_trimmed_q9_dedup.fastq --id 0.9 --strand both --threads 20 --clusters COIvsearch/cluster --centroids COIcluster_vsearch_centroids.fasta

for file in vsearch/vsearch*; do a=$(echo $file | cut -d'/' -f2); b=$(head -n1 $file | sed 's/>//'); c=$(grep -c ">" $file); printf "$a\t$b\t$c\n"; done | tee vsearch_clustdata.txt

sort -k3,3 -rn vsearch_clustdata.txt > vsearch_clustdata_sort.txt

Remove singletons...
```
## Get centroids and the rest of samples for all clusters
```
for i in COIvsearch/cluster*; do seqkit range -r 2:-1 $i -w 0 -o COIvsearch/nocentroid_${i}_nocentroid.fasta; done

for i in COIvsearch/cluster*; do seqkit range -r 1:1 $i -w 0 -o COIvsearch/centroid_${i}_centroid.fasta; done

for i in COIvsearch/cluster*; do seqkit shuffle -s 999 $i 2>/dev/null | seqkit head -n 500 -w 0 -o COIvsearch/subreads_${i}_subreads.fasta; done

find COIvsearch/nocentroid_vsearch/ -type f -name "cluster*_nocentroid_subreads.fasta" | xargs -n1 basename | cut -d'_' -f2 > COIvsearch_clusternames.txt
```
## Medaka polishing
```
while read name
do
  echo "medaka_consensus -d COIvsearch/centroid_vsearch/${name}_centroid.fasta -i COIvsearch/nocentroid_vsearch/${name}_nocentroid_subreads.fasta -b 100 -t 2 -m r1041_e82_400bps_hac_v5.2.0 -o COIvsearch/centroid_vsearch/${name}_centroid_medaka.fasta"; done < cluster_names.txt > medaka_commands.txt

parallel --jobs=18 --bar < medaka_commands.txt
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