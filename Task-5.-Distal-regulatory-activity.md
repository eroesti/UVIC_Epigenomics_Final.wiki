
Task 5. Distal regulatory activity
=================================================

### Q1: Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results.
```
cd epigenomics_uvic
mkdir regulatory_elements
```
### Q2: Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1. From your starting catalogue of open regions in each tissue, select those that overlap peaks of `H3K27ac` AND `H3K4me1` in the corresponding tissue. You will get a list of candidate distal regulatory elements for each tissue. How many are they?
#### Parse the metadata file to retrieve the corresponding IDs for for H3K27ac AND H3K4me1 from the ChIP-seq folder:
```
mkdir analysis
```
```
grep -F H3K27ac ../ChIP-seq/metadata.tsv | grep -F "bigBed_narrowPeak" | grep -F "pseudoreplicated_peaks" | grep -F "GRCh38" | awk 'BEGIN{FS=OFS="\t"}{print $1,$10,$22}' | sort -k2,2 -k1,1r | sort -k2,2 -u > analysis/bigBed.peaks.H3K27ac.txt

grep -F H3K4me1 ../ChIP-seq/metadata.tsv | grep -F "bigBed_narrowPeak" | grep -F "pseudoreplicated_peaks" | grep -F "GRCh38" | awk 'BEGIN{FS=OFS="\t"}{print $1,$10,$22}' | sort -k2,2 -k1,1r | sort -k2,2 -u > analysis/bigBed.peaks.H3K4me1.txt
```
#### Download the files in the `bigBed.files` folder
Create the folders first
```
mkdir data2 | cd data2
mkdir bigBed.files
mkdir bed.files
```
And download the data
```
cut -f1 analysis/bigBed.peaks.H3K27ac.txt |
while read filename; do wget -P data2/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed" done

cut -f1 analysis/bigBed.peaks.H3K4me1.txt |
while read filename; do wget -P data2/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed" done
```
#### Convert the bigBed files to Bed files
```
cut -f1 analysis/bigBed.peaks.H3K27ac.txt |
while read filename; do bigBedToBed data2/bigBed.files/"$filename".bigBed data2/bed.files/"$filename".H3K27ac.bed done

cut -f1 analysis/bigBed.peaks.H3K4me1.txt |
while read filename; do bigBedToBed data2/bigBed.files/"$filename".bigBed data2/bed.files/"$filename".H3K4me1.bed done
```
#### Run the `bedtools` command to get the 
