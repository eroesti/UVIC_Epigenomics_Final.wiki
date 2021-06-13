

Task 4. EN‐TEx ATAC‐seq data: downstream analyses
=================================================

### Q1: Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq.

#### Start the container
```
sudo docker run -v \$PWD:\$PWD -w \$PWD --rm -it dgarrimar/epigenomics_course
```
#### Directories and github cloning were previously prepared to store the results of the analysis
```
git clone https://github.com/bborsari/epigenomics_uvic
cd epigenomics_uvic
```
#### Move to folder ATAC-seq
It contains only a txt file saying to store the results here.
 
#### Organize the folders
```
mkdir analysis | cd analysis

mkdir data/bigBed.files data/bigWig.files
```
#### Find the experiments and download files from ENCODE

Same donor as for the ChIP-seq analysis (identifier: ENCDO451RUA) but for now ATAC-seq from stomach and sigmoid colon
1. Go to [ENCODE](https://www.encodeproject.org/)
2. Select data > Collection > ENTEx
3. Select ENCDO451RUA
4. View all the experiment (328)
5. Narrow the reserch by : assay-DNA accessibility, assay title - ATAC-seq, status - released, Assembly: GRCh38, Biosample: stomach and sigmoid colon

| Only 2 results showing, 1 for the stomach, one for the colon

6. Hit the download and copy the 2 first lines
!!! Be sure to be inside the container, otherwise you will get an error for the download:
```
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&status=submitted&status=in+progress&assembly=GRCh38&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_slims=DNA+accessibility&assay_title=ATAC-seq"
```
#### The metadata.tsv are now in the folder ATAC-seq
```
metadata.tsv \| wc -l  #we have 10 files
```

### Q2: Retrieve from a newly generated metadata file (downloaded above) ATAC-seq peaks for stomach and sigmoid colon.
#### Download peak calling and fold-change signal files (be in the ATAC-seq folder)
#### Get the bigBed peak calling files
```
grep -F “bigBed_narrow” metadata.tsv |
grep -F "pseudoreplicated_peaks" |
grep -F "GRCh38" |       #by checking the size with wc -l there are only 2 selected (ENCFF762IFP	UBERON:0000945 and  ENCFF287UHP	UBERON:0001159)
awk 'BEGIN{FS=OFS="\t"}{print $1, $10, $22}' |
sort -k2,2 -k1,1r |
sort -k2,2 -u > analysis/bigBed.peaks.ids.txt
```
#### Check if the file is present and go back to ATAC-seq folder to download the files:
```
mv bigBed.peaks.ids.txt data/bigBed.files # now the txt is in analysis/data/bigBed.files
```
```
cut -f1 analysis/data/biBed.files/bigBed.peaks.ids.txt |
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed";
done
```
| The files are actually in the folder ATAC-seq/data/bigBed.files
#### Check the integrity of the downloaded files using md5sum command
```
../bin/selectRows.sh <(cut -f1 ATAC-seq/analysis/data/bigBed.files/"$file_type"ATAC*.txt) metadata.tsv |
cut -f1,45 > data/"$file_type".files/md5sum.txt cat data/"$file_type".files/md5sum.txt |
while read filename original_md5sum; do md5sum data/"$file_type".files/"$filename"."$file_type" |
awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' |
done > tmp mv tmp data/"$file_type".files/md5sum.txt awk '$2!=$3' data/"$file_type".files/md5sum.txt done
```

### Q3: For each tissue, run an intersect using BEDTools for:
### - the nr of peaks that intersect the promoter regions
### - the nr of peaks that fall outside gene coordinates (whole gene body)

#### First create an annotation file to get the coordinates of the promoter and the gene body (files exist already in the script [here](https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/gencode.v24.protein.coding.non.redundant.TSS.bed)).

#### Create a new folder annotation
```
mkdir annotation
```
#### Download manually the gencode.v24.protein.coding.non.redundant.TSS.bed file and move it to the annotation folder
```
mv gencode.v24.protein.coding.non.redundant.TSS.bed /home/me/epigenomics_uvic/ATAC-seq/annotation/
```
#### Next, convert bigBed files of bigBed_narrow peaks to BED files:
The bigBed files are in epigenomics_uvic/ATAC-seq/analysis/data/bigBed.files as is the txt file.
```
cut -f1 analysis/data/bigBed.files/bigBed.peaks.ids.txt |while read filename; do   bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed; done
```
| I get an error and I don't understand how to overcome this!
In the next steps I would have done:
#### Run the intercept using `bedtools intersect`:
```
cat analysis/bigBed.peaks.ids.txt |
while read filename tissue; do bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -u |
cut -f7 | sort -u > analysis/genes.peaks."$tissue".txt done
```
#### * For the nr of peaks that intersect the promoter regions
```
cat genes.peaks.stomach.txt | wc -l
cat genes.peaks.sigmoid_colon.txt | wc -l
```

#### * For the nr of peaks that fall outside gene coordinates (whole gene body)
#### Take the complete gencode.v24.primary_assembly.annotation file (download it from [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#21-which-gencode-version-do-i-need)
#### Move it to annotation folder and uncompress it
```
mv gencode.v24.primary_assembly.annotation.gtf.gz /home/me/Epiepigenomics_uvic/ATAC-seq/annotation
cd /home/me/Epiepigenomics_uvic/ATAC-seq
gunzip annotation/gencode.v24.primary_assembly.annotation.gtf.gz
```
#### Retrieve the gene body coordinates
```
awk '$3=="gene"' annotation/gencode.v24.primary_assembly.annotation.gtf |\
grep -F "protein_coding" |\
cut -d ";" -f1 |\
awk 'BEGIN{OFS="\t"}{print $1, $4, $5, $10, 0, $7, $10}' |\
sed 's/\"//g' |\
awk 'BEGIN{FS=OFS="\t"}$1!="chrM"{$2=($2-1); print $0}' > annotation/gencode.v24.protein.coding.gene_body.bed
```
#### Analyse peak outside gene coordinates:
```
cat analysis/data/bigBed.files/bigBed.peaks.ids.txt |\
while read filename tissue; do bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.gene_body.bed -v |\
sort > analysis/genes.with.peaks."$tissue".outside_genes.txt
```
#### Get the number of peaks outside the gene bodies
```
cat genes.with.peaks.stomach.outside_genes.txt | wc -l
cat genes.with.peaks.sigmoid_colon.outside_genes.txt | wc -l
```

 

 
