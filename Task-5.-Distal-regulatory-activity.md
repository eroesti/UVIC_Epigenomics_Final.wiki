
### Q1: Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results.
```
cd epigenomics_uvic
mkdir regulatory_elements
```
### Q2: Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1. From your starting catalogue of open regions in each tissue, select those that overlap peaks of `H3K27ac` AND `H3K4me1` in the corresponding tissue. You will get a list of candidate distal regulatory elements for each tissue. How many are they?
#### Parse the metadata file to retrieve the corresponding IDs for for H3K27ac AND H3K4me1 from the ChIP-seq folder:
```
grep -F H3K27ac ../ChIP-seq/metadata.tsv | grep -F "bigBed_narrowPeak" | grep -F "pseudoreplicated_peaks" | grep -F "GRCh38" | awk 'BEGIN{FS=OFS="\t"}{print $1,$10,$22}' | sort -k2,2 -k1,1r | sort -k2,2 -u > regulatory_elements/bigBed.peaks.H3K27ac.txt

grep -F H3K4me1 ../ChIP-seq/metadata.tsv | grep -F "bigBed_narrowPeak" | grep -F "pseudoreplicated_peaks" | grep -F "GRCh38" | awk 'BEGIN{FS=OFS="\t"}{print $1,$10,$22}' | sort -k2,2 -k1,1r | sort -k2,2 -u > regulatory_elements/bigBed.peaks.H3K4me1.txt
```
#### Download the files in the `bigBed.files` folder
Create the folders first in regulatory_elements
```
mkdir bigBed.files
mkdir bed.files
```
And download the data
```
cut -f1 regulatory_elements/bigBed.peaks.H3K27ac.txt |
while read filename; do wget -P regulatory_elements/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed" done

cut -f1 regulatory_elements/bigBed.peaks.H3K4me1.txt |
while read filename; do wget -P regulatory_elements/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed" done
```
#### Convert the bigBed files to Bed files
```
cut -f1 regulatory_elements/bigBed.peaks.H3K27ac.txt |
while read filename; do bigBedToBed regulatory_elements/bigBed.files/"$filename".bigBed regulatory_elements/bed.files/"$filename".H3K27ac.bed done

cut -f1 regulatory_elements/bigBed.peaks.H3K4me1.txt |
while read filename; do bigBedToBed regulatory_elements/bigBed.files/"$filename".bigBed regulatory_elements/bed.files/"$filename".H3K4me1.bed done
```
#### Run the `bedtools` command to get the intersect between open regions in the stomach and sigmoidal colon and peaks of H3k27ac and H3K4me1
```
bedtools intersect -a ../ATACseq/analysis/genes.peaks.stomach.outside_genes.txt -b data/bed.files/ENCFF287UHP.bed data/bed.files/ENCFF762IFP.bed -u |
sort -u > analysis/genes.peaks.overlap.stomach.txt

bedtools intersect -a ../ATACseq/analysis/genes.peaks.sigmoid_colon.outside_genes.txt -b data/bed.files/ENCFF287UHP.bed data/bed.files/ENCFF762IFP.bed -u |sort -u > analysis/genes.peaks.overlap.sigmoid_colon.txt

cat genes.peaks.overlap.stomach.txt | wc -l

cat genes.peaks.overlap.sigmoid_colon.txt | wc -l
```
| The list of candidates is given by the command `wc -l`, but somehow I am getting an error and I am trying to think about the following possible commands.

### Q3: Focus on regulatory elements that are located on chromosome 1 and generate a file `regulatory.elements.starts.tsv` that contains the name of the regulatory region (i.e. the name of the original ATAC-seq peak) and the start (5') coordinate of the region.
#### Locate the chromosome information, select with `grep` Chr1
```
grep -F “chr1” regulatory_elements/genes.peaks.overlap.stomach.txt |
awk 'BEGIN{FS=OFS="\t"} {print $4,$2}’ > regulatory_elements/regulatory.elements.chr1.stomach.tsv

grep -F “chr1” regulatory_elements/genes.peaks.overlap.sigmoid_colon.txt |
awk 'BEGIN{FS=OFS="\t"} {print $4,$2}’ > regulatory_elements/regulatory.elements.chr1.sigmoid_colon.tsv
```
Check the length
```
cat regulatory.elements.chr1.stomach.tsv | wc -l
cat regulatory.elements.chr1.sigmoid_colon.tsv | wc -l
```
### Q4: Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates that you generated here, prepare a tab-separated file called gene.starts.tsv which will store the name of the gene in the first column, and the start coordinate of the gene on the second column (REMEMBER: for genes located on the minus strand, the start coordinate will be at the 3'). Use the command below as a starting point:
```
awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}'
```
Select Chr1 in the ChIP-seq annotation `gencode.v24.protein.coding.gene.body.bed`:
```
awk 'BEGIN{FS=OFS="\t"} $1==”chr1” {if ($6=="+"){start=$2} else {start=$3}; print $4, start}' ../ChIP-seq/annotation/gencode.v24.protein.coding.gene.body.bed > regulatory_elements/gene.starts.tsv
```
Get the lenght with `wc -l`
```
wc -l regulatory_elements/gene.starts.tsv    #2047
```
### Q5: Download the [python script](https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/get.distance.py) and move it in the `epigenomics_uvic/bin` folder.

Download manually, check in the Downloads folder and move the script
```
mv get.distance.py /home/me/epigenomics_uvic/bin
```
#### Make sure that the script is working, run the following command:
```
python ../bin/get.distance.py --input gene.starts.tsv --start 980000
```
You should get:
```
ENSG00000187642.9	982093 2093
```

### Q6: For each regulatory element contained in the file `regulatory.elements.starts.tsv`, retrieve the closest gene and the distance to the closest gene using the python script you created above. Use the command below as a starting point:
```
cat regulatory.elements.starts.tsv | while read element start; do 
   python ../bin/get.distance.py ... # to be completed by you; 
done > regulatoryElements.genes.distances.tsv
```
|
| >regulatoryElements.genes.distances.stomach.tsv
| >regulatoryElements.genes.distances.sigmoid_colon.tsv

### Q7: Use R to compute the mean and the median of the distances stored in regulatoryElements.genes.distances.tsv.

#### Open R
```
R
```
#### Load the data using the output of Task 5 as an input
```
stomach = read.table("regulatory_elements/regulatoryElements.genes.distances.stomach.tsv", sep="\t")
sigmoid_colon = read.table("regulatory_elements/regulatoryElements.genes.distances.sigmoid_colon.tsv", sep="\t")
```
#### Compute the mean and the median
```
mean_stomach = mean(stomach)
median_stomach = median(stomach)
mean_colon = mean(sigmoid_colon)
median_colon = median(sigmoid_colon)
```



 


