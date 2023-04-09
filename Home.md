# Set up the environment 

We start running the following docker container:

```
sudo docker run -v /Users/scarbonell/Desktop/Epigenomics:/Users/scarbonell/Desktop/Epigenomics -w /Users/scarbonell/Desktop/Epigenomics --rm -it dgarrimar/epigenomics_course
```
And we prepare directories to store the results of the analyses using the same structure we used for ChIP-seq analysis. For more details see [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.1.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-how-to-navigate-the-portal-and-run-the-chipnf-pipeline#12-prepare-directories-to-store-the-results-of-your-analyses).

# Background and objectives:

**ATAC-Seq**, **A**ssay for **T**ransposase-**A**ccessible **C**hromatin with sequencing, is a popular method for determining chromatin accessibility across the genome. The ATAC-Seq allows us to sequence regions of open chromatin, elucidating how chromatin packaging and other factors may affect gene expression. The method can help identify promoter regions and potential enhancers and silencers. 

The goal of this practice is to identify regulatory regions using ATAC-Seq data. The task is divided into 2 sections:

1. **EN‐TEx ATAC‐seq data analysis:** 

In this section, we will use 2 different tissues (stomach and sigmoid_colon) from EN-TEx donor 2 ATAC-seq data from ENCODE portal to obtain a set of ATAC-seq peaks in these 2 tissues that lie outside gene coordinates.
 
2. **Distal regulatory activity:** 

Next, we will use the ATAC-seq peaks obtained in the previous section to build a catalogue of distal regulatory regions.

# EN‐TEx ATAC‐seq data: downstream analyses

In this section, we will generate the ATAC-seq peaks which correspond to regions of open chromatin, which will allow us to identify regulatory regions. 

Move to ATAC-seq working directory

```
cd ATAC-seq
```

Download ENCODE ATAC-seq metadata from EN-TEx donor 2. To obtain the ATAC-seq ENCODE data we need to generate ATAC-seq peaks we'll follow the same procedure described in [How to navigate the ENCODE portal](https://github.com/bborsari/epigenomics_uvic/wiki/3.1.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-how-to-navigate-the-portal-and-run-the-chipnf-pipeline#21-how-to-navigate-the-encode-portal). And finally we run:

```
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&status=submitted&status=in+progress&assay_slims=DNA+accessibility&assay_title=ATAC-seq&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&type=Experiment"
```

Explore the structure of the metadata file by having a look at the header and with awk find the field we are interested in

```
head -1 metadata.tsv

head -1 metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}'
```

Inside epigenomics_uvic/ATAC-seq create the folders analyses data/bigBed.files to store the data

```
mkdir analyses

mkdir -p data/bigBed.files        #with -p we create the root folder if not present
```

Parse the metadata.tsv file to retrieve bigBed ATAC-seq data: 

```
grep -F ATAC-seq metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" | \
awk 'BEGIN{FS=OFS="\t"}{print , 1, 3}' |        #With awk we select columns: File_accession, Biosample_term_name and Experiment_target\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/bigBed.peaks.ids.txt 
```

with:

```
cat analyses/bigBed.peaks.ids.txt
```

we will get ATAC-seq bigBed ID for sigmoid_colon (ENCFF287UHP) and  stomach (ENCFF762IFP)

With the ID we can download them from ENCODE portal by doing: 

```
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do \
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"; \ 
done
```

Check their integrity by verifying their MD5 hash (digital fingerprint of the file)

```
head -1 metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}' ### MD5 is column 46
```

Check MD5 by doing:

## check duplicate code!

`for file_type in bigBed; do ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,46 > data/"$file_type".files/md5sum.txt; cat data/"$file_type".files/md5sum.txt | while read filename original_md5sum; do md5sum data/"$file_type".files/"$filename"."$file_type" | awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, }'; done > tmp; mv tmp data/"$file_type".files/md5sum.txt;  awk '!=' data/"$file_type".files/md5sum.txt; done`

```
for file_type in bigBed; do\

  # retrieve original MD5 hash from the metadata
  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,46 > data/"$file_type".files/md5sum.txt

  # compute MD5 hash on the downloaded files
  cat data/"$file_type".files/md5sum.txt |\
  while read filename original_md5sum; do\
    md5sum data/"$file_type".files/"$filename"."$file_type" |\
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, }' 
  done > tmp\ 
  mv tmp data/"$file_type".files/md5sum.txt

  # make sure there are no files for which original and computed MD5 hashes differ
  awk '!=' data/"$file_type".files/md5sum.txt

done
```

We can double-check the files to be sure are correct moving to the bigBed directory and doing

```
cat md5sum.txt
```

And we will obtain:


ENCFF762IFP	f6a97407b6ba4697108e74451fb3eaf4	f6a97407b6ba4697108e74451fb3eaf4
ENCFF287UHP	46f2ae76779da5be7de09b63d5c2ceb9	46f2ae76779da5be7de09b63d5c2ceb9


######

```
mkdir annotation
```

Annotation files needed (GENCODE annotation v24): 
* gencode.v24.protein.coding.non.redundant.TSS.bed (list of promoters, [-2 kb, +2 Kb] from TSS, of protein-coding genes) 
* gencode.v24.protein.coding.gene.body.bed 

Instead of downloading them again we can make a copy from ChIP-seq/annotation and move to the folder ATAC-seq/annotation

```
cp /Users/scarbonell/Desktop/Epigenomics/epigenomics_uvic/ChIP-seq/annotation/{gencode.v24.protein.coding.non.redundant.TSS.bed,gencode.v24.protein.coding.gene.body.bed} /Users/scarbonell/Desktop/Epigenomics/epigenomics_uvic/ATAC-seq/annotation
```

Convert bigBed files of ATAC-seq peaks to BED files with the bigBedToBed command

```
mkdir data/bed.files
```
And then using `bigBedToBed`:

```
cut -f1 analyses/bigBed.peaks.ids.txt |
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```

Now we have the files we can start addressing task questions:

## 1. Report the number of peaks that intersect promoter regions

Retrieve peaks of ATAC-seq at the promoter region in each tissue:

```
mkdir analyses/peaks.analysis
```

```
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do\ 
  bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -u > analyses/peaks.analysis/promoters.with.peaks."$tissue".ATACseq.bed\
done
```

to report the ATAC-seq peaks in the promoter regions we do:

```
wc -l analyses/peaks.analysis/promoters.with.peaks.*.ATACseq.bed
```

And we get:

47871 analyses/peaks.analysis/promoters.with.peaks.sigmoid_colon.ATACseq.bed
44749 analyses/peaks.analysis/promoters.with.peaks.stomach.ATACseq.bed
92620 total


Sumariszing we have: **47871** ATAC-seq peaks in the promoter regions for **Sigmoid Colon** and **44749** for **Stomach** sample.

## 2. the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions).

Combine the 2 bed files:

```
cat annotation/gencode.v24.protein.coding.gene.body.bed annotation/gencode.v24.protein.coding.non.redundant.TSS.bed > gencode.v24.genes-promoters.bed
```

```
cut -f-2 analyses/bigBed.peaks.ids.txt |\
   while read filename tissue; do\
     bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.genes-promoters.bed -v > analyses/peaks.analysis/peaks.outside.genes."$tissue".ATACseq.bed\
done
```

Explore the files and count the number of peaks for each tissue 

```
head analyses/peaks.analysis/peaks.outside.genes.*.ATACseq.bed
```
And to get the number of peaks outside genes:

```
wc -l analyses/peaks.analysis/peaks.outside.genes.*.ATACseq.bed
```
And we get:

35306 analyses/peaks.analysis/peaks.outside.genes.sigmoid_colon.ATACseq.bed
32795 analyses/peaks.analysis/peaks.outside.genes.stomach.ATACseq.bed
68101 total

Sumariszing we have: **35306** ATAC-seq peaks outside genes for **Sigmoid Colon** and **32795** for **Stomach** sample.

# Distal regulatory activity

## 1. Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results. 

Move to folder epigenomics_uvic

```
mkdir regulatory_elements
```

## 2. Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1. From your starting catalogue of open regions in each tissue, select those that overlap peaks of H3K27ac AND H3K4me1 in the corresponding tissue. You will get a list of candidate distal regulatory elements for each tissue. How many are they? 

```
mkdir analyses

mkdir -p data/bigBed.files
```

We download the BigBed peak calling files (H3K27ac AND H3K4me1, bigBed narrow, pseudoreplicated peaks, assembly GRCh38, most recent file for each tissue)

### H3K27ac:

```
grep -F H3K27ac ../ChIP-seq/metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/H3K27ac.bigBed.peaks.ids.txt

cut -f1 analyses/H3K27ac.bigBed.peaks.ids.txt |\
while read filename; do \
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed" \
done
```


### H3K4me1:

```
grep -F H3K4me1 ../ChIP-seq/metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/H3K4me1.bigBed.peaks.ids.txt

cut -f1 analyses/H3K4me1.bigBed.peaks.ids.txt |\
while read filename; do\
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"\
done
```
And with the following command, we get the bidBed peaks ids:

```
cat analyses/*.bigBed.peaks.ids.txt
```

ENCFF872UHN	sigmoid_colon	H3K27ac-human
ENCFF977LBD	stomach	H3K27ac-human
ENCFF724ZOF	sigmoid_colon	H3K4me1-human
ENCFF844XRN	stomach	H3K4me1-human


As we did before check their integrity by verifying their MD5 hash (digital fingerprint of the file)

```
head -1 ../ChIP-seq/metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}' ### MD5 is column 46
```

Check MD5 by doing:

```
for file_type in bigBed; do \
   ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.txt) ../ChIP-seq/metadata.tsv |\
cut -f1,46 > data/"$file_type".files/md5sum.txt; cat data/"$file_type".files/md5sum.txt |\ 
while read filename original_md5sum; do\ 
   md5sum data/"$file_type".files/"$filename"."$file_type" |\ 
awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}'; done > tmp; mv tmp data/"$file_type".files/md5sum.txt;  awk '$2!=$3' data/"$file_type".files/md5sum.txt;\ 
done
```
### duplicate code !!!

```
for file_type in bigBed; do

  # retrieve original MD5 hash from the metadata
  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.txt) ../ChIP-seq/metadata.tsv | cut -f1,46 > data/"$file_type".files/md5sum.txt

  # compute MD5 hash on the downloaded files 
  cat data/"$file_type".files/md5sum.txt |
  while read filename original_md5sum; do 
    md5sum data/"$file_type".files/"$filename"."$file_type" |
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' 
  done > tmp 
  mv tmp data/"$file_type".files/md5sum.txt

  # make sure there are no files for which original and computed MD5 hashes differ
  awk '$2!=$3' data/"$file_type".files/md5sum.txt

done
```

Double check verifying the downloaded data is not corrupted with:

```
cat data/bigBed.files/md5sum.txt
```

And we get:


ENCFF977LBD	be29636550527e36c4755ea036531e75	be29636550527e36c4755ea036531e75
ENCFF844XRN	de679228721fb4055aa1f657c77c21a6	de679228721fb4055aa1f657c77c21a6
ENCFF724ZOF	c87fefbf41de3d291fa1d340a26627f5	c87fefbf41de3d291fa1d340a26627f5
ENCFF872UHN	2207b7b3378df7776e7ecdc2aa1a5de0	2207b7b3378df7776e7ecdc2aa1a5de0


Convert bigBed files of H3K27ac AND H3K4me1 peaks to BED files with the bigBedToBed command

```
mkdir data/bed.files
```

```
cut -f1 analyses/*.bigBed.peaks.ids.txt |
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```

Find the peaks outside the genes (distal regulatory regions) for each Histone mark (H3K27ac AND H3K4me1)

```
mkdir analyses/peaks.analysis
```

### H3K27ac

```
cut -f-2 analyses/H3K27ac.bigBed.peaks.ids.txt |
while read filename tissue; do 
  bedtools intersect -a data/bed.files/"$filename".bed -b ../ATAC-seq/annotation/gencode.v24.genes-promoters.bed -v > analyses/peaks.analysis/regulatory.regions.peaks."$tissue".H3K27ac.bed
done
```


### H3K4me1

```
cut -f-2 analyses/H3K4me1.bigBed.peaks.ids.txt |
while read filename tissue; do 
  bedtools intersect -a data/bed.files/"$filename".bed -b ../ATAC-seq/annotation/gencode.v24.genes-promoters.bed -v > analyses/peaks.analysis/regulatory.regions.peaks."$tissue".H3K4me1.bed
done
```

And we obtain peaks in the regulatory regions by tissue for each histone mark (H3K27ac and H3K4me1)

```
wc -l analyses/peaks.analysis/regulatory.regions.peaks.*.bed
```


14871 analyses/peaks.analysis/regulatory.regions.peaks.sigmoid_colon.H3K27ac.bed
25201 analyses/peaks.analysis/regulatory.regions.peaks.sigmoid_colon.H3K4me1.bed
14502 analyses/peaks.analysis/regulatory.regions.peaks.stomach.H3K27ac.bed
13712 analyses/peaks.analysis/regulatory.regions.peaks.stomach.H3K4me1.bed
68286 total

Now we will merge peaks of 2 histone marks by tissue. 

```
head analyses/peaks.analysis/regulatory.regions.peaks.*.bed 
```

We need to sort unique 

### SIGMOID COLON

```
sort -u analyses/peaks.analysis/regulatory.regions.peaks.sigmoid_colon.H3K27ac.bed analyses/peaks.analysis/regulatory.regions.peaks.sigmoid_colon.H3K4me1.bed > analyses/peaks.analysis/regulatory.regions.peaks.sigmoid_colon.bed
```

### STOMACH

```
sort -u analyses/peaks.analysis/regulatory.regions.peaks.stomach.H3K27ac.bed analyses/peaks.analysis/regulatory.regions.peaks.stomach.H3K4me1.bed > 
analyses/peaks.analysis/regulatory.regions.peaks.stomach.bed 
```

```
wc -l analyses/peaks.analysis/regulatory.regions.peaks.*.bed
```


14871 analyses/peaks.analysis/regulatory.regions.peaks.sigmoid_colon.H3K27ac.bed
25201 analyses/peaks.analysis/regulatory.regions.peaks.sigmoid_colon.H3K4me1.bed
40072 analyses/peaks.analysis/regulatory.regions.peaks.sigmoid_colon.bed
14502 analyses/peaks.analysis/regulatory.regions.peaks.stomach.H3K27ac.bed
13712 analyses/peaks.analysis/regulatory.regions.peaks.stomach.H3K4me1.bed
28214 analyses/peaks.analysis/regulatory.regions.peaks.stomach.bed


Regions marked with ATAC-seq & Histone marks (H3K27ac AND H3K4me1) by tissue:

Remember from ATAC-seq analysis:

```
wc -l ../ATAC-seq/analyses/peaks.analysis/peaks.outside.genes.*.ATACseq.bed
```

35306 ../ATAC-seq/analyses/peaks.analysis/peaks.outside.genes.sigmoid_colon.ATACseq.bed
32795 ../ATAC-seq/analyses/peaks.analysis/peaks.outside.genes.stomach.ATACseq.bed
68101 total



### SIGMOID COLON

```
bedtools intersect -a ../ATAC-seq/analyses/peaks.analysis/peaks.outside.genes.sigmoid_colon.ATACseq.bed -b analyses/peaks.analysis/regulatory.regions.peaks.sigmoid_colon.bed -u > analyses/peaks.analysis/distal.regulatory.elements.sigmoid_colon.bed
```

### STOMACH

```
bedtools intersect -a ../ATAC-seq/analyses/peaks.analysis/peaks.outside.genes.stomach.ATACseq.bed -b analyses/peaks.analysis/regulatory.regions.peaks.stomach.bed -u > analyses/peaks.analysis/distal.regulatory.elements.stomach.bed
```
```
wc -l analyses/peaks.analysis/distal.regulatory.elements.*.bed 
```


21077 analyses/peaks.analysis/distal.regulatory.elements.sigmoid_colon.bed
16172 analyses/peaks.analysis/distal.regulatory.elements.stomach.bed
37249 total


```
head analyses/peaks.analysis/distal.regulatory.elements.*.bed
```

## 3. Focus on regulatory elements that are located on chromosome 1 (hint: to parse a file based on the value of a specific column, have a look at what we did here), and generate a file regulatory.elements.starts.tsv that contains the name of the regulatory region (i.e. the name of the original ATAC-seq peak) and the start (5') coordinate of the region.

### SIGMOID COLON

```
awk 'BEGIN{FS=OFS="\t"} $1=="chr1" {print $4,$2}' analyses/peaks.analysis/distal.regulatory.elements.sigmoid_colon.bed > sigmoid_colon.regulatory.elements.starts.tsv
```

### STOMACH

```
awk 'BEGIN{FS=OFS="\t"} $1=="chr1" {print $4,$2}' analyses/peaks.analysis/distal.regulatory.elements.stomach.bed > stomach.regulatory.elements.starts.tsv
```

```
wc -l analyses/peaks.analysis/*.regulatory.elements.starts.tsv
```


2200 sigmoid_colon.regulatory.elements.starts.tsv
1808 stomach.regulatory.elements.starts.tsv
4008 total


### ALL TOGETHER

```
cat sigmoid_colon.regulatory.elements.starts.tsv stomach.regulatory.elements.starts.tsv > regulatory.elements.starts.tsv

wc -l regulatory.elements.starts.tsv
```

4008 regulatory.elements.starts.tsv (matches with number above)



## 4. Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates that you generated here, prepare a tab-separated file called gene.starts.tsv which will store the name of the gene in the first column, and the start coordinate of the gene on the second column (REMEMBER: for genes located on the minus strand, the start coordinate will be at the 3'). Use the command below as a starting point:

```
wc -l ../ATAC-Seq/annotation/gencode.v24.protein.coding.gene.body.bed 


awk 'BEGIN{FS=OFS="\t"} $1=="chr1" {if ($6=="+"){start=$2} else {start=$3}; print $4, start}' ../ATAC-Seq/annotation/gencode.v24.protein.coding.gene.body.bed | head

awk 'BEGIN{FS=OFS="\t"} $1=="chr1" {if ($6=="+"){start=$2} else {start=$3}; print $4, start}' ../ATAC-Seq/annotation/gencode.v24.protein.coding.gene.body.bed > gene.starts.tsv
```


## 5. Download or copy this python script inside the epigenomics_uvic/bin folder. Have a look at the help page of this script to understand how it works: python ../bin/get.distance.py -h 

This script takes as input two distinct arguments: 1) --input corresponds to the file gene.starts.tsv (i.e. the file you generated in Task #4); 2) --start corresponds to the 5' coordinate of a regulatory element. Complete the python script so that for a given coordinate --start the script returns the closest gene, the start of the gene and the distance of the regulatory element.

```
python ../bin/get.distance.py --input gene.starts.tsv --start 980000
```

ENSG00000187642.9	982093	2093


## 6. For each regulatory element contained in the file regulatory.elements.starts.tsv, retrieve the closest gene and the distance to the closest gene using the python script you created above. Use the command below as a starting point: 


### SIGMOID COLON

```
cat sigmoid_colon.regulatory.elements.starts.tsv | while read element start; do 
   python ../bin/get.distance.py --input gene.starts.tsv --start $start 
done > sigmoid_colon.regulatoryElements.genes.distances.tsv
```

### STOMACH

```
cat stomach.regulatory.elements.starts.tsv | while read element start; do 
   python ../bin/get.distance.py --input gene.starts.tsv --start $start 
done > stomach.regulatoryElements.genes.distances.tsv
```

### ALL

```
cat regulatory.elements.starts.tsv | while read element start; do 
   python ../bin/get.distance.py --input gene.starts.tsv --start $start 
done > regulatoryElements.genes.distances.tsv
```

to check is running we can do:
```
cat regulatory.elements.starts.tsv | while read element start; do
   echo element=$element start=$start
   python ../bin/get.distance.py --input gene.starts.tsv --start $start 
done
```


## 7. Use R to compute the mean and the median of the distances stored in regulatoryElements.genes.distances.tsv

In R

load data:

```
sigmoid_colon.regulatoryElements.genes.distances <- read.delim("~/Desktop/Epigenomics/epigenomics_uvic/regulatory_elements/sigmoid_colon.regulatoryElements.genes.distances.tsv", header=FALSE)

stomach.regulatoryElements.genes.distances <- read.delim("~/Desktop/Epigenomics/epigenomics_uvic/regulatory_elements/stomach.regulatoryElements.genes.distances.tsv", header=FALSE)

regulatoryElements.genes.distances <- read.delim("~/Desktop/Epigenomics/epigenomics_uvic/regulatory_elements/regulatoryElements.genes.distances.tsv", header=FALSE)
```

### SIGMOID COLON

```
mean(sigmoid_colon.regulatoryElements.genes.distances$V3)

[1] 82936.13

median(sigmoid_colon.regulatoryElements.genes.distances$V3)

[1] 39614
```


### STOMACH

```
mean(stomach.regulatoryElements.genes.distances$V3)

[1] 61329.46

median(stomach.regulatoryElements.genes.distances$V3)

[1] 36347
```


### ALL

```
mean(regulatoryElements.genes.distances$V3)

[1] 73189.41

median(regulatoryElements.genes.distances$V3)

[1] 37874.5
```



