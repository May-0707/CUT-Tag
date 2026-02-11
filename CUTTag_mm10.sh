#!/bin/bash

## CUT&Tag pipeline
## reference:https://yezhengstat.github.io/CUTTag_tutorial/#II_Data_Pre-processing
## Author(s): Yanmei Yang
## Contact: yang_yanmei@gs.zzu.edu.cn, benyuliu@zzu.edu.cn
## 
## Data: Wed Jan 24 17:57:09 CST 2024
## First version of CUT&Tag pipeline of Liulab.
## Bowtie2 -- delete chrM (samtools) -- MarDupliated filter -- bamCoverage bin 1 CPM -- delete blackListFile -- MACS2

function usage {
	echo -e "usage : CUTTag.bash -w workdir -i ${input} -g genome [-t threads] [-o OUT] [-h]"
	echo -e "Use option -h|--help for more information"
}

function help {
	usage;
	echo 
	echo "Generate QC and Mapping results from rawdata fq input file"
	echo "---------------"
	echo "OPTIONS"
	echo
	echo "   -w|--workdir working direction. The program will jump to the working directory below this"
	echo "   -i|--input rawfastq : raw fastq files , such like SNU449_H3K27ac_1.fq.gz,SNU449_H3K27ac_2.fq.gz"
	echo "   -g|--genome genome reference : such as ~/Data/hg19/hg19 or /home/LiuLab/may/Data/mm10/mm10chr"
	echo "   -t|--threads Default is 10"
	echo "   [-o|--out] OUT : output path. Default is current path.Don't need to set"
	echo "   [-h|--help]: help"
	exit;
}

if [ $# -lt 1 ];then
	usage
	exit
fi

# Transform long options to short ones
for arg in "$@"; do
	shift
	case "$arg" in
	  "--input") set -- "$@" "-i" ;;
	  "--genome")   set -- "$@" "-g" ;;
	  "--workdir")   set -- "$@" "-w" ;;
	  "--threads")   set -- "$@" "-t" ;;
	  "--out")   set -- "$@" "-o" ;;
	  "--help")   set -- "$@" "-h" ;;
	   *)		set -- "$@" "$arg"
  esac
done


#if [[ -z $input || -z $workdir || -z $genome ]]; then
#	usage
#	exit
#fi
while getopts ":w:i:r:g:j:t:o:ch" OPT; do
	case $OPT in
	w) workdir=$OPTARG;;
	i) input=$OPTARG;;
	g) genome=$OPTARG;;
	t) threads=$OPTARG;;
	o) OUT=$OPTARG;;
	h) help ;;
	\?)
		echo "Invalid option: -$OPTARG" >&2
		usage
		exit 1
		;;
	:)
		echo "Option -$OPTARG requires an argument." >&2
		usage
		exit 1
		;;
	esac
done

if [-z "$workdir"]; then
	workdir=$(pwd)
fi
cd $workdir
bowtie2_ref=$genome
threads=30

echo -e "Now working direction is:\n" $workdir
#step1:Check the quality of fastq files with FASTQC
echo -e "Step1: Check the quality of fastq files with FASTQC"

if [ ! -d "00.fastqc" ]; then
  mkdir 00.fastqc 
fi
fastqc ${input}/*gz -o 00.fastqc/ -t ${threads}
wait
multiqc 00.fastqc/*fastqc.zip -o 00.fastqc/
wait
echo -e "Step2:Low-quality bases of FASTQ were removed by Trim_Galore"
#5'-AATGATACGGCGACCACCGAGATCTACACIIIIIIIITCGTCGGCAGCGTCAGATGTGTATAAGAGACAG-NNNNNN-CTGTCTCTTATACACATCTCCGAGCCCACGAGACIIIIIIIIATCTCGTATGCCGTCTTCTGCTTG-3'
ls ${input}/*1.fq.gz >1
ls ${input}/*2.fq.gz >2
paste 1 2 > config
rm 1 2
if [ ! -d "01_cleandata" ]; then
  mkdir 01_cleandata
fi
if [ ! -d "02_cleanfastqc" ]; then
  mkdir 02_cleanfastqc
fi
if [ ! -d "03_bowtie2" ]; then
  mkdir 03_bowtie2
fi
if [ ! -d "04_macs2" ]; then
  mkdir 04_macs2
fi
cat config | while read id; do arr=(${id});fq1=${arr[0]};fq2=${arr[1]};trim_galore -phred33 -q 20 --paired --gzip --cores ${threads} -o 01_cleandata $fq1 $fq2;done
wait
fastqc -q -t ${threads} -o ./02_cleanfastqc/ 01_cleandata/*.fq.gz &
wait

multiqc 02_cleanfastqc/*fastqc.zip -o 02_cleanfastqc/
wait
echo -e "Step3: Align to reference genome"
## ref PMC8167362: --local --very-sensitive-local --no-unal --no-mixed --no-discordant --phred33 -I 10 -X 700. # --no-unal suppress SAM records for unaligned reads
ls 01_cleandata/*1.fq.gz >3
ls 01_cleandata/*2.fq.gz >4
paste 3 4 > filenames
rm 3 4
if [ ! -d "03_bowtie2/mappinglogs" ];then
  mkdir -p 03_bowtie2/mappinglogs
fi
cat filenames | while read i 
do 
arr=(${i});fq1=${arr[0]};fq2=${arr[1]};
sample=$(basename $fq1 _1_val_1.fq.gz);
bowtie2 --local --very-sensitive-local --no-unal --no-mixed --no-discordant --phred33 -I 10 -X 700 -p ${threads} -x $bowtie2_ref -1 $fq1 \
-2 $fq2 \
-S ./03_bowtie2/$sample.sam 2> ./03_bowtie2/mappinglogs/$sample.bowtie2.txt;done
wait
## -f 0x2: read mapped in proper pair
ls 03_bowtie2/*.sam | while read id; do awk '$3!="chrM"' ${id} |samtools view -S -b -f 0x2 -q 10 -@ ${threads} - |samtools sort -@ ${threads} -o 03_bowtie2/$(basename ${id} .sam).DechrM.bam;done
wait
rm 03_bowtie2/*sam
wait
echo -e "Step4: Remove duplicates\n"
picardCMD="java -jar /home/LiuLab/may/software/picard.jar"
if [ ! -d "03_bowtie2/picard_summary" ];then
  mkdir -p 03_bowtie2/picard_summary
fi

ls 03_bowtie2/*.DechrM.bam | while read id; do $picardCMD MarkDuplicates I=${id} O=03_bowtie2/$(basename ${id} .DechrM.bam).DechrM.rmDup.sam REMOVE_DUPLICATES=true METRICS_FILE=03_bowtie2/picard_summary/$(basename ${id} .DechrM.bam)_picard.rmDup.txt; done
wait

if [ ! -d "03_bowtie2/fragmentLen" ];then
  mkdir -p 03_bowtie2/fragmentLen
fi
## Extract the 9th column from the alignment sam file which is the fragment length
ls 03_bowtie2/*.DechrM.rmDup.sam | while read id; do samtools view -@ ${threads} -F 0x04 ${id} | awk -F'\t' 'function abs(x){return ((x < 0.0) ? -x : x)} {print abs($9)}' | sort | uniq -c | awk -v OFS="\t" '{print $2, $1/2}' >03_bowtie2/fragmentLen/$(basename ${id} .sam)_fragmentLen.txt; done
wait
## Filter and keep the mapped read pairs
ls 03_bowtie2/*.rmDup.sam | while read id; do samtools view -@ ${threads} -bS -F 0x04 ${id} >03_bowtie2/$(basename ${id} .rmDup.sam).rmDup.bam; done
wait
rm 03_bowtie2/*.rmDup.sam
wait
ls 03_bowtie2/*.rmDup.bam | while read id; do samtools sort -@ ${threads} ${id} -n -O BAM -o 03_bowtie2/$(basename ${id} .rmDup.bam).rmDup.sort.bam; done
wait
ls 03_bowtie2/*.rmDup.bam | while read id; do samtools index  ${id}; done
wait

ls 03_bowtie2/*.rmDup.bam | while read id; do bamCoverage --normalizeUsing CPM --skipNAs -p 10 -b ${id} -o 03_bowtie2/$(basename $id .rmDup.bam).rmDup.cpm.bw; done
wait
## Convert into bed file format
ls 03_bowtie2/*.rmDup.sort.bam | while read id; do bedtools bamtobed -i ${id} -bedpe >03_bowtie2/$(basename ${id} .rmDup.sort.bam).rmDup.bed; done
wait
## Keep the read pairs that are on the same chromosome and fragment length less than 1000bp.
ls 03_bowtie2/*.rmDup.bed | while read id; do awk '$1==$4 && $6-$2 < 1000 {print $0}' ${id} >03_bowtie2/$(basename ${id} .rmDup.bed).clean.bed; done
wait
## Only extract the fragment related columns
ls 03_bowtie2/*.clean.bed | while read id; do cut -f 1,2,6 ${id}| sort -k1,1 -k2,2n -k3,3n  >03_bowtie2/$(basename ${id} .clean.bed).fragments.bed; done
wait

rm 03_bowtie2/*DechrM.bam 
#rm 03_bowtie2/*DechrM.rmDup.sort.bam

##== linux command ==##
## We use the mid point of each fragment to infer which 500bp bins does this fragment belong to.
binLen=100
ls 03_bowtie2/*.DechrM.fragments.bed | while read id;do awk -v w=$binLen '{print $1, int(($2 + $3)/(2*w))*w + w/2}' ${id} | sort -k1,1V -k2,2n | uniq -c | awk -v OFS="\t" '{print $2, $3, $1}' |  sort -k1,1V -k2,2n  >03_bowtie2/$(basename ${id} .DechrM.fragments.bed).fragmentsCount.bin$binLen.bed; done

#echo -e "Step5: peak calling. parameters used were macs2 (v2.2.7.1)"
ls 03_bowtie2/*.DechrM.fragments.bed | while read id; do macs2 callpeak -t ${id} -f BED -g mm --keep-dup all -q 0.05 --nomodel --outdir 04_macs2 -n $(basename ${id} .DechrM.fragments.bed) 2>04_macs2/$(basename ${id} .DechrM.fragments.bed).macs2log.txt; done
wait

#delete blacklist
ls 04_macs2/*narrowPeak | while read id; do bedtools intersect -a ${id} -b ~/Data/mm10/mm10-blacklist.v2.bed -v >04_macs2/$(basename ${id} .narrowPeak).final.bed; done

