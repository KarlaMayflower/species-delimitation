# Prepare data
1. extract data from NCBI (and BOLD) for all markers using script 'data_extraction_GB_BOLD.R'
2. clean data as indicated in 'analysis_notes.txt' (using Geneious)
3. clean species names in csv files (Himantura uarnak 1, Himantura sp., Himantura sp. B, etc.)
4. prepare fasta files of each marker using script 'naming_convention_nexus.R'
5. calculate the genetic distances and barcoding gaps prior to delimitation using script 'genetic_data_analysis.R'
6. generate haplotypes and statistics using script 'haplotypes_stats.R'
	* when generating haplotypes with outgroups for visualisation - change outgroup haplotypes names manually in fasta file.

# Species delimitation
## 1. create conda environment and activate
conda create -n speciesdelim
conda activate speciesdelim

## 2. ABGD
### download and install abgd
mkdir /media/karla/stash/sharkray_lab/project/software/abgd
cd /media/karla/stash/sharkray_lab/project/software/abgd
wget https://bioinfo.mnhn.fr/abi/public/abgd/last.tgz
tar -xvzf last.tgz
cd Abgd
make
### run abgd 
#### default parameters except for X = 1.0; simple distances (d = 3)
./abgd -d 3 -X 1.0 -a -o /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/abgd.out /media/karla/stash/sharkray_lab/project/bash_rrr/test/data/Him_nd2_comb.fsname.fasta

## 3. ASAP
### open and install asap
mkdir /media/karla/stash/sharkray_lab/project/software/asap
cd /media/karla/stash/sharkray_lab/project/software/asap
### weet nie of daar 'n verskil is in die en die ander een nie maar die een werk nie wget https://bioinfo.mnhn.fr/abi/public/asap/asap.tgz
### include zip file
tar -xvzf asap.tar.gz
cd ASAP
make
### run asap
#### default with simple distances (d = 3)
./asap -a -d 3 -o /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/asap.out /media/karla/stash/sharkray_lab/project/bash_rrr/test/data/Him_nd2_comb.fsname.fasta
### save table in terminal output in text file
nano /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/asap.out/asap_nd2_top10.out.txt

## 4. generate the ML tree for tree-based methods
### download and install iqtree
sudo apt install iqtree -y
### run iqtree
cd /media/karla/stash/sharkray_lab/project/bash_rrr/test
mkdir nd2/iqtree.out

#### create newick tree files by running iqtree2 with following options:
* input format: fasta
* sequence type: DNA
* prefix: him_comb_<marker>_mltree
* threads: 4
* bootstrap: 1000
* SH-aLRT test: 1000

iqtree2 -s nd2/haplo_stats/Him_nd2_comb_haplotypes.fasta -m TEST -T AUTO -B 1000 -alrt 1000 --prefix nd2/iqtree.out/Him_nd2_mltree
##### outgroups included
iqtree2 -s nd2/haplo_stats/Him_nd2_out_haplotypes.fasta -m TEST -T AUTO -B 1000 -alrt 1000  -o Fluvitrygon_signifer --prefix nd2/iqtree.out/Him_nd2_out_mltree

## 5. mPTP
mkdir /media/karla/stash/sharkray_lab/project/software/mptp
cd /media/karla/stash/sharkray_lab/project/software/mptp
### download and configure program
wget https://github.com/Pas-Kapli/mptp/releases/download/v0.2.5/mptp-src-0.2.5.tar.gz
tar -zxvf mptp-src-0.2.5.tar.gz
### install necessary packages
sudo apt install libgsl0-dev flex bison -y
cd mptp-src-0.2.5
./configure
make
sudo make install
### run program with treefile
mkdir /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/mptp.out
mptp --ml --multi --tree_file /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/iqtree.out/Him_nd2_mltree.treefile --output_file /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/mptp.out/Him_nd2.mptp.out

## 6. bPTP
### download program
mkdir /media/karla/stash/sharkray_lab/project/software/bptp
cd /media/karla/stash/sharkray_lab/project/software/bptp
git clone https://github.com/zhangjiajie/PTP.git
cd PTP
### install dependencies and program
conda install dsdale24::pyqt5
conda install bioconda::ete3
conda install --file requirements.txt 
/home/karla/miniconda3/envs/speciesdelim/bin/python setup.py install
### run program
mkdir /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/bptp.out
/home/karla/miniconda3/envs/speciesdelim/bin/python bin/bPTP.py -t /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/iqtree.out/Him_nd2_mltree.treefile -o /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/bptp.out/Him_nd2.bptp.out -s 1234 -r

#### 2024.08.27 problems with installation - for now use webserver
https://species.h-its.org/
* rooted
* rest default
#### 2025.08.14 fixed problems

## 7. GMYC
### download beast - software folder
mkdir /media/karla/stash/sharkray_lab/project/software/beast
cd /media/karla/stash/sharkray_lab/project/software/beast
wget https://github.com/CompEvol/beast2/releases/download/v2.7.7/BEAST.v2.7.7.Linux.x86.tgz
### unzip folder
tar -zxvf BEAST.v2.7.7.Linux.x86.tgz
cd beast/bin
### make general output folder
mkdir /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/gmyc.out
### make output folder for beast
mkdir /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/gmyc.out/beast.out
### open all of the following programs using:
./<program.name>
### follow these steps and save files
#### 7.1 BEAUti: local
##### open beauti
input: fasta file of haplotype alignment (testing without outgroups) 
model: yule model, strict clock
do analysis twice - combine with LogCombiner
site model:
* gamma category count: 4
* estimate shape: yes
* subst model: K3P (estimate kappa1 and kappa2)
clock model:
* strict
* mean clock rate = 1 (default)
priors:
* tree: yule model
MCMC:
* chain length: 10,000,000
* tracelog: log every 2,000
* screenlog: log every 10,000
output: Him_nd2_beauti.out.xml

#### 7.2 BEAST: local
##### install rename package
sudo apt install rename
##### open beast
input: xml file generated by BEAUti
##### rename each iteration
rename 's/Him_nd2_beauti.out/Him_nd2_beauti.out-1/' Him_nd2_beauti.out*
##### move to correct output file
mv Him_nd2_beauti.out* /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/gmyc.out/beast.out

#### 7.3 LogAnalyser: local
##### analyse log files to evaluate robustness of results
input: .log files

#### 7.4 LogCombiner: local
##### open LogCombiner
##### combines the two iterations from BEAST
file type: trees
input: .trees files
output:	Him_nd2_yule_strict.out.trees

#### 7.5 TreeAnnotator: local
##### open TreeAnnotator
input: Him_nd2_yule_strict.out.trees
parameters:
	version 2.7.7
	burnin as percentage of states: 10
	posterior prob limit: 0.0s
	rest default
output: Him_nd2_treeannotator.out.trees

#### 7.10 GMYC
use delim_GMYC.R script with Him_nd2.treeannotator.out.trees

## Visualise trees with figtree
### download figtree
sudo apt install figtree
### open figtree
figtree
* open tree file: /media/karla/stash/sharkray_lab/project/bash_rrr/nd2/iqtree.out/Him_nd2_out_mltree.treefile
* make sure tree is rooted to outgroup
* if not - reroot and save

# after species delimitation
1. update metadata spreadsheet with different methods' results
2. Test groups in mega (gen distances)
* open mega (still download)
* open file > analyse > nucleotide sequence > protein coding gene > vertabrae 
* group sequences accordingly
* run between and within genetic distance with p-distance model
3. find consensus motus
* compare methods - ideally three methods should concur
* create consensus column in spreadsheet
* save csv: Him_nd2_motus.csv
4. modify dataset_id to include motu using r script 'naming_convention_MOTU.R'
5. calculate the genetic distances and barcoding gaps after delimitation using script 'genetic_data_analysis.R'
6. visualise haplotype networks
### edit haplotype nexus files to include traits and frequencies(remove outgroups)
[Hap#  Freq.]
[H1.001:  1]  
[H1.002:  33]
[H1.003:  2]
[H1.004:  3]
[H1.005:  1]
[H1.006:  12]
[H1.007:  1]
[H1.008:  1]

BEGIN TRAITS;
Dimensions NTRAITS=7;
Format labels=yes missing=? separator=Comma;
TraitLabels TZ_Zanzibar TZ_Mainland South_Africa Mozambique Malaysia Australia Taiwan;
Matrix
Hap_1 0,0,13,1,0,0,0
Hap_2 0,0,1,0,0,0,0
Hap_3 0,0,0,0,0,1,0
Hap_4 0,0,0,0,0,0,1
Hap_5 0,0,0,0,1,0,0
Hap_6 0,0,0,0,1,0,0
Hap_7 20,10,0,15,0,0,0
Hap_8 0,0,0,0,1,0,0
;
END;

### download popart dependencies
sudo apt-get install libmarble-dev qtbase5-dev liblpsolve55-dev
### download popart
cd /media/karla/stash/sharkray_lab/project/software
git clone https://github.com/jessicawleigh/popart-current.git
cd popart-current
qmake && make
### open popart
./popart
* input file: /data/Him_nd2_comb.nex
* network -> minimum spanning network

### generate haplotype networks using fasthaN
cd /media/karla/stash/sharkray_lab/project/software
#### download FastHaN and grant execution permissions
git clone https://github.com/ChenHuaLab/fastHaN.git
cd fastHaN
chmod +x fastHaN_linux
#### run with generated phylip file
mkdir /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/networks.out
./fastHaN_linux mjn -i /media/karla/stash/sharkray_lab/project/bash_rrr/test/data/Him_nd2_comb.phy -t 8 -o /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/networks.out/Him_nd2_haplotypes
#### create metafile with haplotypes and MOTUs
nano /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/networks.out/Him_nd2_haplotypes.meta
#### generate configuration files
python3 ./Script/GenNetworkConfig.py /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/networks.out/Him_nd2_haplotypes.json /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/networks.out/Him_nd2_haplotypes.meta /media/karla/stash/sharkray_lab/project/bash_rrr/test/nd2/networks.out/Him_nd2_haplotypes_Conf
#### visual with tcsBU
open Visualization/tcsBU/tcsBU-master/index.html

# specimen assignment
## choose one random sequence from each motu for specimen assignment analysis
* use Geneious
* import: Him_nd2_out_haplotypes.fasta
* identify the haplotypes with the least amount of changes in each mout (most representative of the group)
* choose a random sequence within that haplotype
* construct a motu reference list with the chosen sequences
* align with mafft algorithm
* extract: Him_nd2_motu_ref.fasta

## **EXTRA** local mafft alignments
## install mafft
sudo apt install mafft
## perform alignment
cd /media/karla/stash/sharkray_lab/project/bash_rrr/data/
mafft --maxiterate 1000 --globalpair Him_nd2_motu_ref.fasta > Him_nd2_motu_ref.align.fasta

## run assignment methods using R script 'specimen_assignment.R'
* remove spaces from: Him_nd2_haplotypes.fasta
