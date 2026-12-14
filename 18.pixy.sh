#Adjusted from Ina Satokagas https://github.com/isatok/Wood_ant_local_genomic_patterns/blob/main/Pixy/1_allsites_vcf.sh
# Using the same Finnish/Swiss samples as used in Satokangas et al., 2026
# Using all-variant dataset without HWE filter!

#### This script is to compute local Pi, Dxy and Fst estimates with PIXY ####

mkdir /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy
mkdir /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/groupfiles
mkdir /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs

cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy

# __________________________________________________________________________________________________________________________________________________
# DATASET 1 - Bavaria between species comparisons
## The samples were chosen based on the least missing data + each from different location

### 1. Prepare group files for PIXY ------

cd groupfiles
vi Bav_5ind_species.tab

# INSERT FOLLOWING
LMUF_00548a.merged	aq
LMUF_00226a.merged	aq
LMUF_00523a.merged	aq
LMUF_00510a.merged	aq
LMUF_00020a.merged	aq
LMUF_00035a.merged	lu
LMUF_00027a.merged	lu
LMUF_00237a.merged	lu
LMUF_00202a.merged	lu
LMUF_00012a.merged	lu
LMUF_00525a.merged	pol
LMUF_00400c.merged	pol
LMUF_00324c.merged	pol
LMUF_00132b.merged	pol
LMUF_00430c.merged	pol
LMUF_00025a.merged	ru
LMUF_00010a.merged	ru
LMUF_00041a.merged	ru
LMUF_00118c.merged	ru
LMUF_00407b.merged	ru

# Check whether the columns are really separated by tab
cat -A Bav_5ind_species.tab
## Expected fortmat LMUF_00005d.merged^Iaq$

# If some of the output is in format "LMUF_00025a.merged      ru$", run following:
awk 'BEGIN {OFS="\t"} {$1=$1; print}' \
Bav_5ind_species.tab \
> Bav_5ind_species_fixed.tab

# sanity check 
cat -A Bav_5ind_species_fixed.tab




### 2. Compute PIXY ------
# 43.Bav_5inds_pixy.sh
# ------- START OF BASH SCRIPT ----------------------------------------------------------------------------------------

#!/bin/bash -l
#SBATCH -J Bav_5inds_pixy
#SBATCH -o /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/Bav_5inds_pixy_%j.out
#SBATCH -e /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/Bav_5inds_pixy_%j.err
#SBATCH -t 5:00:00
#SBATCH --clusters=biohpc_gen
#SBATCH --partition=biohpc_gen_normal
#SBATCH --ntasks 8
#SBATCH --mem=2G
#SBATCH --mail-user ada.crhonkova@seznam.cz
#SBATCH --mail-type=END,FAIL

# set the script to stop immediately if any command fails or any part of a pipeline fails, preventing silent errors and corrupted results
set -eo pipefail

# Load environment
eval "$(mamba shell hook --shell bash)"
mamba activate /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/mamba_envs/pixy.env

cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy

echo "Starting pixy"

pixy --stats pi dxy fst \
--vcf /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/highcovsamples_filtered_noindels_rmdup.vcf.gz \
--populations groupfiles/Bav_5ind_species_fixed.tab \
--window_size 100000 \
--output_folder /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy \
--output_prefix Bav_5ind_species \
--n_cores 8 \
--fst_components

echo "Done"

# ------- END OF BASH SCRIPT ----------------------------------------------------------------------------------------
sacct -M biohpc_gen -j 4329363 --format=JobID,Elapsed,MaxRSS,AllocCPUS,State,ExitCode


scp -r re98maw@cool.hpc.lrz.de:/dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/Bav_5ind_species_dxy.txt .
scp -r re98maw@cool.hpc.lrz.de:/dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/Bav_5ind_species_fst.txt .
scp -r re98maw@cool.hpc.lrz.de:/dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/Bav_5ind_species_pi.txt .


#### TO BE RERUN WITH NEW DATASET WITHOUT HWE FILTER

# _____________________________________________________________________________________________________________________________________________________________________________________
# DATASET 2 - Finland (F. polyctena from Switzerland) - using the same samples as in Satokangas et al., 2026

### 1. Prepare group files for PIXY ------
cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/groupfiles

vi Fin_5ind_species.tab
# insert following

104-Faqu        aqu
106-Faqu        aqu
107-Faqu        aqu
44-FaquH        aqu
109-Faqu        aqu
108-Flug        lug
113-Flug        lug
115-Flug        lug
11-Flug         lug
124-Flug        lug
16-Frufa        rufa
26-Frufa        rufa
37-Frufa        rufa
102-Frufa       rufa
72-Frufa        rufa
CAGa_1w         pol
CBCH1_1w        pol
CBCH3_1w        pol
NAZa_1w         pol
VDa_1w          pol

# Check whether the columns are really separated by tab
cat -A Fin_5ind_species.tab
## Expected fortmat LMUF_00005d.merged^Iaq$
# If some of the output is in format "LMUF_00025a.merged      ru$", run following:
awk 'BEGIN {OFS="\t"} {$1=$1; print}' \
Fin_5ind_species.tab \
> Fin_5ind_species_fixed.tab

# sanity check 
cat -A Fin_5ind_species_fixed.tab
rm Fin_5ind_species.tab

### 2. Compute PIXY ------
# 48.Fin_5ind_species_pixy.sh
# ------- START OF BASH SCRIPT ----------------------------------------------------------------------------------------

#!/bin/bash -l
#SBATCH -J BavXSwiss_5ind_pol_pixy
#SBATCH -o /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/Fin_5ind_species_pixy_%j.out
#SBATCH -e /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/Fin_5ind_species_pixy_%j.err
#SBATCH -t 5:00:00
#SBATCH --clusters=biohpc_gen
#SBATCH --partition=biohpc_gen_normal
#SBATCH --ntasks 8
#SBATCH --mem=2G
#SBATCH --mail-user ada.crhonkova@seznam.cz
#SBATCH --mail-type=END,FAIL

# set the script to stop immediately if any command fails or any part of a pipeline fails, preventing silent errors and corrupted results
set -eo pipefail

# Load environment
eval "$(mamba shell hook --shell bash)"
mamba activate /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/mamba_envs/pixy.env

cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy

echo "Starting pixy"

pixy --stats pi dxy fst \
--vcf /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/highcovsamples_filtered_noindels_rmdup.vcf.gz \
--populations groupfiles/Fin_5ind_species_fixed.tab \
--window_size 100000 \
--output_folder /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy \
--output_prefix Fin_5ind_species \
--n_cores 8 \
--fst_components

echo "Done"

# ------- END OF BASH SCRIPT ----------------------------------------------------------------------------------------
sacct -M biohpc_gen -j 4344141 --format=JobID,Elapsed,MaxRSS,AllocCPUS,State,ExitCode

scp -r re98maw@cool.hpc.lrz.de:/dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/Fin_5ind_species_*.txt .


# _____________________________________________________________________________________________________________________________________________________________
## Comparisons between species from different locations (Finland X Bavaria)

# DATASET 3 - Aquilonia FinXBav

### 1. Prepare group files for PIXY ------
cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/groupfiles

vi BavXFin_5ind_aquilonia.tab
# insert following
LMUF_00548a.merged	aq_Bav
LMUF_00226a.merged	aq_Bav
LMUF_00523a.merged	aq_Bav
LMUF_00510a.merged	aq_Bav
LMUF_00020a.merged	aq_Bav
104-Faqu  aq_Fin
44-FaquH	aq_Fin
107-Faqu	aq_Fin
109-Faqu	aq_Fin
106-Faqu	aq_Fin



# Check whether the columns are really separated by tab
cat -A BavXFin_5ind_aquilonia.tab
## Expected fortmat LMUF_00005d.merged^Iaq$

# If some of the output is in format "LMUF_00025a.merged      ru$", run following:
awk 'BEGIN {OFS="\t"} {$1=$1; print}' \
BavXFin_5ind_aquilonia.tab \
> BavXFin_5ind_aquilonia_fixed.tab

# sanity check 
cat -A BavXFin_5ind_aquilonia_fixed.tab
rm BavXFin_5ind_aquilonia.tab

### 2. Compute PIXY ------
# 44.BavXFin_5ind_aquilonia_pixy.sh
# ------- START OF BASH SCRIPT ----------------------------------------------------------------------------------------

#!/bin/bash -l
#SBATCH -J BavXFin_5ind_aquilonia_pixy
#SBATCH -o /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/BavXFin_5ind_aquilonia_pixy_%j.out
#SBATCH -e /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/BavXFin_5ind_aquilonia_pixy_%j.err
#SBATCH -t 5:00:00
#SBATCH --clusters=biohpc_gen
#SBATCH --partition=biohpc_gen_normal
#SBATCH --ntasks 8
#SBATCH --mem=2G
#SBATCH --mail-user ada.crhonkova@seznam.cz
#SBATCH --mail-type=END,FAIL

# set the script to stop immediately if any command fails or any part of a pipeline fails, preventing silent errors and corrupted results
set -eo pipefail

# Load environment
eval "$(mamba shell hook --shell bash)"
mamba activate /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/mamba_envs/pixy.env

cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy

echo "Starting pixy"

pixy --stats pi dxy fst \
--vcf /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/highcovsamples_filtered_noindels_rmdup.vcf.gz \
--populations groupfiles/BavXFin_5ind_aquilonia_fixed.tab \
--window_size 100000 \
--output_folder /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy \
--output_prefix BavXFin_5ind_aquilonia \
--n_cores 8 \
--fst_components

echo "Done"

# ------- END OF BASH SCRIPT ----------------------------------------------------------------------------------------
sacct -M biohpc_gen -j XXX --format=JobID,Elapsed,MaxRSS,AllocCPUS,State,ExitCode

scp -r re98maw@cool.hpc.lrz.de:/dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/BavXFin_5ind_aquilonia_*.txt .

# _____________________________________________________________________________________________________________________________________________________________________________________
# DATASET 4 - Rufa FinXBav
### 1. Prepare group files for PIXY ------
cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/groupfiles

vi BavXFin_5ind_rufa.tab
# insert following
LMUF_00025a.merged	ru_Bav
LMUF_00010a.merged	ru_Bav
LMUF_00041a.merged	ru_Bav
LMUF_00118c.merged	ru_Bav
LMUF_00407b.merged	ru_Bav
16-Frufa	ru_Fin
37-Frufa	ru_Fin
102-Frufa	ru_Fin
26-Frufa	ru_Fin
72-Frufa	ru_Fin


# Check whether the columns are really separated by tab
cat -A BavXFin_5ind_rufa.tab
## Expected fortmat LMUF_00005d.merged^Iaq$

### 2. Compute PIXY ------
# 45.BavXFin_5ind_rufa_pixy.sh
# ------- START OF BASH SCRIPT ----------------------------------------------------------------------------------------

#!/bin/bash -l
#SBATCH -J BavXFin_5ind_rufa_pixy
#SBATCH -o /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/BavXFin_5ind_rufa_pixy_%j.out
#SBATCH -e /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/BavXFin_5ind_rufa_pixy_%j.err
#SBATCH -t 5:00:00
#SBATCH --clusters=biohpc_gen
#SBATCH --partition=biohpc_gen_normal
#SBATCH --ntasks 8
#SBATCH --mem=2G
#SBATCH --mail-user ada.crhonkova@seznam.cz
#SBATCH --mail-type=END,FAIL

# set the script to stop immediately if any command fails or any part of a pipeline fails, preventing silent errors and corrupted results
set -eo pipefail

# Load environment
eval "$(mamba shell hook --shell bash)"
mamba activate /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/mamba_envs/pixy.env

cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy

echo "Starting pixy"

pixy --stats pi dxy fst \
--vcf /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/highcovsamples_filtered_noindels_rmdup.vcf.gz \
--populations groupfiles/BavXFin_5ind_rufa.tab \
--window_size 100000 \
--output_folder /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy \
--output_prefix BavXFin_5ind_rufa \
--n_cores 8 \
--fst_components

echo "Done"

# ------- END OF BASH SCRIPT ----------------------------------------------------------------------------------------
sacct -M biohpc_gen -j XXX --format=JobID,Elapsed,MaxRSS,AllocCPUS,State,ExitCode

scp -r re98maw@cool.hpc.lrz.de:/dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/BavXFin_5ind_rufa_*.txt .

# _____________________________________________________________________________________________________________________________________________________________________________________
# DATASET 5 - Lugubris FinXBav
### 1. Prepare group files for PIXY ------
cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/groupfiles

vi BavXFin_5ind_lug.tab
# insert following
LMUF_00035a.merged	lu_Bav
LMUF_00027a.merged	lu_Bav
LMUF_00237a.merged	lu_Bav
LMUF_00202a.merged	lu_Bav
LMUF_00012a.merged	lu_Bav
108-Flug	lu_Fin
124-Flug	lu_Fin
113-Flug	lu_Fin
11-Flug	lu_Fin
115-Flug	lu_Fin


# Check whether the columns are really separated by tab
cat -A BavXFin_5ind_lug.tab
## Expected fortmat LMUF_00005d.merged^Iaq$

### 2. Compute PIXY ------
# 46.BavXFin_5ind_lug_pixy.sh
# ------- START OF BASH SCRIPT ----------------------------------------------------------------------------------------

#!/bin/bash -l
#SBATCH -J BavXFin_5ind_rufa_pixy
#SBATCH -o /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/BavXFin_5ind_lug_pixy_%j.out
#SBATCH -e /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/BavXFin_5ind_lug_pixy_%j.err
#SBATCH -t 5:00:00
#SBATCH --clusters=biohpc_gen
#SBATCH --partition=biohpc_gen_normal
#SBATCH --ntasks 8
#SBATCH --mem=2G
#SBATCH --mail-user ada.crhonkova@seznam.cz
#SBATCH --mail-type=END,FAIL

# set the script to stop immediately if any command fails or any part of a pipeline fails, preventing silent errors and corrupted results
set -eo pipefail

# Load environment
eval "$(mamba shell hook --shell bash)"
mamba activate /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/mamba_envs/pixy.env

cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy

echo "Starting pixy"

pixy --stats pi dxy fst \
--vcf /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/highcovsamples_filtered_noindels_rmdup.vcf.gz \
--populations groupfiles/BavXFin_5ind_lug.tab \
--window_size 100000 \
--output_folder /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy \
--output_prefix BavXFin_5ind_lug \
--n_cores 8

echo "Done"

# ------- END OF BASH SCRIPT ----------------------------------------------------------------------------------------
sacct -M biohpc_gen -j XXX --format=JobID,Elapsed,MaxRSS,AllocCPUS,State,ExitCode
scp -r re98maw@cool.hpc.lrz.de:/dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/BavXFin_5ind_lug_*.txt .


# DATASET 5 - Polyctena SwissXBav
### 1. Prepare group files for PIXY ------
cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/groupfiles

vi BavXSwiss_5ind_pol.tab
# insert following
LMUF_00525a.merged	pol_Bav
LMUF_00400c.merged	pol_Bav
LMUF_00324c.merged	pol_Bav
LMUF_00132b.merged	pol_Bav
LMUF_00430c.merged	pol_Bav
CBCH1_1w	pol_Swiss
CAGa_1w	pol_Swiss
VDa_1w	pol_Swiss
CBCH3_1w	pol_Swiss
NAZa_1w	pol_Swiss


# Check whether the columns are really separated by tab
cat -A BavXSwiss_5ind_pol.tab
## Expected fortmat LMUF_00005d.merged^Iaq$


### 2. Compute PIXY ------
# 47.BavXSwiss_5ind_pol_pixy.sh
# ------- START OF BASH SCRIPT ----------------------------------------------------------------------------------------

#!/bin/bash -l
#SBATCH -J BavXSwiss_5ind_pol_pixy
#SBATCH -o /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/BavXSwiss_5ind_pol_pixy_%j.out
#SBATCH -e /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/BavXSwiss_5ind_pol_pixy_%j.err
#SBATCH -t 5:00:00
#SBATCH --clusters=biohpc_gen
#SBATCH --partition=biohpc_gen_normal
#SBATCH --ntasks 8
#SBATCH --mem=2G
#SBATCH --mail-user ada.crhonkova@seznam.cz
#SBATCH --mail-type=END,FAIL

# set the script to stop immediately if any command fails or any part of a pipeline fails, preventing silent errors and corrupted results
set -eo pipefail

# Load environment
eval "$(mamba shell hook --shell bash)"
mamba activate /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/mamba_envs/pixy.env

cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy

echo "Starting pixy"

pixy --stats pi dxy fst \
--vcf /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/highcovsamples_filtered_noindels_rmdup.vcf.gz \
--populations groupfiles/BavXSwiss_5ind_pol.tab \
--window_size 100000 \
--output_folder /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy \
--output_prefix BavXSwiss_5ind_pol \
--n_cores 8 \
--fst_components

echo "Done"

# ------- END OF BASH SCRIPT ----------------------------------------------------------------------------------------
sacct -M biohpc_gen -j XXX --format=JobID,Elapsed,MaxRSS,AllocCPUS,State,ExitCode


scp -r re98maw@cool.hpc.lrz.de:/dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/BavXSwiss_5ind_pol_*.txt .







# _____________________________________________________________________________________________________________________________________________________________________________________

# DATASET 7 - Finland same samples as Ina's, using HWE filtered dataset 
# The HWE filter was later identified as incorrect as it may filter out diagnostic sites. 
# All the runs above were rerun with correct no-WHE-filter dataset!



cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/groupfiles

vi Fin_5ind_species_Ina.tab
# insert following
102-Frufa rufa
104-Faqu aqu
106-Faqu aqu
107-Faqu aqu
108-Flug lug
109-Faqu aqu
113-Flug lug
115-Flug lug
117-Fprat prat
11-Flug lug
120-Fprat prat
122-Fprat prat
123-Fprat prat
124-Flug lug
16-Frufa rufa
26-Frufa rufa
37-Frufa rufa
44-FaquH aqu
6-Fprat prat
72-Frufa rufa
CAGa_1w pol
CBCH1_1w pol
CBCH3_1w pol
NAZa_1w pol
VDa_1w pol


# Check whether the columns are really separated by tab
cat -A Fin_5ind_species_Ina.tab
## Expected fortmat LMUF_00005d.merged^Iaq$
# If some of the output is in format "LMUF_00025a.merged      ru$", run following:
awk 'BEGIN {OFS="\t"} {$1=$1; print}' \
Fin_5ind_species_Ina.tab \
> Fin_5ind_species_Ina_fixed.tab

### 2. Compute PIXY ------
# 51.Fin_5ind_species_Ina_pixy.sh
# ------- START OF BASH SCRIPT ----------------------------------------------------------------------------------------

#!/bin/bash -l
#SBATCH -J BavXSwiss_5ind_pol_pixy
#SBATCH -o /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/Fin_5ind_species_Ina_pixy_%j.out
#SBATCH -e /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/logs/Fin_5ind_species_Ina_pixy_%j.err
#SBATCH -t 5:00:00
#SBATCH --clusters=biohpc_gen
#SBATCH --partition=biohpc_gen_normal
#SBATCH --ntasks 8
#SBATCH --mem=2G
#SBATCH --mail-user ada.crhonkova@seznam.cz
#SBATCH --mail-type=END,FAIL

# set the script to stop immediately if any command fails or any part of a pipeline fails, preventing silent errors and corrupted results
set -eo pipefail

# Load environment
eval "$(mamba shell hook --shell bash)"
mamba activate /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/mamba_envs/pixy.env

cd /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy

echo "Starting pixy"

pixy --stats pi dxy fst \
--vcf /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/highcovsamples_filtered_noindels_rmdup.vcf.gz \
--populations groupfiles/Fin_5ind_species_Ina_fixed.tab \
--window_size 100000 \
--output_folder /dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy \
--output_prefix Fin_5ind_species_Ina \
--n_cores 8 \
--fst_components

echo "Done"

# ------- END OF BASH SCRIPT ----------------------------------------------------------------------------------------
sacct -M biohpc_gen -j 4297172 --format=JobID,Elapsed,MaxRSS,AllocCPUS,State,ExitCode

scp -r re98maw@cool.hpc.lrz.de:/dss/dsslegfs01/pn73qe/pn73qe-dss-0002/Formica_WGS/WGS_2024_2025/05.gVCF/pixy/Fin_5ind_species_Ina_*.txt 



















