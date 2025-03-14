#!/bin/bash
#$ -t 1-400
#$ -cwd 
#$ -l virtual_free=150M,h_rt=06:00:00,disk=1M
#$ -q short-centos79
#$ -v PYTHON_LIBRARY_PATH #note that LD_LIBRARY_PATH cannot be preserved
#$ -M your_email_address@crg.eu -m abe #abe are various email options 
#$ -N ZNfit

module load Python/3.9.6-GCCcore-11.2.0
source /users/romartinez/romartinez/myenvpy39/bin/activate
python 2024_05_15_fitbyclusterID.py $SGE_TASK_ID
