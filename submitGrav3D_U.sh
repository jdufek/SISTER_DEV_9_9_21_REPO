#!/bin/bash

#SBATCH --partition=dufek
#SBATCH --account=dufeklab
#SBATCH --job-name=fwG
#SBATCH --output=fwGrav3D.out
#SBATCH --error=fwGrav3D.err
#SBATCH --time=168:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=40
#SBATCH --ntasks-per-core=1
####SBATCH --mem-per-cpu=370000M

# This submission script is for the gravity anomaly forward modeling of Laguna
# del Maule magmatic simulation outputs, as well as its post-processing and 
# evaluation. It is tailored for submitting to the U. of Oregon Talapas cluster.

# Parameters for the forward modeling routine:

# Timestep filtering: 1 = No; 2 = Yes
filt=1

# Directory locations of scripts:
SCRIPTS=/projects/dufeklab/shared/Annika/SISTERS/ldmScripts_AED/ldmScripts

FWSCRIPTS=$SCRIPTS/fwModeling/binary_3D
AUXSCRIPTS=$SCRIPTS/auxiliary
PPSCRIPTS=$SCRIPTS/postProcessing
EVSCRIPTS=$SCRIPTS/evaluation


## WRITE FORWARD MODELING PARAMETER INPUT FILE

# Input filename
INPUTFW=INPUTG

echo "TIMESTEP FILTERING (INTEGER):" > $INPUTFW
echo $filt >> $INPUTFW


## SUBMIT FORWARD MODELING ROUTINE

# Copy over necessary scripts
#cp $FWSCRIPTS/fwGrav3D.exe ./
#cp $FWSCRIPTS/fwGrav3D.f90 ./

# Run the forward model
./fwGrav3D.exe

# Change permissions for the datafile
chmod 775 GANOMALY* GREFERENCE* GACCELERATION*

# Breakup the output
echo " "


## SUBMIT POST-PROCESSING ROUTINES

# Make a directory for post-processing products
mkdir POST

# Copy over scripts
cp $PPSCRIPTS/ldmGravityPP.m ./
cp $PPSCRIPTS/ldmInputProcessing.m ./

# Load MATLAB and submit post-processing job
module load matlab/R2019b
matlab -nodisplay -batch "ldmGravityPP; exit"

# Change permissions and move post-processing products
chmod 775 gAnomaly3D*
mv gAnomaly3D*.png gAnomaly3D*.avi ./POST

# Breakup the output
echo " "


## SUBMIT EVALUATION ROUTINE

# Make a directory for evaluation products
mkdir EVAL

# Copy over scripts
cp $EVSCRIPTS/ldmGravityEval.m ./
cp $AUXSCRIPTS/ldmGravityMiller.csv ./

# Submit evaluation job
matlab -nodisplay -batch "ldmGravityEval; exit"

# Change permissions and move evaluation products
chmod 775 gAnomaly3D*
mv gAnomaly3D*Eval*.png gAnomaly3D*Eval*.avi ./EVAL
