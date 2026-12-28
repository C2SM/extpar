#!/bin/bash

# import functions to launch Extpar executables
. ./runcontrol_functions.sh

ulimit -s unlimited
ulimit -c 0

# get hostname
hostname="`echo $HOSTNAME`"
logfile="runscript.log"

rm ${logfile}

#--------------------------------------------------------------------------------
# define host-dependent paths and variables

# Balfrin
if [[ $CLUSTER_NAME == balfrin* || $CLUSTER_NAME == linard* ]]; then

    # directories
    data_dir="/store_new/mch/msopr/csteger/extpar-input-data/linked_data"

# Levante
elif [[ $hostname == l* ]]; then

    # directories
    data_dir=/work/pd1167/extpar-input-data/linked_data

elif [[ $hostname == docker ]]; then

    # directories
    data_dir=/data/linked_data

# unkown host
else

    # exit script in case of unknown host
    echo ERROR: Unkown host: $hostname >> ${logfile}
    exit 1
fi
#--------------------------------------------------------------------------------

#--------------------------------------------------------------------------------
# define paths and variables independent from host

# directories
currentdir=$(pwd)
rootdir=${currentdir}/../../../../..
src_python=${rootdir}/python/lib

# change dir to src_python to get absolute path
cd $src_python
export PYTHONPATH=$PYTHONPATH:$(pwd)
cd - >> ${logfile}

echo PYTHONPATH: ${PYTHONPATH} >> ${logfile}

# Names of executables

# python executables
binary_alb=extpar_alb_to_buffer.py
binary_ndvi=extpar_ndvi_to_buffer.py
binary_emiss=extpar_emiss_to_buffer.py
binary_tclim=extpar_cru_to_buffer.py
binary_era=extpar_era_to_buffer.py
binary_isa=extpar_isa_to_buffer.py
binary_ahf=extpar_ahf_to_buffer.py
binary_edgar=extpar_edgar_to_buffer.py
binary_gfasclim=extpar_gfasclim_to_buffer.py
binary_cdnc=extpar_cdnc_to_buffer.py
binary_aot=extpar_aot_to_buffer.py
binary_art=extpar_art_to_buffer.py
binary_radtopo=extpar_radtopo_to_buffer.py

# fortran executables
binary_lu=extpar_landuse_to_buffer.exe
binary_topo=extpar_topo_to_buffer.exe
binary_soil=extpar_soil_to_buffer.exe
binary_flake=extpar_flake_to_buffer.exe
binary_consistency_check=extpar_consistency_check.exe

# link raw data files to local workdir
ln -s -f ${data_dir}/*.nc .
ln -s -f ${data_dir}/*.data .
#--------------------------------------------------------------------------------

#--------------------------------------------------------------------------------
# define test-specific paths and variables 

type_of_test=`echo $currentdir | rev | cut -d"/" -f2 | rev`
name_of_test=`echo $currentdir | rev | cut -d"/" -f1 | rev`

# allowed tests for testsuite
if [[ $type_of_test == mpim || $type_of_test == dwd || $type_of_test == ecmwf || 
      $type_of_test == clm || $type_of_test == mch ]]; then

    echo Current test is $type_of_test/$name_of_test  >> ${logfile}

#unknown test
else

    # exit script in case of unknown host
    echo ERROR: Unkown test: $type_of_test >> ${logfile}
    exit 1
fi

#--------------------------------------------------------------------------------

#--------------------------------------------------------------------------------
# launch extpar executables

echo ">>>> Data will be processed and produced in `pwd` <<<<"

# 1) topography needs to be processed first - result is input for the
#    CRU data processing

run_sequential ${binary_topo}

if [[ $type_of_test == mch ]]; then
    run_sequential ${binary_radtopo}
fi

#________________________________________________________________________________
# 2) all other executables

run_sequential ${binary_alb}

run_sequential ${binary_ndvi}

run_sequential ${binary_tclim}

run_sequential ${binary_aot}

run_sequential ${binary_lu}

run_sequential ${binary_soil}

run_sequential ${binary_flake}

if [[ $type_of_test == mpim || $name_of_test == icon_global || $type_of_test == mch ]]; then
    run_sequential ${binary_emiss}
fi

if [[ $type_of_test == mpim || $name_of_test == icon_global ]]; then
    run_sequential ${binary_edgar}
    run_sequential ${binary_gfasclim}
fi

if [[ $name_of_test == icon_ecci || $name_of_test == icon_global ]]; then
    run_sequential ${binary_cdnc}
    run_sequential ${binary_art}
fi

if [[ $name_of_test == icon_d2 || $name_of_test == icon_d2_caching || $name_of_test == ecoclimap_sg || 
      $name_of_test == icon_global || $name_of_test == icon_12km || $type_of_test == mch ]]; then
    run_sequential ${binary_era}
fi

if [[ $type_of_test == ecmwf ]]; then
    run_sequential ${binary_isa}
    run_sequential ${binary_ahf}
fi

run_sequential ${binary_consistency_check}
#________________________________________________________________________________

echo ">>>> External parameters for ICON model generated <<<<"
