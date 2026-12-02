#!/bin/bash
#
# script to run kernel simulations for two configurations:
#   source_in_fluid - source in the fluid, receiver in the solid
#   source_in_solid - source in the solid, receiver in the fluid (source and receiver positions swapped)
#
# for each configuration: forward simulation with saving the forward wavefield,
# travel-time adjoint source, kernel simulation (SIMULATION_TYPE == 3)
#
#####################################################
# USER PARAMETERS

# adjoint source time window (direct P arrival)
t_start=0.1
t_end=0.75

#####################################################

echo "running example: `date`"
currentdir=`pwd`

# sets up directory structure in current example directory
echo
echo "setting up example..."
echo

rm -f change_simulation_type.pl
ln -s ../../../utils/scripts/change_simulation_type.pl

# checks if executables were compiled and available
if [ ! -e ../../../bin/xspecfem3D ]; then
  echo "Please compile first all binaries in the root directory, before running this example..."; echo
  exit 1
fi

# cleans output files
mkdir -p OUTPUT_FILES
rm -rf OUTPUT_FILES/*

# links executables
mkdir -p bin
cd bin/
rm -f *
ln -s ../../../../bin/xmeshfem3D
ln -s ../../../../bin/xgenerate_databases
ln -s ../../../../bin/xspecfem3D
cd ../

# get the number of processors, ignoring comments in the Par_file
NPROC=`grep ^NPROC DATA/Par_file | grep -v -E '^[[:space:]]*#' | cut -d = -f 2`

BASEMPIDIR=`grep ^LOCAL_PATH DATA/Par_file | cut -d = -f 2 `
mkdir -p $BASEMPIDIR

# backup
cp -v DATA/Par_file DATA/Par_file.org

# mesher and database generation read the source file (first configuration)
cp -v DATA/CMTSOLUTION.source_in_fluid DATA/CMTSOLUTION
cp -v DATA/STATIONS.source_in_fluid DATA/STATIONS

# stores setup
cp DATA/meshfem3D_files/Mesh_Par_file OUTPUT_FILES/
cp DATA/Par_file OUTPUT_FILES/

# runs in-house mesher
if [ "$NPROC" -eq 1 ]; then
  # This is a serial simulation
  echo
  echo "running mesher..."
  echo
  ./bin/xmeshfem3D
else
  # This is a MPI simulation
  echo
  echo "running mesher on $NPROC processors..."
  echo
  mpirun -np $NPROC ./bin/xmeshfem3D
fi
# checks exit code
if [[ $? -ne 0 ]]; then exit 1; fi

# runs database generation
if [ "$NPROC" -eq 1 ]; then
  # This is a serial simulation
  echo
  echo "running database generation..."
  echo
  ./bin/xgenerate_databases
else
  # This is a MPI simulation
  echo
  echo "running database generation on $NPROC processors..."
  echo
  mpirun -np $NPROC ./bin/xgenerate_databases
fi
# checks exit code
if [[ $? -ne 0 ]]; then exit 1; fi


# runs the solver
run_solver(){
  if [ "$NPROC" -eq 1 ]; then
    # This is a serial simulation
    ./bin/xspecfem3D
  else
    # This is a MPI simulation
    mpirun -np $NPROC ./bin/xspecfem3D
  fi
}

# forward, adjoint source and kernel simulation for a single configuration
run_configuration(){
  config=$1           # source_in_fluid or source_in_solid
  receiver_medium=$2  # solid or fluid

  echo "#########################################################"
  echo "configuration: $config"
  echo "#########################################################"
  echo

  # source and receiver
  cp -v DATA/CMTSOLUTION.$config DATA/CMTSOLUTION
  cp -v DATA/STATIONS.$config DATA/STATIONS

  # cleans outputs from a previous configuration (keeps mesh databases)
  rm -rf OUTPUT_FILES/forward_run OUTPUT_FILES/DB.* OUTPUT_FILES/timestamp* OUTPUT_FILES/output_solver.txt

  echo "#########################################################"
  echo "forward simulation"
  echo "#########################################################"
  echo "(running forward simulation with saving forward wavefield)"
  echo
  ./change_simulation_type.pl -F

  # backup
  cp DATA/Par_file OUTPUT_FILES/Par_file.for
  cp DATA/CMTSOLUTION DATA/STATIONS OUTPUT_FILES/

  echo
  echo "running solver on $NPROC processors..."
  echo
  run_solver
  # checks exit code
  if [[ $? -ne 0 ]]; then exit 1; fi

  echo "#########################################################"
  echo "adjoint sources"
  echo "#########################################################"
  echo "setting up adjoint sources"
  echo
  # setup adjoint sources directory
  mkdir -p SEM
  rm -rf SEM/*

  ./create_adjoint_sources.sh $t_start $t_end $receiver_medium

  # checks exit code
  if [[ $? -ne 0 ]]; then exit 1; fi

  # backup forward outputs
  mkdir -p OUTPUT_FILES/forward_run
  rm -rf OUTPUT_FILES/forward_run/*

  mv OUTPUT_FILES/timestamp* OUTPUT_FILES/forward_run/
  mv OUTPUT_FILES/output_solver.txt OUTPUT_FILES/forward_run/
  mv OUTPUT_FILES/DB.* OUTPUT_FILES/forward_run/
  mv OUTPUT_FILES/sr.vtk OUTPUT_FILES/forward_run/

  echo "#########################################################"
  echo "kernel simulation"
  echo "#########################################################"
  echo "(running kernel simulation: SIMULATION_TYPE == 3)"
  echo
  ./change_simulation_type.pl -b
  # stores output
  cp DATA/Par_file OUTPUT_FILES/Par_file.kernel
  cp DATA/STATIONS_ADJOINT OUTPUT_FILES/

  echo
  echo "running solver (kernel run) on $NPROC processors..."
  echo
  run_solver
  # checks exit code
  if [[ $? -ne 0 ]]; then exit 1; fi

  # output directory of this configuration:
  # forward and kernel run outputs, adjoint sources, kernels and GLL point coordinates for plotting
  rm -rf OUTPUT_FILES.$config
  mkdir -p OUTPUT_FILES.$config/DATABASES_MPI
  mv OUTPUT_FILES/forward_run OUTPUT_FILES/DB.* OUTPUT_FILES/timestamp* OUTPUT_FILES/output_solver.txt OUTPUT_FILES.$config/
  mv OUTPUT_FILES/Par_file.for OUTPUT_FILES/Par_file.kernel OUTPUT_FILES/CMTSOLUTION OUTPUT_FILES/STATIONS* OUTPUT_FILES.$config/
  cp -r SEM OUTPUT_FILES.$config/
  cp $BASEMPIDIR/proc*_kernel.bin OUTPUT_FILES.$config/DATABASES_MPI/
  cp $BASEMPIDIR/proc*_x.bin $BASEMPIDIR/proc*_y.bin $BASEMPIDIR/proc*_z.bin $BASEMPIDIR/proc*_ibool.bin $BASEMPIDIR/proc*_vs.bin OUTPUT_FILES.$config/DATABASES_MPI/

  echo
  echo "kernels done: see OUTPUT_FILES.$config/"
  echo
}

# source in the fluid, receiver in the solid
run_configuration source_in_fluid solid

# source in the solid, receiver in the fluid
run_configuration source_in_solid fluid

# restores original Par_file
mv -v DATA/Par_file.org DATA/Par_file

echo
echo "see results in directories: OUTPUT_FILES.source_in_fluid/ and OUTPUT_FILES.source_in_solid/"
echo "plot kernels with         : uv run plot_kernels.py"
echo
echo "done"
echo `date`

