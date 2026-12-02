#!/bin/bash
#################################################

# reference adjoint station
network="DB"
station="X1"

# window start/end time
t_start=$1   # e.g. 0.1
t_end=$2     #      0.75

# medium of the receiver: solid or fluid
receiver_medium=$3

#################################################

# usage: ./create_adjoint_sources.sh t_start t_end solid|fluid
#
# receiver in the solid: travel-time adjoint source of the Z-component displacement (DB.X1.CXZ.semd)
# receiver in the fluid: travel-time adjoint source of the pressure (DB.X1.CXP.semp);
#                        the solver adds the first component (DB.X1.CXX.adj) to the acoustic potential,
#                        which takes minus the second time derivative of the pressure adjoint source
#                        (see Peter et al., 2011, eq. A8, and compute_add_sources_acoustic.f90)

if [ "$t_start" == "" ] || [ "$t_end" == "" ]; then echo "usage: ./create_adjoint_sources.sh t_start t_end solid|fluid"; exit 1; fi

if [ "$receiver_medium" == "solid" ]; then
  comp="CXZ"
  en="semd"
elif [ "$receiver_medium" == "fluid" ]; then
  comp="CXP"
  en="semp"
else
  echo "usage: ./create_adjoint_sources.sh t_start t_end solid|fluid"; exit 1
fi

echo
echo "adjoint sources:"
echo "  window start/end = $t_start / $t_end"
echo "  receiver medium  = $receiver_medium"
echo "  trace            = $comp.$en"
echo

# adjoint sources will be in folder SEM/
currentdir=`pwd`
mkdir -p SEM

# needs traces
sta=$network.$station
if [ ! -e OUTPUT_FILES/$sta.$comp.$en ]; then echo "please make sure trace OUTPUT_FILES/$sta.$comp.$en is available"; exit 1; fi

rm -f SEM/$sta.*
cp -v OUTPUT_FILES/$sta.* SEM/

# compile adjoint_source tool
if [ ! -e xcreate_adjsrc_traveltime ]; then
  # creates adjoint sources
  cd ../../../utils/adjoint_sources/traveltime

  # fortran compiler (as specified in Makefile)
  FC=`grep '^FC .*' ../../../Makefile | cut -d = -f 2- | sed "s/^[ \t]*//"`
  if [ "$FC" == "" ]; then echo "fortran compiler not found, exiting..."; exit 1; fi
  CC=`grep '^CC .*' ../../../Makefile | cut -d = -f 2- | sed "s/^[ \t]*//"`
  if [ "$CC" == "" ]; then echo "C compiler not found, exiting..."; exit 1; fi

  echo "compiling xcreate_adjsrc_traveltime:"
  echo "  using fortran compiler = $FC"
  echo "  using C compiler       = $CC"
  echo

  cp Makefile Makefile.host
  sed -i "s:F90 .*:F90 = $FC:" Makefile.host
  sed -i "s:CC .*:CC = $CC:" Makefile.host

  rm -rf xcreate_adjsrc_traveltime
  make -f Makefile.host
  # checks exit code
  if [[ $? -ne 0 ]]; then exit 1; fi

  cp -v xcreate_adjsrc_traveltime $currentdir/SEM/

  # cleans up build files
  make -f Makefile.host clean
  rm -f Makefile.host

  cd $currentdir
fi
if [ ! -e SEM/xcreate_adjsrc_traveltime ]; then echo "please make xcreate_adjsrc_traveltime and copy to SEM/"; exit 1; fi


echo
echo "running adjoint source creation"
echo
# creates adjoint sources
cd SEM/

if [ "$receiver_medium" == "solid" ]; then
  # Z-component only
  ./xcreate_adjsrc_traveltime $t_start $t_end 3 $sta.CXX.semd $sta.CXY.semd $sta.CXZ.semd
  # checks exit code
  if [[ $? -ne 0 ]]; then exit 1; fi
else
  # pressure trace (given for all three input components, writes $sta.CXP.adj)
  ./xcreate_adjsrc_traveltime $t_start $t_end 0 $sta.CXP.semp $sta.CXP.semp $sta.CXP.semp
  # checks exit code
  if [[ $? -ne 0 ]]; then exit 1; fi

  # adjoint source for the acoustic potential: minus second time derivative (central differences)
  awk '{ t[NR] = $1; a[NR] = $2 }
       END { dt = t[2] - t[1];
             for (i = 1; i <= NR; i++) {
               if (i == 1 || i == NR) { d = 0.0 } else { d = - (a[i+1] - 2.0 * a[i] + a[i-1]) / (dt * dt) }
               printf "%16.8e %16.8e\n", t[i], d } }' $sta.CXP.adj > $sta.CXX.adj
  # second and third components are not used in the fluid
  awk '{ printf "%16.8e %16.8e\n", $1, 0.0 }' $sta.CXP.adj > $sta.CXY.adj
  awk '{ printf "%16.8e %16.8e\n", $1, 0.0 }' $sta.CXP.adj > $sta.CXZ.adj
fi

if [ ! -e $sta.CXX.adj ] || [ ! -e $sta.CXY.adj ] || [ ! -e $sta.CXZ.adj ]; then echo "error creating adjoint sources, please check..."; exit 1; fi
echo

# create STATIONS_ADJOINT file with adjoint source location
fgrep $station ../DATA/STATIONS > ./STATIONS_ADJOINT
cp -v ./STATIONS_ADJOINT ../DATA/

cd ../

echo
echo
