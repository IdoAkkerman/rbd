#!/bin/sh
#-------------------------------------------------------------------------------
# This file is part of the RBD application
#
# Coupled test: runs the adapter (Solid) and the dummy Fluid together.
#   run.sh <precice_rbd> <test_coupling> <dim>
# Runs in its own directory run-<dim>d, so that tests can run in parallel.
#-------------------------------------------------------------------------------
set -u
rbd=$1
fluid=$2
dim=$3
here=$(pwd)
run="run-${dim}d"

rm -rf "$run" && mkdir "$run" && cd "$run" || exit 1

"$rbd" "$here/rb-${dim}d.json" "$here/precice-config-${dim}d.xml" Solid Fluid-Mesh \
   > solid.log 2>&1 &
solid=$!

"$fluid" "$here/precice-config-${dim}d.xml" "$here/rb-${dim}d.json" > fluid.log 2>&1
fluid_status=$?

# Do not leave the adapter waiting for a partner that has stopped
if [ $fluid_status -ne 0 ]; then kill $solid 2>/dev/null; fi
wait $solid
solid_status=$?

grep -E "^(PASS|FAIL|[23]D:)|failure" fluid.log
if [ $fluid_status -ne 0 ] || [ $solid_status -ne 0 ]; then
   echo "Fluid exit status $fluid_status, Solid exit status $solid_status"
   echo "--- Solid log (tail) ---"; tail -n 20 solid.log
   echo "--- Fluid log (tail) ---"; tail -n 20 fluid.log
   exit 1
fi
exit 0
