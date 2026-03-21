#!/bin/bash
# cd ./mod
# ./build_and_run.sh -m mod_mesh.f90
# ./build_and_run.sh -m mod_shape_func.f90
# ./build_and_run.sh -m mod_Jacobi.f90
# ./build_and_run.sh -m mod_derivatives_of_shape_function.f90
# ./build_and_run.sh -m mod_memory_matrices_basic.f90
# ./build_and_run.sh -m mod_*.f90
# cd ..
rm -rf *.bin
gfortran -O3 -I mod/modules mod/obj/*.o fem_simple.f90 -o fem_simple && ./fem_simple

				     
source venv/bin/activate				     
python plot_results.py --animation 'pressure_field_*.bin' 'pressure_animation.gif'
#python plot_results.py pressure_field_0060.bin
