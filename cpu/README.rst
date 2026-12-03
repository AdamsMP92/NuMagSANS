NuMagSANS CPU build
===================

The standalone CPU build uses a C++17 compiler, CMake 3.13 or newer, and
a Python 3 interpreter for source generation. Run these commands from
the repository root.

.. code-block:: sh

   cmake -S cpu -B build-cpu
   cmake --build build-cpu --parallel 2
   ./build-cpu/NuMagSANS_CPU path/to/input.conf

Use the same input file format as for the CUDA build. Start with a small
number of scattering points and small reciprocal-space and real-space
grids. CSV works with the default configuration. Set
``-DNUMAGSANS_ENABLE_HDF5=ON`` at configure time to enable HDF5 through
the installed HDF5 C library.

The Python interface can use the CPU executable through its existing
``executable`` argument.

.. code-block:: python

   from NuMagSANS import NuMagSANS

   sim = NuMagSANS(executable="build-cpu/NuMagSANS_CPU", workdir=".")
   sim.run("path/to/input.conf")

Source generation
-----------------

CMake mirrors the input sources into ``build-cpu/generated`` and
compiles a C++ copy of the main translation unit. The generator replaces
named CUDA launches in the copy with serial calls to the same kernel
functions. The CPU launcher sets the block and thread indices, and the
compatibility headers implement the CUDA buffer operations in RAM.
An unsupported launch configuration fails source generation with its
source file and line number.

The shared memory log reports allocated CPU working buffers under the
GPU memory label. A single CPU thread executes all kernel work.
