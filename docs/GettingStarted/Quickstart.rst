Quickstart Installation
=======================

NuMagSANS can be executed through the Python interface, which allows
users to generate configuration files and run simulations programmatically.

The repository contains two example workflows that can be used as installation
checks after the package has been built and installed.

The default output backend is CSV. The quickstart below also runs the HDF5
example, therefore the optional HDF5 backend is enabled explicitly during the
CMake configuration step.

Example installation in HPC environments
----------------------------------------

Many HPC clusters provide software through environment modules.
Module names and GPU partitions vary between systems.

The following examples illustrate typical setups on two HPC systems.
Adjust the module names and partitions according to your local cluster setup.

Example: IRIS HPC (University of Luxembourg)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

https://hpc-docs.uni.lu

1) Allocate an interactive GPU node:

.. code-block:: bash

   salloc -p interactive --gpus 1 --cpus-per-gpu 1 --mem 8G --time=60

2) Load the required modules:

.. code-block:: bash

   module purge
   module load lib/GDRCopy/2.4-GCCcore-13.2.0
   module load lang/Python/3.11.5-GCCcore-13.2.0
   module load system/CUDA/12.6.0
   module load devel/CMake/3.27.6-GCCcore-13.2.0
   module load data/HDF5

3) Verify that the required tools are available:

.. code-block:: bash

   nvidia-smi
   nvcc --version
   cmake --version
   g++ --version
   python --version
   h5cc -showconfig | head -40

4) In the same shell session, clone, build, and test NuMagSANS:

.. code-block:: bash

   git clone https://github.com/AdamsMP92/NuMagSANS.git
   cd NuMagSANS
   cmake -S . -B build -DCMAKE_CUDA_ARCHITECTURES=native -DNUMAGSANS_ENABLE_HDF5=ON
   cmake --build build -j
   python -m venv .venv
   source .venv/bin/activate
   pip install --upgrade pip
   pip install -e .
   python -c "from NuMagSANS import NuMagSANS; print('Installation successful')"
   cd examples/example1
   python NuMagSANSrun.py
   cd ../example2_csv
   python NuMagSANSrun.py
   cd ../example2_hdf5
   python NuMagSANSrun.py

Example: MPSD HPC (Hamburg)
^^^^^^^^^^^^^^^^^^^^^^^^^^^

https://computational-science.mpsd.mpg.de/about.html

We assume that you are logged in on an MPSD cluster login node.

1) Allocate an interactive GPU node:

.. code-block:: bash

   salloc -p gpu-interactive --gpus 1 --cpus-per-gpu 1 --mem 8G --time=60

2) Load the required modules:

.. code-block:: bash

   module purge
   mpsd-modules 25c native
   module load gcc/13.2.0
   module load python/3.11.7
   module load cuda/12.6.2
   module load cmake/3.27.9
   module load hdf5/1.14.3

3) Verify that the required tools are available:

.. code-block:: bash

   nvidia-smi
   nvcc --version
   cmake --version
   g++ --version
   python --version
   h5cc -showconfig | head -40

4) In the same shell session, clone, build, and test NuMagSANS:

.. code-block:: bash

   git clone https://github.com/AdamsMP92/NuMagSANS.git
   cd NuMagSANS
   cmake -S . -B build -DCMAKE_CUDA_ARCHITECTURES=native -DNUMAGSANS_ENABLE_HDF5=ON
   cmake --build build -j
   python -m venv .venv
   source .venv/bin/activate
   pip install --upgrade pip
   pip install -e .
   python -c "from NuMagSANS import NuMagSANS; print('Installation successful')"
   cd examples/example1
   python NuMagSANSrun.py
   cd ../example2_csv
   python NuMagSANSrun.py
   cd ../example2_hdf5
   python NuMagSANSrun.py



Alternative: Pixi environment
-----------------------------

Instead of a venv, the Python side can be set up with Pixi (version 0.68 or
newer; check with ``pixi --version``, update with ``pixi self-update``):

.. code-block:: bash

   pixi install --locked
   pixi run --locked python examples/example1/NuMagSANSrun.py

Use ``-e tutorials`` for PyVista plots, ``pixi run --locked test`` for the test
suite and ``pixi run --locked docs`` to build the documentation.

Machines without a GPU
----------------------

Build the CPU backend as described in ``cpu/README.rst`` and pass
``backend="cpu"`` to ``NuMagSANS``.

Troubleshooting
---------------

If compilation fails with ``No space left on device``, ``/tmp`` is full on a
shared system. Use a private directory instead:
``mkdir -p $HOME/tmp && export TMPDIR=$HOME/tmp``.
