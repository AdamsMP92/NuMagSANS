:orphan:

Joint SANS and SAXS implementation strategy
===========================================

Compute nuclear SANS, magnetic SANS and charge SAXS from one sample model
in one run. The model supplies separate real-space fields for the neutron
contrast, the magnetization and the X-ray scattering-length density (SLD).
SAXS has its own output structure. The existing Python ``enable_outputs``
selection opts into SAXS alongside the requested SANS outputs.

Real-space X-ray SLD
--------------------

Add an independent ``Xray_SLD`` input dataset, represented by
``XraySLDData`` in C++ with host and GPU instances. Place its reader and
explorer under ``src/InputData/XraySLDData``. The ``NucData`` layout
provides the model for indexed object folders, coordinate conversion,
per-object point counts and offsets, and host-to-device transfer. The
caller supplies a scalar X-ray scattering length at each point.

Use the following initial row format for the independent X-ray files.

.. code-block:: text

   x y z b_xray_fm

Each object has a numbered folder with numbered input files, for example
``RealSpaceData/Xray_SLD/Object_1/xray_1.csv``. Rows are header-free and
whitespace-separated. The loader applies ``XYZ_Unit_Factor`` to the
coordinates and keeps the supplied local origin. The fourth column is a
signed, real scattering length in femtometres.

In an atomistic point model, use :math:`b_{X,j} \simeq r_e f_j(0)` for
the nonresonant small-angle vacuum amplitude. For a reference medium,
the caller can supply the excess scattering length per point under the
chosen physical model. For voxel samples of an SLD field, supply the
integrated value :math:`\rho_{X,j}\Delta V_j` or
:math:`\Delta\rho_{X,j}\Delta V_j` for a contrast field, converted to
femtometres. This gives both models the same four-column representation.

Associate the X-ray and neutron datasets by object and run index. For a
joint run, resolve a common object origin before applying the same
``StructData`` translation and ``RotData`` rotation to the participating
fields. A contrast distribution whose support is offset within an object
keeps that offset in the supplied X-ray coordinates.

Scalar SAXS output
------------------

Add ``SAXSData`` alongside ``ScatteringData`` in ``NuMagSANSData``, with
its own host and GPU intensity buffers under ``src/OutputData/SAXSData``.
Use the nuclear branch of the current postprocessing as the model for the
scalar 2D intensity and its azimuthal 1D average. Initialize the 2D
intensity even for a 1D-only request, and reset the buffers between
structure or rotation loop runs. Reuse the reciprocal-grid generation for
both probes and expose the grid as read-only to their kernels. A SAXS-only
run needs the grid and SAXS buffers. It can skip initializing the neutron
scaling factors, which currently require at least one neutron input.

Build SAXS columns from the grid and scalar intensities. Reuse the
existing CSV and HDF5 table writers and index layout. Write ``SAXS2D``
and ``SAXS1D`` with an ``I_SAXS`` column. Scalar correlation and
pair-distance outputs can use the same structure when needed.

Explicit CUDA entry points
--------------------------

NuMagSANS currently has four geometry variants in each of ``MagSANS``,
``NucSANS`` and ``NuMagSANS``. When X-ray SLD and nuclear data are active,
mirror ``NucSANS`` as ``NucSAS`` and ``NuMagSANS`` as ``NuMagSAS``. Each
variant gives one combined CUDA launch. A standalone SAXS calculation
uses the ``SAXS`` family with the same four geometries and reads only the
X-ray field. A run with magnetization and X-ray SLD uses the corresponding
``MagSANS`` and ``SAXS`` launches in the same structure and rotation loop.

.. list-table::
   :header-rows: 1

   * - StructData
     - RotData
     - X-ray SLD
     - Nuclear data and X-ray SLD
     - Nuclear data, magnetization and X-ray SLD
   * - Off
     - Off
     - ``AtomisticSAXS_DiluteKernel.h``

       ``Atomistic_SAXS_Kernel_dilute``
     - ``AtomisticNucSAS_DiluteKernel.h``

       ``Atomistic_NucSAS_Kernel_dilute``
     - ``AtomisticNuMagSAS_DiluteKernel.h``

       ``Atomistic_NuMagSAS_Kernel_dilute``
   * - On
     - Off
     - ``AtomisticSAXS_StructKernel.h``

       ``Atomistic_SAXS_Kernel``
     - ``AtomisticNucSAS_StructKernel.h``

       ``Atomistic_NucSAS_Kernel``
     - ``AtomisticNuMagSAS_StructKernel.h``

       ``Atomistic_NuMagSAS_Kernel``
   * - Off
     - On
     - ``AtomisticSAXS_RotDiluteKernel.h``

       ``Atomistic_SAXS_Kernel_RotDilute``
     - ``AtomisticNucSAS_RotDiluteKernel.h``

       ``Atomistic_NucSAS_Kernel_RotDilute``
     - ``AtomisticNuMagSAS_RotDiluteKernel.h``

       ``Atomistic_NuMagSAS_Kernel_RotDilute``
   * - On
     - On
     - ``AtomisticSAXS_StructRotKernel.h``

       ``Atomistic_SAXS_Kernel_StructRot``
     - ``AtomisticNucSAS_StructRotKernel.h``

       ``Atomistic_NucSAS_Kernel_StructRot``
     - ``AtomisticNuMagSAS_StructRotKernel.h``

       ``Atomistic_NuMagSAS_Kernel_StructRot``

List the concrete ``__global__`` functions in ``NuMagSANSlib_gpuKernel.h``
and give each a named launch in ``SelectKernelRunMulti``. Resolve the
inputs, output requests and coordinate correspondence on the host.

The current ``NuMagSANS`` kernels index neutron weights with the magnetic
point offsets. Validate that correspondence in the new ``NuMagSAS``
variants. Reuse the phase and its sine and cosine for the X-ray sum when
its per-object points match the neutron coordinates in row order. For an
independent X-ray sampling grid, use its own offsets and phase sum in a
separate loop within the same combined launch. The neutron amplitude and
magnetic scattering vector give the existing SANS channels including
nuclear–magnetic interference. The X-ray amplitude contributes to
``SAXSData``. For dilute cases, accumulate the per-object observables.
For structured cases, sum the positioned complex amplitudes before
forming intensities and neutron interference.

SAXS model and normalization
----------------------------

Use real, :math:`q`-independent weights in the range where the individual
sampling cells can be treated as unresolved. Evaluate both probes on the
same reciprocal-space grid with :math:`q_x \simeq 0` where the neglected
longitudinal phase is small over the sample. This models elastic charge
scattering in the first Born and small-angle approximations, with the X-ray
polarization factor taken as unity. See the `SAXS scattering equations
<https://journals.iucr.org/j/issues/2025/04/00/yr5152/index.html>`_
and the `definition of X-ray SLD and its contrast
<https://journals.iucr.org/j/issues/2026/04/00/roo5002/>`_.

For a coherent configuration, use the amplitude

.. math::

   F_X(\mathbf q) = \sum_j b_{X,j}\exp(-i\mathbf q\cdot\mathbf r_j).

Each :math:`b_{X,j}` in this expression is in metres. Convert the stored
femtometre weights by :math:`10^{-15}`, or apply its square to the
squared amplitude during export. The scattering lengths already include
the classical electron radius. Normalize by ``Scattering_Volume_V`` in
cubic metres and multiply by :math:`10^{-2}` for
:math:`\mathrm{cm}^{-1}`. For dilute cases, apply the same scale to the
sum of squared object amplitudes. The SANS channels use their current
neutron normalization.

Planned configuration and output
--------------------------------

.. code-block:: python

   sim.write_config(
       "sans_saxs.conf",
       NucData_activate=1,
       MagData_activate=1,
       Xray_SLD_Path="RealSpaceData/Xray_SLD",
       Scattering_Volume_V=sample_volume_m3,
       enable_outputs=["Nuclear_1D", "Unpolarized_1D", "SAXS_1D"],
   )

Register ``SAXS_1D`` and ``SAXS_2D`` explicitly in ``generate_all_outputs``
and in the native configuration parser. Either key selects SAXS and
requires ``Xray_SLD_Path`` and a positive finite scattering volume. The
new keys are optional in the native parser, so the existing
configurations select SANS. Use ``NucData_activate`` and
``MagData_activate`` independently to choose neutron inputs. Existing
SANS output and postprocessing selections can be used in the same run.
Document the input path and scattering-length units in the config template
and Python parameter reference when implemented.

Implementation order
--------------------

The X-ray input module provides the explorer, loader and GPU buffers. Add
the scalar SAXS output buffers and wire a standalone dilute case through
loading, launch, averaging and export. Use those types in
``Atomistic_NuMagSAS_Kernel_dilute`` to verify combined SANS and SAXS on a
single run. Then add the remaining geometry variants and the ``NucSAS``
family.

Verification
------------

- Compare all neutron outputs of the fused launch against the corresponding
  SANS kernel on the same sample, including the nuclear–magnetic term. Vary
  only the X-ray SLD and check that only the SAXS intensity responds.
- Check the absolute intensity of one point, including :math:`q=0`, against
  :math:`|b_X|^2/V` with the output unit conversion.
  Check independent X-ray coordinates and a contrast distribution offset
  from the common object origin against a direct CPU calculation.
- Use two equal point scatterers in distinct objects. The structured result
  contains the separation-dependent interference fringe and the dilute result
  is flat. Use an anisotropic object and a known rotation to cover both
  rotation variants against a direct CPU calculation.
- Check that a 1D-only configuration agrees with the azimuthal mean of the
  2D result and that successive structure or rotation loop iterations start
  from clean intensity buffers.
- Check CSV and optional HDF5 against the same reference values. Exercise
  SAXS-only, joint SAXS and SANS, and legacy SANS configurations. Check that
  native configurations report missing X-ray input, malformed point rows
  and misaligned neutron and magnetic positions clearly.
