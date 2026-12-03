
.. _program_listing_file_src_gpu_kernels_AtomisticSAXS_StructRotKernel.h:

Program Listing for File AtomisticSAXS_StructRotKernel.h
========================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_gpu_kernels_AtomisticSAXS_StructRotKernel.h>` (``src/gpu_kernels/AtomisticSAXS_StructRotKernel.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   #pragma once
   
   // Computes atomistic SAXS for a structured orientation
   // ensemble.
   // Active data layers:
   //   - XraySLDData: local X-ray scattering length density data.
   //   - StructureData: object-center translations.
   //   - RotationData: object-wise local orientation rotations.
   // Inactive data layers:
   //   - NuclearData
   //   - MagnetizationData
   // Use case:
   //   X-ray scattering from an assembly with explicit object positions and
   //   object-wise local orientations.
   
   __global__ void Atomistic_SAXS_Kernel_StructRot(XraySLDData XrayData, StructureData StructData, RotationData RotData,
                                                   SAXSData SaxsData) {
   
       // Input information:
       // N     : number of X-ray points
       // L     : number of points in Fourier space L = N_q*N_theta
       // K     : number of particles
       // x     : x-real-space position data in units of nano-meters
       // y     : y-real-space position data in units of nano-meters
       // z     : z-real-space position data in units of nano-meters
       // qy    : qy-Fourier-space coordinate in units of inverse nano-meters
       // qz    : qz-Fourier-space coordinate in units of inverse nano-meters
       // theta : theta-angle in Fourier space [theta = arctan2(qz, qy)] in radiant
   
       // I_SAXS_2D: SAXS cross section.
   
       unsigned long int L = (*SaxsData.N_q) * (*SaxsData.N_theta);
       unsigned long int N_avg = *XrayData.N_avg;
       unsigned long int K = *XrayData.K;
       unsigned long int W = *XrayData.TotalAtomNumber;
   
       float v = 1.0 / ((float)W) * 1.0 / ((float)N_avg);
   
       int i = blockIdx.x * blockDim.x + threadIdx.x;
   
       float xray_real = 0.0;
       float xray_imag = 0.0;
   
       float Xray_real = 0.0;
       float Xray_imag = 0.0;
   
       float xr = 0.0;
       float yr = 0.0;
       float zr = 0.0;
       float Y = 0.0;
       float Z = 0.0;
   
       float Psi = 0.0;
   
       float cos_val = 0.0;
       float sin_val = 0.0;
   
       unsigned long int N_cum = 0;
       unsigned long int N_act = 0;
   
       if (i < L) {
           for (int k = 0; k < K; k++) {
   
               xray_real = 0.0;
               xray_imag = 0.0;
   
               N_cum = XrayData.N_cum[k];
               N_act = XrayData.N_act[k];
   
               for (int l = 0; l < N_act; l++) {
   
                   // individual position rotation
                   xr = RotData.RotMat[9 * k + 0] * XrayData.x[l + N_cum] +
                        RotData.RotMat[9 * k + 3] * XrayData.y[l + N_cum] +
                        RotData.RotMat[9 * k + 6] * XrayData.z[l + N_cum];
                   yr = RotData.RotMat[9 * k + 1] * XrayData.x[l + N_cum] +
                        RotData.RotMat[9 * k + 4] * XrayData.y[l + N_cum] +
                        RotData.RotMat[9 * k + 7] * XrayData.z[l + N_cum];
                   zr = RotData.RotMat[9 * k + 2] * XrayData.x[l + N_cum] +
                        RotData.RotMat[9 * k + 5] * XrayData.y[l + N_cum] +
                        RotData.RotMat[9 * k + 8] * XrayData.z[l + N_cum];
   
                   // atomic position composition
                   Y = XrayData.RotMat[1] * (xr + StructData.x[k]) + XrayData.RotMat[4] * (yr + StructData.y[k]) +
                       XrayData.RotMat[7] * (zr + StructData.z[k]);
                   Z = XrayData.RotMat[2] * (xr + StructData.x[k]) + XrayData.RotMat[5] * (yr + StructData.y[k]) +
                       XrayData.RotMat[8] * (zr + StructData.z[k]);
   
                   // phase function
                   Psi = Y * SaxsData.qy_2D[i] + Z * SaxsData.qz_2D[i];
   
                   // cosine and sine values
                   cos_val = cosf(Psi);
                   sin_val = sinf(Psi);
   
                   xray_real += XrayData.XraySLD[l + N_cum] * cos_val;
                   xray_imag -= XrayData.XraySLD[l + N_cum] * sin_val;
               }
   
               Xray_real += xray_real;
               Xray_imag += xray_imag;
           }
   
           // SAXS cross section projected in (qz, qy)-plane
           SaxsData.I_SAXS_2D[i] = v * (Xray_real * Xray_real + Xray_imag * Xray_imag);
       }
   }
