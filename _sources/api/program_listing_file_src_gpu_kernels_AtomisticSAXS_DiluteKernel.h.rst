
.. _program_listing_file_src_gpu_kernels_AtomisticSAXS_DiluteKernel.h:

Program Listing for File AtomisticSAXS_DiluteKernel.h
=====================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_gpu_kernels_AtomisticSAXS_DiluteKernel.h>` (``src/gpu_kernels/AtomisticSAXS_DiluteKernel.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   #pragma once
   
   // Computes atomistic SAXS for a dilute system.
   // Active data layers:
   //   - XraySLDData: local X-ray scattering length density data.
   // Inactive data layers:
   //   - NuclearData
   //   - MagnetizationData
   //   - StructureData
   //   - RotationData
   // Use case:
   //   Single-object or dilute-ensemble X-ray scattering without explicit
   //   object centers and without object-wise rotations.
   
   __global__ void Atomistic_SAXS_Kernel_dilute(XraySLDData XrayData, SAXSData SaxsData) {
   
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
       unsigned long int W = *XrayData.TotalAtomNumber;
   
       float v = 1.0 / ((float)W) * 1.0 / ((float)N_avg);
   
       int i = blockIdx.x * blockDim.x + threadIdx.x;
   
       float Xray_real = 0.0;
       float Xray_imag = 0.0;
       float Y = 0.0;
       float Z = 0.0;
   
       float Psi = 0.0;
   
       float cos_val = 0.0;
       float sin_val = 0.0;
   
       unsigned long int N_cum = 0;
       unsigned long int N_act = 0;
   
       if (i < L) {
           for (int k = 0; k < (*XrayData.K); k++) {
   
               Xray_real = 0.0;
               Xray_imag = 0.0;
   
               N_cum = XrayData.N_cum[k];
               N_act = XrayData.N_act[k];
   
               for (int l = 0; l < N_act; l++) {
                   // atomic position composition
                   Y = XrayData.RotMat[1] * XrayData.x[l + N_cum] + XrayData.RotMat[4] * XrayData.y[l + N_cum] +
                       XrayData.RotMat[7] * XrayData.z[l + N_cum];
                   Z = XrayData.RotMat[2] * XrayData.x[l + N_cum] + XrayData.RotMat[5] * XrayData.y[l + N_cum] +
                       XrayData.RotMat[8] * XrayData.z[l + N_cum];
   
                   // phase function
                   Psi = Y * SaxsData.qy_2D[i] + Z * SaxsData.qz_2D[i];
   
                   // cosine and sine values
                   cos_val = cosf(Psi);
                   sin_val = sinf(Psi);
   
                   // cosine- and sine-summations
                   Xray_real += XrayData.XraySLD[l + N_cum] * cos_val;
                   Xray_imag -= XrayData.XraySLD[l + N_cum] * sin_val;
               }
   
               // SAXS cross section projected in (qz, qy)-plane
               SaxsData.I_SAXS_2D[i] += v * (Xray_real * Xray_real + Xray_imag * Xray_imag);
           }
       }
   }
