
.. _program_listing_file_src_gpu_kernels_AtomisticNucSAS_StructRotKernel.h:

Program Listing for File AtomisticNucSAS_StructRotKernel.h
==========================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_gpu_kernels_AtomisticNucSAS_StructRotKernel.h>` (``src/gpu_kernels/AtomisticNucSAS_StructRotKernel.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   #pragma once
   
   // Computes nuclear atomistic SANS and SAXS for a structured orientation
   // ensemble.
   // Active data layers:
   //   - NuclearData: local nuclear scattering length density data.
   //   - StructureData: object-center translations.
   //   - RotationData: object-wise local orientation rotations.
   //   - XraySLDData: local X-ray scattering length density data.
   // Inactive data layers:
   //   - MagnetizationData
   // Use case:
   //   Joint SANS and SAXS from an assembly with explicit object positions and
   //   object-wise local orientations.
   
   __global__ void Atomistic_NucSAS_Kernel_StructRot(NuclearData NucData, XraySLDData XrayData,
                                                     StructureData StructData, RotationData RotData,
                                                     ScatteringData SANSData, SAXSData SaxsData) {
   
       // Input information:
       // N     : number of atoms
       // L     : number of points in Fourier space L = N_q*N_theta
       // K     : number of particles
       // x     : x-real-space position data in units of nano-meters
       // y     : y-real-space position data in units of nano-meters
       // z     : z-real-space position data in units of nano-meters
       // qy    : qy-Fourier-space coordinate in units of inverse nano-meters
       // qz    : qz-Fourier-space coordinate in units of inverse nano-meters
       // theta : theta-angle in Fourier space [theta = arctan2(qz, qy)] in radiant
   
       // output information:
   
       unsigned long int L = (*SANSData.N_q) * (*SANSData.N_theta);
       unsigned long int N_avg = *NucData.N_avg;
       unsigned long int K = *NucData.K;
       unsigned long int W = *NucData.TotalAtomNumber;
   
       // float v = 1.0/((float)  (*NucData.K)) * powf(1.0/((float) (*NucData.N)), 2); // pre factor
       float v = 1.0 / ((float)W) * 1.0 / ((float)N_avg);
   
       int i = blockIdx.x * blockDim.x + threadIdx.x;
   
       float nuc_real = 0.0;
       float nuc_imag = 0.0;
   
       float Nuc_real = 0.0;
       float Nuc_imag = 0.0;
   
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
   
               nuc_real = 0.0;
               nuc_imag = 0.0;
   
               N_cum = NucData.N_cum[k];
               N_act = NucData.N_act[k];
   
               for (int l = 0; l < N_act; l++) {
   
                   // individual position rotation
                   xr = RotData.RotMat[9 * k + 0] * NucData.x[l + N_cum] +
                        RotData.RotMat[9 * k + 3] * NucData.y[l + N_cum] +
                        RotData.RotMat[9 * k + 6] * NucData.z[l + N_cum];
                   yr = RotData.RotMat[9 * k + 1] * NucData.x[l + N_cum] +
                        RotData.RotMat[9 * k + 4] * NucData.y[l + N_cum] +
                        RotData.RotMat[9 * k + 7] * NucData.z[l + N_cum];
                   zr = RotData.RotMat[9 * k + 2] * NucData.x[l + N_cum] +
                        RotData.RotMat[9 * k + 5] * NucData.y[l + N_cum] +
                        RotData.RotMat[9 * k + 8] * NucData.z[l + N_cum];
   
                   // atomic position composition
                   // X = NucData.RotMat[0] * (xr + StructData.x[k]) \
                   //  + NucData.RotMat[3] * (yr + StructData.y[k]) \
                   // + NucData.RotMat[6] * (zr + StructData.z[k]);
                   Y = NucData.RotMat[1] * (xr + StructData.x[k]) + NucData.RotMat[4] * (yr + StructData.y[k]) +
                       NucData.RotMat[7] * (zr + StructData.z[k]);
                   Z = NucData.RotMat[2] * (xr + StructData.x[k]) + NucData.RotMat[5] * (yr + StructData.y[k]) +
                       NucData.RotMat[8] * (zr + StructData.z[k]);
   
                   // phase function
                   Psi = Y * SANSData.qy_2D[i] + Z * SANSData.qz_2D[i];
   
                   // cosine and sine values
                   cos_val = cosf(Psi);
                   sin_val = sinf(Psi);
   
                   nuc_real += NucData.Nuc[l + N_cum] * cos_val;
                   nuc_imag -= NucData.Nuc[l + N_cum] * sin_val;
               }
   
               Nuc_real += nuc_real;
               Nuc_imag += nuc_imag;
           }
   
           // nuclear SANS cross section projected in (qz, qy)-plane
           SANSData.S_Nuc_2D_unpolarized[i] = v * (Nuc_real * Nuc_real + Nuc_imag * Nuc_imag);
       }
   
       // SAXS uses the X-ray positions, scattering weights and normalization.
       unsigned long int L_saxs = (*SaxsData.N_q) * (*SaxsData.N_theta);
       if (i < L_saxs) {
           unsigned long int N_avg_xray = *XrayData.N_avg;
           unsigned long int K_xray = *XrayData.K;
           unsigned long int W_xray = *XrayData.TotalAtomNumber;
   
           float v_xray = 1.0 / ((float)W_xray) * 1.0 / ((float)N_avg_xray);
   
           float xray_real = 0.0;
           float xray_imag = 0.0;
   
           float Xray_real = 0.0;
           float Xray_imag = 0.0;
   
           float xr_xray = 0.0;
           float yr_xray = 0.0;
           float zr_xray = 0.0;
           float Y_xray = 0.0;
           float Z_xray = 0.0;
   
           float Psi_xray = 0.0;
   
           float cos_val_xray = 0.0;
           float sin_val_xray = 0.0;
   
           unsigned long int N_cum_xray = 0;
           unsigned long int N_act_xray = 0;
   
           for (int k = 0; k < K_xray; k++) {
   
               xray_real = 0.0;
               xray_imag = 0.0;
   
               N_cum_xray = XrayData.N_cum[k];
               N_act_xray = XrayData.N_act[k];
   
               for (int l = 0; l < N_act_xray; l++) {
   
                   // individual position rotation
                   xr_xray = RotData.RotMat[9 * k + 0] * XrayData.x[l + N_cum_xray] +
                             RotData.RotMat[9 * k + 3] * XrayData.y[l + N_cum_xray] +
                             RotData.RotMat[9 * k + 6] * XrayData.z[l + N_cum_xray];
                   yr_xray = RotData.RotMat[9 * k + 1] * XrayData.x[l + N_cum_xray] +
                             RotData.RotMat[9 * k + 4] * XrayData.y[l + N_cum_xray] +
                             RotData.RotMat[9 * k + 7] * XrayData.z[l + N_cum_xray];
                   zr_xray = RotData.RotMat[9 * k + 2] * XrayData.x[l + N_cum_xray] +
                             RotData.RotMat[9 * k + 5] * XrayData.y[l + N_cum_xray] +
                             RotData.RotMat[9 * k + 8] * XrayData.z[l + N_cum_xray];
   
                   // atomic position composition
                   Y_xray = XrayData.RotMat[1] * (xr_xray + StructData.x[k]) +
                            XrayData.RotMat[4] * (yr_xray + StructData.y[k]) +
                            XrayData.RotMat[7] * (zr_xray + StructData.z[k]);
                   Z_xray = XrayData.RotMat[2] * (xr_xray + StructData.x[k]) +
                            XrayData.RotMat[5] * (yr_xray + StructData.y[k]) +
                            XrayData.RotMat[8] * (zr_xray + StructData.z[k]);
   
                   // phase function
                   Psi_xray = Y_xray * SaxsData.qy_2D[i] + Z_xray * SaxsData.qz_2D[i];
   
                   // cosine and sine values
                   cos_val_xray = cosf(Psi_xray);
                   sin_val_xray = sinf(Psi_xray);
   
                   xray_real += XrayData.XraySLD[l + N_cum_xray] * cos_val_xray;
                   xray_imag -= XrayData.XraySLD[l + N_cum_xray] * sin_val_xray;
               }
   
               Xray_real += xray_real;
               Xray_imag += xray_imag;
           }
   
           // SAXS cross section projected in (qz, qy)-plane
           SaxsData.I_SAXS_2D[i] = v_xray * (Xray_real * Xray_real + Xray_imag * Xray_imag);
       }
   }
