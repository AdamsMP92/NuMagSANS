
.. _program_listing_file_src_wrapper_NuMagSANSlib_KernelPostprocess.h:

Program Listing for File NuMagSANSlib_KernelPostprocess.h
=========================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_wrapper_NuMagSANSlib_KernelPostprocess.h>` (``src/wrapper/NuMagSANSlib_KernelPostprocess.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   #pragma once
   
   inline void KernelPostprocessRunMulti(InputFileData* InputData, ScatteringData* SANSData, ScatteringData* SANSData_gpu,
                                         SpectralData* SpecData_gpu) {
   
       int L = (*SANSData->N_q) * (*SANSData->N_theta);
   
       bool compute_1D_azimuthal_average = any_active(InputData->OutFlags.SANS1D);
       bool compute_1D_corr = any_active(InputData->OutFlags.Corr1D);
       bool compute_1D_pair = any_active(InputData->OutFlags.PairDist1D);
   
       if (compute_1D_azimuthal_average || compute_1D_corr || compute_1D_pair) {
           LogSystem::write("run: azimuthal averaging");
           AzimuthalAverage<<<(L + 255) / 256, 256>>>(*SANSData_gpu);
           CheckCUDAKernelRun("AzimuthalAverage");
       }
   
       if (compute_1D_corr || compute_1D_pair) {
           LogSystem::write("run: 1D correlation functions");
           DistributionFunctions<<<(L + 255), 256>>>(*SANSData_gpu);
           CheckCUDAKernelRun("DistributionFunctions");
       }
   
       bool compute_2D_correlation = any_active(InputData->OutFlags.Corr2D);
   
       if (compute_2D_correlation) {
           LogSystem::write("run: 2D correlation functions");
           CorrelationFunction_2D<<<(L + 255) / 256, 256>>>(*SANSData_gpu);
           CheckCUDAKernelRun("CorrelationFunction_2D");
       }
   
       if (InputData->AngularSpec_activate_flag) {
           LogSystem::write("run: angular spectrum analyzer");
           ComputeSpectralDecomposition<<<(L + 255) / 256, 256>>>(*SANSData_gpu, *SpecData_gpu);
           CheckCUDAKernelRun("ComputeSpectralDecomposition");
   
           LogSystem::write("run: angular amplitude spectrum analyzer");
           ComputeAngularSpectrumAmplitudes<<<(L + 255) / 256, 256>>>(*SpecData_gpu);
           CheckCUDAKernelRun("ComputeAngularSpectrumAmplitudes");
       }
   }
   
   inline void KernelPostprocessRun(InputFileData* InputData, NuMagSANSData* Data) {
   
       if (InputData->NucData_activate_flag || InputData->MagData_activate_flag) {
           KernelPostprocessRunMulti(InputData, &Data->SANSData, &Data->SANSData_gpu, &Data->SpecData_gpu);
       }
   
       if (InputData->Xray_SLD_activate_flag) {
           const SAXSOutFlagQuant& SAXSFlags = InputData->SAXSOutFlags;
   
           if (SAXSFlags.SAXS1D || SAXSFlags.Corr1D || SAXSFlags.PairDist1D) {
               int N_q = *Data->SaxsData.N_q;
               LogSystem::write("run: SAXS azimuthal averaging");
               AzimuthalAverageSAXS<<<(N_q + 255) / 256, 256>>>(Data->SaxsData_gpu);
               CheckCUDAKernelRun("AzimuthalAverageSAXS");
           }
   
           if (SAXSFlags.Corr1D || SAXSFlags.PairDist1D) {
               int N_r = *Data->SaxsData.N_r;
               LogSystem::write("run: SAXS 1D correlation functions");
               DistributionFunctionsSAXS<<<(N_r + 255) / 256, 256>>>(Data->SaxsData_gpu);
               CheckCUDAKernelRun("DistributionFunctionsSAXS");
           }
   
           if (SAXSFlags.Corr2D) {
               int L_real = (*Data->SaxsData.N_r) * (*Data->SaxsData.N_alpha);
               LogSystem::write("run: SAXS 2D correlation functions");
               CorrelationFunction_2D_SAXS<<<(L_real + 255) / 256, 256>>>(Data->SaxsData_gpu);
               CheckCUDAKernelRun("CorrelationFunction_2D_SAXS");
           }
       }
   }
