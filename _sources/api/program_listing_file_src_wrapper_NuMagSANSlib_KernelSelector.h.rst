
.. _program_listing_file_src_wrapper_NuMagSANSlib_KernelSelector.h:

Program Listing for File NuMagSANSlib_KernelSelector.h
======================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_wrapper_NuMagSANSlib_KernelSelector.h>` (``src/wrapper/NuMagSANSlib_KernelSelector.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   #pragma once
   
   inline void SelectKernelRunMulti(InputFileData* InputData, NuclearData* NucData_gpu, MagnetizationData* MagData_gpu,
                                    StructureData* StructData_gpu, RotationData* RotData_gpu, ScatteringData* SANSData,
                                    ScatteringData* SANSData_gpu) {
   
       int L = (*SANSData->N_q) * (*SANSData->N_theta);
       LogSystem::write("total number of Fourier space bins: " + std::to_string(L));
   
       // Pure Magnetic Scattering Calculator without structure data #############################
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 0 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_MagSANS_Kernel_dilute");
           Atomistic_MagSANS_Kernel_dilute<<<(L + 255) / 256, 256>>>(*MagData_gpu, *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_MagSANS_Kernel_dilute");
       }
   
       // Pure Nuclear Scattering Calculator without structure data ##############################
       if (InputData->MagData_activate_flag == 0 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_NucSANS_Kernel_dilute");
           Atomistic_NucSANS_Kernel_dilute<<<(L + 255) / 256, 256>>>(*NucData_gpu, *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_NucSANS_Kernel_dilute");
       }
   
       // Combined Magnetic and Nuclear Scattering Calculator without structure data #############
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_NuMagSANS_Kernel_dilute");
           Atomistic_NuMagSANS_Kernel_dilute<<<(L + 255) / 256, 256>>>(*NucData_gpu, *MagData_gpu, *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_NuMagSANS_Kernel_dilute");
       }
   
       // Pure Magnetic Scattering Calculator with structure data ################################
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 0 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_MagSANS_Kernel");
           Atomistic_MagSANS_Kernel<<<(L + 255) / 256, 256>>>(*MagData_gpu, *StructData_gpu, *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_MagSANS_Kernel");
       }
   
       // Pure Nuclear Scattering Calculator with structure data #################################
       if (InputData->MagData_activate_flag == 0 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_NucSANS_Kernel");
           Atomistic_NucSANS_Kernel<<<(L + 255) / 256, 256>>>(*NucData_gpu, *StructData_gpu, *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_NucSANS_Kernel");
       }
   
       // Combined Magnetic and Nuclear Scattering Calculator with structure data ################
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_NuMagSANS_Kernel");
           Atomistic_NuMagSANS_Kernel<<<(L + 255) / 256, 256>>>(*NucData_gpu, *MagData_gpu, *StructData_gpu,
                                                                *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_NuMagSANS_Kernel");
       }
   
       // Pure Magnetic Scattering Calculator with rotation data and without structure data ######
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 0 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_MagSANS_Kernel_RotDilute");
           Atomistic_MagSANS_Kernel_RotDilute<<<(L + 255) / 256, 256>>>(*MagData_gpu, *RotData_gpu, *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_MagSANS_Kernel_RotDilute");
       }
   
       // Pure Nuclear Scattering Calculator with rotation data and without structure data #######
       if (InputData->MagData_activate_flag == 0 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_NucSANS_Kernel_RotDilute");
           Atomistic_NucSANS_Kernel_RotDilute<<<(L + 255) / 256, 256>>>(*NucData_gpu, *RotData_gpu, *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_NucSANS_Kernel_RotDilute");
       }
   
       // Combined Magnetic and Nuclear Scattering Calculator with rotation data #################
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_NuMagSANS_Kernel_RotDilute");
           Atomistic_NuMagSANS_Kernel_RotDilute<<<(L + 255) / 256, 256>>>(*NucData_gpu, *MagData_gpu, *RotData_gpu,
                                                                          *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_NuMagSANS_Kernel_RotDilute");
       }
   
       // Pure Magnetic Scattering Calculator with structure and rotation data ###################
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 0 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_MagSANS_Kernel_StructRot");
           Atomistic_MagSANS_Kernel_StructRot<<<(L + 255) / 256, 256>>>(*MagData_gpu, *StructData_gpu, *RotData_gpu,
                                                                        *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_MagSANS_Kernel_StructRot");
       }
   
       // Pure Nuclear Scattering Calculator with structure and rotation data ####################
       if (InputData->MagData_activate_flag == 0 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_NucSANS_Kernel_StructRot");
           Atomistic_NucSANS_Kernel_StructRot<<<(L + 255) / 256, 256>>>(*NucData_gpu, *StructData_gpu, *RotData_gpu,
                                                                        *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_NucSANS_Kernel_StructRot");
       }
   
       // Combined Magnetic and Nuclear Scattering Calculator with structure and rotation data ###
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_NuMagSANS_Kernel_StructRot");
           Atomistic_NuMagSANS_Kernel_StructRot<<<(L + 255) / 256, 256>>>(*NucData_gpu, *MagData_gpu, *StructData_gpu,
                                                                          *RotData_gpu, *SANSData_gpu);
           CheckCUDAKernelRun("Atomistic_NuMagSANS_Kernel_StructRot");
       }
   }
   
   inline void SelectSAXSKernelRun(InputFileData* InputData, NuMagSANSData* Data) {
   
       int L = (*Data->SaxsData.N_q) * (*Data->SaxsData.N_theta);
       LogSystem::write("total number of SAXS Fourier space bins: " + std::to_string(L));
   
       // SAXS without structure or rotation data
       if (InputData->NucData_activate_flag == 0 && InputData->StructData_activate_flag == 0 &&
           InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_SAXS_Kernel_dilute");
           Atomistic_SAXS_Kernel_dilute<<<(L + 255) / 256, 256>>>(Data->XrayData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_SAXS_Kernel_dilute");
       }
   
       if (InputData->MagData_activate_flag == 0 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_NucSAS_Kernel_dilute");
           Atomistic_NucSAS_Kernel_dilute<<<(L + 255) / 256, 256>>>(Data->NucData_gpu, Data->XrayData_gpu,
                                                                    Data->SANSData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_NucSAS_Kernel_dilute");
       }
   
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_NuMagSAS_Kernel_dilute");
           Atomistic_NuMagSAS_Kernel_dilute<<<(L + 255) / 256, 256>>>(
               Data->NucData_gpu, Data->MagData_gpu, Data->XrayData_gpu, Data->SANSData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_NuMagSAS_Kernel_dilute");
       }
   
       // SAXS with structure data
       if (InputData->NucData_activate_flag == 0 && InputData->StructData_activate_flag == 1 &&
           InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_SAXS_Kernel");
           Atomistic_SAXS_Kernel<<<(L + 255) / 256, 256>>>(Data->XrayData_gpu, Data->StructData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_SAXS_Kernel");
       }
   
       if (InputData->MagData_activate_flag == 0 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_NucSAS_Kernel");
           Atomistic_NucSAS_Kernel<<<(L + 255) / 256, 256>>>(Data->NucData_gpu, Data->XrayData_gpu, Data->StructData_gpu,
                                                             Data->SANSData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_NucSAS_Kernel");
       }
   
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 0) {
           LogSystem::write("run: Atomistic_NuMagSAS_Kernel");
           Atomistic_NuMagSAS_Kernel<<<(L + 255) / 256, 256>>>(Data->NucData_gpu, Data->MagData_gpu, Data->XrayData_gpu,
                                                               Data->StructData_gpu, Data->SANSData_gpu,
                                                               Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_NuMagSAS_Kernel");
       }
   
       // SAXS with rotation data and without structure data
       if (InputData->NucData_activate_flag == 0 && InputData->StructData_activate_flag == 0 &&
           InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_SAXS_Kernel_RotDilute");
           Atomistic_SAXS_Kernel_RotDilute<<<(L + 255) / 256, 256>>>(Data->XrayData_gpu, Data->RotData_gpu,
                                                                     Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_SAXS_Kernel_RotDilute");
       }
   
       if (InputData->MagData_activate_flag == 0 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_NucSAS_Kernel_RotDilute");
           Atomistic_NucSAS_Kernel_RotDilute<<<(L + 255) / 256, 256>>>(
               Data->NucData_gpu, Data->XrayData_gpu, Data->RotData_gpu, Data->SANSData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_NucSAS_Kernel_RotDilute");
       }
   
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 0 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_NuMagSAS_Kernel_RotDilute");
           Atomistic_NuMagSAS_Kernel_RotDilute<<<(L + 255) / 256, 256>>>(Data->NucData_gpu, Data->MagData_gpu,
                                                                         Data->XrayData_gpu, Data->RotData_gpu,
                                                                         Data->SANSData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_NuMagSAS_Kernel_RotDilute");
       }
   
       // SAXS with structure and rotation data
       if (InputData->NucData_activate_flag == 0 && InputData->StructData_activate_flag == 1 &&
           InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_SAXS_Kernel_StructRot");
           Atomistic_SAXS_Kernel_StructRot<<<(L + 255) / 256, 256>>>(Data->XrayData_gpu, Data->StructData_gpu,
                                                                     Data->RotData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_SAXS_Kernel_StructRot");
       }
   
       if (InputData->MagData_activate_flag == 0 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_NucSAS_Kernel_StructRot");
           Atomistic_NucSAS_Kernel_StructRot<<<(L + 255) / 256, 256>>>(Data->NucData_gpu, Data->XrayData_gpu,
                                                                       Data->StructData_gpu, Data->RotData_gpu,
                                                                       Data->SANSData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_NucSAS_Kernel_StructRot");
       }
   
       if (InputData->MagData_activate_flag == 1 && InputData->NucData_activate_flag == 1 &&
           InputData->StructData_activate_flag == 1 && InputData->RotData_activate_flag == 1) {
           LogSystem::write("run: Atomistic_NuMagSAS_Kernel_StructRot");
           Atomistic_NuMagSAS_Kernel_StructRot<<<(L + 255) / 256, 256>>>(
               Data->NucData_gpu, Data->MagData_gpu, Data->XrayData_gpu, Data->StructData_gpu, Data->RotData_gpu,
               Data->SANSData_gpu, Data->SaxsData_gpu);
           CheckCUDAKernelRun("Atomistic_NuMagSAS_Kernel_StructRot");
       }
   }
   
   inline void SelectKernelRun(InputFileData* InputData, NuMagSANSData* Data) {
   
       bool use_combined_kernel = InputData->NucData_activate_flag && InputData->Xray_SLD_activate_flag;
       if ((InputData->NucData_activate_flag || InputData->MagData_activate_flag) && !use_combined_kernel) {
           SelectKernelRunMulti(InputData, &Data->NucData_gpu, &Data->MagData_gpu, &Data->StructData_gpu,
                                &Data->RotData_gpu, &Data->SANSData, &Data->SANSData_gpu);
       }
   
       if (InputData->Xray_SLD_activate_flag) {
           SelectSAXSKernelRun(InputData, Data);
       }
   }
