
.. _program_listing_file_src_OutputData_SAXSData_NuMagSANSlib_SAXSData.h:

Program Listing for File NuMagSANSlib_SAXSData.h
================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_OutputData_SAXSData_NuMagSANSlib_SAXSData.h>` (``src/OutputData/SAXSData/NuMagSANSlib_SAXSData.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   // File         : NuMagSANSlib_SAXSData.h
   // Author       : Michael Philipp ADAMS, M.Sc.
   // Company      : University of Luxembourg
   // Department   : Department of Physics and Materials Sciences
   // Group        : NanoMagnetism Group
   // Group Leader : Prof. Andreas Michels
   // Version      : 28 November 2024
   // OS           : Linux Ubuntu
   // Language     : CUDA C++
   
   #include <iostream>
   #include <fstream>
   #include <sstream>
   #include <sys/stat.h>
   #include <sys/types.h>
   #include <math.h>
   #include <string>
   #include <vector>
   #include <stdlib.h>
   #include <time.h>
   #include <cuda_runtime.h>
   #include <cublas_v2.h>
   #include <stdexcept>
   #include <math.h>
   #include <chrono>
   #include <dirent.h>
   #include <unistd.h>
   #include <filesystem>
   #include <iomanip>
   
   #include "NuMagSANSlib_SAXSDataStruct.h"
   #include "NuMagSANSlib_SAXSData2csv.h"
   #include "NuMagSANSlib_SAXSData2hdf5.h"
   
   using namespace std;
   
   // #################################################################################################################################################
   
   struct SAXSScalingFactors {
   
       float SAXS_SF; // physical scaling factor for the SAXS cross section
       float SAXS_Corr_SF;
       float SAXS_PairDist_SF;
       float SAXS_Corr_2D_SF;
   };
   
   // #################################################################################################################################################
   void init_SAXSScalingFactors(SAXSScalingFactors* ScalFactors, InputFileData* InputData, XraySLDData* XrayData,
                                SAXSData* Data) {
   
       float xray_length_scale = 1e-15; // convert the supplied scattering lengths from femtometres to metres
       float V = InputData->Scattering_Volume_V;
       unsigned long int W = *XrayData->TotalAtomNumber;
       unsigned long int N_avg = *XrayData->N_avg;
   
       ScalFactors->SAXS_SF = ((float)W) * ((float)N_avg) * powf(xray_length_scale, 2) / V * 1e-2;
       ScalFactors->SAXS_Corr_SF = ScalFactors->SAXS_SF * 1e-7;
       ScalFactors->SAXS_PairDist_SF = ScalFactors->SAXS_SF * 1e-7;
       ScalFactors->SAXS_Corr_2D_SF = ScalFactors->SAXS_SF * (*Data->dr) * (*Data->dtheta);
   
       LogSystem::write("SAXS cross section scaling factor: " + std::to_string(ScalFactors->SAXS_SF));
       LogSystem::write("SAXS correlation function scaling factor: " + std::to_string(ScalFactors->SAXS_Corr_SF));
       LogSystem::write("SAXS pair distance scaling factor: " + std::to_string(ScalFactors->SAXS_PairDist_SF));
       LogSystem::write("SAXS correlation function 2D scaling factor: " + std::to_string(ScalFactors->SAXS_Corr_2D_SF));
       LogSystem::write("");
   }
   
   // ###########################################################################################################################################
   void scale_SAXSData(SAXSScalingFactors* ScalFactors, SAXSData* Data, InputFileData* InputData) {
   
       LogSystem::write("");
       LogSystem::write("scale SAXS data...");
       LogSystem::write("");
   
       for (unsigned long int l = 0; l < (InputData->N_q) * (InputData->N_theta); l++) {
   
           // SAXS cross section
           Data->I_SAXS_2D[l] = Data->I_SAXS_2D[l] * ScalFactors->SAXS_SF;
       }
   
       for (unsigned long int l = 0; l < (InputData->N_q); l++) {
   
           // SAXS cross section
           Data->I_SAXS_1D[l] = Data->I_SAXS_1D[l] * ScalFactors->SAXS_SF;
       }
   
       for (unsigned long int l = 0; l < (InputData->N_r) * (InputData->N_alpha); l++) {
   
           Data->Corr_SAXS_2D[l] = Data->Corr_SAXS_2D[l] * ScalFactors->SAXS_Corr_2D_SF;
       }
   
       for (unsigned long int l = 0; l < (InputData->N_r); l++) {
   
           Data->p_SAXS[l] = Data->p_SAXS[l] * ScalFactors->SAXS_PairDist_SF;
           Data->c_SAXS[l] = Data->c_SAXS[l] * ScalFactors->SAXS_Corr_SF;
       }
   }
   
   // ##########################################################################################################################
   void allocate_SAXSData_RAM(InputFileData* InputData, SAXSData* Data) {
   
       Data->N_q = (unsigned int*)malloc(sizeof(unsigned int));
       Data->N_theta = (unsigned int*)malloc(sizeof(unsigned int));
       Data->N_r = (unsigned int*)malloc(sizeof(unsigned int));
       Data->N_alpha = (unsigned int*)malloc(sizeof(unsigned int));
   
       *Data->N_q = InputData->N_q;
       *Data->N_theta = InputData->N_theta;
       *Data->N_r = InputData->N_r;
       *Data->N_alpha = InputData->N_alpha;
   
       Data->q_min = (float*)malloc(sizeof(float));
       Data->q_max = (float*)malloc(sizeof(float));
       Data->r_max = (float*)malloc(sizeof(float));
       Data->dq = (float*)malloc(sizeof(float));
       Data->dtheta = (float*)malloc(sizeof(float));
       Data->dr = (float*)malloc(sizeof(float));
       Data->dalpha = (float*)malloc(sizeof(float));
   
       *Data->q_min = InputData->q_min;
       *Data->q_max = InputData->q_max;
       *Data->r_max = InputData->r_max;
       *Data->dq = (InputData->q_max - InputData->q_min) / ((float)InputData->N_q - 1.0);
       *Data->dr = (InputData->r_max) / ((float)InputData->N_r - 1.0);
       *Data->dtheta = (2.0 * M_PI) / ((float)InputData->N_theta - 1.0);
       *Data->dalpha = (2.0 * M_PI) / ((float)InputData->N_alpha - 1.0);
   
       unsigned int L = (InputData->N_q) * (InputData->N_theta);
   
       Data->q_2D = (float*)malloc(L * sizeof(float));
       Data->theta_2D = (float*)malloc(L * sizeof(float));
       Data->qy_2D = (float*)malloc(L * sizeof(float));
       Data->qz_2D = (float*)malloc(L * sizeof(float));
       Data->I_SAXS_2D = (float*)malloc(L * sizeof(float));
   
       Data->q_1D = (float*)malloc((InputData->N_q) * sizeof(float));
       Data->I_SAXS_1D = (float*)malloc((InputData->N_q) * sizeof(float));
   
       for (unsigned int i = 0; i < InputData->N_q; i++) {
   
           Data->q_1D[i] = InputData->q_min + i * (*Data->dq);
           Data->I_SAXS_1D[i] = 0.0;
   
           for (unsigned int j = 0; j < InputData->N_theta; j++) {
   
               Data->q_2D[j + i * (InputData->N_theta)] = Data->q_1D[i];
               Data->theta_2D[j + i * (InputData->N_theta)] = j * (*Data->dtheta);
               Data->qy_2D[j + i * (InputData->N_theta)] = Data->q_1D[i] * sinf(j * (*Data->dtheta));
               Data->qz_2D[j + i * (InputData->N_theta)] = Data->q_1D[i] * cosf(j * (*Data->dtheta));
   
               Data->I_SAXS_2D[j + i * (InputData->N_theta)] = 0.0;
           }
       }
   
       L = (InputData->N_r) * (InputData->N_alpha);
   
       Data->r_2D = (float*)malloc(L * sizeof(float));
       Data->alpha_2D = (float*)malloc(L * sizeof(float));
       Data->ry_2D = (float*)malloc(L * sizeof(float));
       Data->rz_2D = (float*)malloc(L * sizeof(float));
   
       Data->Corr_SAXS_2D = (float*)malloc(L * sizeof(float));
   
       Data->r_1D = (float*)malloc((InputData->N_r) * sizeof(float));
       Data->p_SAXS = (float*)malloc((InputData->N_r) * sizeof(float));
       Data->c_SAXS = (float*)malloc((InputData->N_r) * sizeof(float));
   
       for (unsigned int i = 0; i < InputData->N_r; i++) {
   
           Data->r_1D[i] = i * (*Data->dr);
           Data->p_SAXS[i] = 0.0;
           Data->c_SAXS[i] = 0.0;
   
           for (unsigned int j = 0; j < InputData->N_alpha; j++) {
   
               Data->r_2D[j + i * (InputData->N_alpha)] = i * (*Data->dr);
               Data->alpha_2D[j + i * (InputData->N_alpha)] = j * (*Data->dalpha);
               Data->ry_2D[j + i * (InputData->N_alpha)] = Data->r_1D[i] * sinf(j * (*Data->dalpha));
               Data->rz_2D[j + i * (InputData->N_alpha)] = Data->r_1D[i] * cosf(j * (*Data->dalpha));
   
               Data->Corr_SAXS_2D[j + i * (InputData->N_alpha)] = 0.0;
           }
       }
   }
   
   // ####################################################################################################################################
   void allocate_SAXSData_GPU(SAXSData* Data, SAXSData* Data_gpu) {
   
       cudaMalloc(&Data_gpu->N_q, sizeof(unsigned int));
       cudaMalloc(&Data_gpu->N_theta, sizeof(unsigned int));
       cudaMalloc(&Data_gpu->N_r, sizeof(unsigned int));
       cudaMalloc(&Data_gpu->N_alpha, sizeof(unsigned int));
   
       cudaMemcpy(Data_gpu->N_q, Data->N_q, sizeof(unsigned int), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->N_theta, Data->N_theta, sizeof(unsigned int), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->N_r, Data->N_r, sizeof(unsigned int), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->N_alpha, Data->N_alpha, sizeof(unsigned int), cudaMemcpyHostToDevice);
   
       cudaMalloc(&Data_gpu->q_min, sizeof(float));
       cudaMalloc(&Data_gpu->q_max, sizeof(float));
       cudaMalloc(&Data_gpu->r_max, sizeof(float));
   
       cudaMemcpy(Data_gpu->q_min, Data->q_min, sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->q_max, Data->q_max, sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->r_max, Data->r_max, sizeof(float), cudaMemcpyHostToDevice);
   
       cudaMalloc(&Data_gpu->dq, sizeof(float));
       cudaMalloc(&Data_gpu->dtheta, sizeof(float));
       cudaMalloc(&Data_gpu->dr, sizeof(float));
       cudaMalloc(&Data_gpu->dalpha, sizeof(float));
   
       cudaMemcpy(Data_gpu->dq, Data->dq, sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->dtheta, Data->dtheta, sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->dr, Data->dr, sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->dalpha, Data->dalpha, sizeof(float), cudaMemcpyHostToDevice);
   
       unsigned int L = (*Data->N_q) * (*Data->N_theta);
   
       cudaMalloc(&Data_gpu->q_2D, L * sizeof(float));
       cudaMalloc(&Data_gpu->theta_2D, L * sizeof(float));
       cudaMalloc(&Data_gpu->qy_2D, L * sizeof(float));
       cudaMalloc(&Data_gpu->qz_2D, L * sizeof(float));
       cudaMalloc(&Data_gpu->I_SAXS_2D, L * sizeof(float));
   
       cudaMalloc(&Data_gpu->q_1D, (*Data->N_q) * sizeof(float));
       cudaMalloc(&Data_gpu->I_SAXS_1D, (*Data->N_q) * sizeof(float));
   
       cudaMemcpy(Data_gpu->q_2D, Data->q_2D, L * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->theta_2D, Data->theta_2D, L * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->qy_2D, Data->qy_2D, L * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->qz_2D, Data->qz_2D, L * sizeof(float), cudaMemcpyHostToDevice);
   
       cudaMemcpy(Data_gpu->I_SAXS_2D, Data->I_SAXS_2D, L * sizeof(float), cudaMemcpyHostToDevice);
   
       cudaMemcpy(Data_gpu->q_1D, Data->q_1D, (*Data->N_q) * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->I_SAXS_1D, Data->I_SAXS_1D, (*Data->N_q) * sizeof(float), cudaMemcpyHostToDevice);
   
       L = (*Data->N_r) * (*Data->N_alpha);
   
       cudaMalloc(&Data_gpu->r_2D, L * sizeof(float));
       cudaMalloc(&Data_gpu->alpha_2D, L * sizeof(float));
       cudaMalloc(&Data_gpu->ry_2D, L * sizeof(float));
       cudaMalloc(&Data_gpu->rz_2D, L * sizeof(float));
   
       cudaMalloc(&Data_gpu->Corr_SAXS_2D, L * sizeof(float));
       cudaMalloc(&Data_gpu->p_SAXS, (*Data->N_r) * sizeof(float));
       cudaMalloc(&Data_gpu->c_SAXS, (*Data->N_r) * sizeof(float));
       cudaMalloc(&Data_gpu->r_1D, (*Data->N_r) * sizeof(float));
   
       cudaMemcpy(Data_gpu->r_2D, Data->r_2D, L * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->alpha_2D, Data->alpha_2D, L * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->ry_2D, Data->ry_2D, L * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->rz_2D, Data->rz_2D, L * sizeof(float), cudaMemcpyHostToDevice);
   
       cudaMemcpy(Data_gpu->Corr_SAXS_2D, Data->Corr_SAXS_2D, L * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->p_SAXS, Data->p_SAXS, (*Data->N_r) * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->c_SAXS, Data->c_SAXS, (*Data->N_r) * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(Data_gpu->r_1D, Data->r_1D, (*Data->N_r) * sizeof(float), cudaMemcpyHostToDevice);
   }
   
   // ###########################################################################################################################################
   void init_SAXSData(InputFileData* InputData, SAXSData* Data, SAXSData* Data_gpu) {
   
       allocate_SAXSData_RAM(InputData, Data);
       allocate_SAXSData_GPU(Data, Data_gpu);
   }
   
   // ###########################################################################################################################################
   void copyGPU2RAM_SAXSData(SAXSData* Data, SAXSData* Data_gpu) {
   
       cudaDeviceSynchronize();
   
       LogSystem::write("");
       LogSystem::write("copy SAXS data from GPU to RAM...");
       LogSystem::write("");
   
       unsigned int L = (*Data->N_q) * (*Data->N_theta);
   
       cudaMemcpy(Data->qy_2D, Data_gpu->qy_2D, L * sizeof(float), cudaMemcpyDeviceToHost);
       cudaMemcpy(Data->qz_2D, Data_gpu->qz_2D, L * sizeof(float), cudaMemcpyDeviceToHost);
   
       cudaMemcpy(Data->I_SAXS_2D, Data_gpu->I_SAXS_2D, L * sizeof(float), cudaMemcpyDeviceToHost);
   
       cudaMemcpy(Data->I_SAXS_1D, Data_gpu->I_SAXS_1D, (*Data->N_q) * sizeof(float), cudaMemcpyDeviceToHost);
   
       L = (*Data->N_r) * (*Data->N_alpha);
   
       cudaMemcpy(Data->Corr_SAXS_2D, Data_gpu->Corr_SAXS_2D, L * sizeof(float), cudaMemcpyDeviceToHost);
       cudaMemcpy(Data->p_SAXS, Data_gpu->p_SAXS, (*Data->N_r) * sizeof(float), cudaMemcpyDeviceToHost);
       cudaMemcpy(Data->c_SAXS, Data_gpu->c_SAXS, (*Data->N_r) * sizeof(float), cudaMemcpyDeviceToHost);
   }
   
   void free_SAXSData(SAXSData* Data, SAXSData* Data_gpu) {
   
       LogSystem::write("free SAXS data...");
   
       free(Data->N_q);
       free(Data->N_theta);
       free(Data->N_r);
       free(Data->N_alpha);
   
       free(Data->q_min);
       free(Data->q_max);
       free(Data->r_max);
       free(Data->dq);
       free(Data->dtheta);
       free(Data->dr);
       free(Data->dalpha);
   
       free(Data->qy_2D);
       free(Data->qz_2D);
       free(Data->q_2D);
       free(Data->theta_2D);
   
       free(Data->ry_2D);
       free(Data->rz_2D);
       free(Data->r_2D);
       free(Data->alpha_2D);
   
       free(Data->q_1D);
       free(Data->r_1D);
   
       free(Data->I_SAXS_2D);
       free(Data->Corr_SAXS_2D);
       free(Data->I_SAXS_1D);
       free(Data->p_SAXS);
       free(Data->c_SAXS);
   
       cudaDeviceSynchronize();
       cudaFree(Data_gpu->N_q);
       cudaFree(Data_gpu->N_theta);
       cudaFree(Data_gpu->N_r);
       cudaFree(Data_gpu->N_alpha);
       cudaDeviceSynchronize();
   
       cudaFree(Data_gpu->q_min);
       cudaFree(Data_gpu->q_max);
       cudaFree(Data_gpu->r_max);
       cudaFree(Data_gpu->dq);
       cudaFree(Data_gpu->dtheta);
       cudaFree(Data_gpu->dr);
       cudaFree(Data_gpu->dalpha);
       cudaDeviceSynchronize();
   
       cudaFree(Data_gpu->qy_2D);
       cudaFree(Data_gpu->qz_2D);
       cudaFree(Data_gpu->q_2D);
       cudaFree(Data_gpu->theta_2D);
       cudaDeviceSynchronize();
   
       cudaFree(Data_gpu->ry_2D);
       cudaFree(Data_gpu->rz_2D);
       cudaFree(Data_gpu->r_2D);
       cudaFree(Data_gpu->alpha_2D);
       cudaDeviceSynchronize();
   
       cudaFree(Data_gpu->q_1D);
       cudaFree(Data_gpu->r_1D);
       cudaDeviceSynchronize();
   
       cudaFree(Data_gpu->I_SAXS_2D);
       cudaDeviceSynchronize();
       cudaFree(Data_gpu->Corr_SAXS_2D);
       cudaDeviceSynchronize();
       cudaFree(Data_gpu->I_SAXS_1D);
       cudaDeviceSynchronize();
       cudaFree(Data_gpu->p_SAXS);
       cudaDeviceSynchronize();
       cudaFree(Data_gpu->c_SAXS);
       cudaDeviceSynchronize();
   
       LogSystem::write("free SAXS data finished.");
   }
