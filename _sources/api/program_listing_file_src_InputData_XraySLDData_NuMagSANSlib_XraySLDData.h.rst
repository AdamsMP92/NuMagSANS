
.. _program_listing_file_src_InputData_XraySLDData_NuMagSANSlib_XraySLDData.h:

Program Listing for File NuMagSANSlib_XraySLDData.h
===================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_InputData_XraySLDData_NuMagSANSlib_XraySLDData.h>` (``src/InputData/XraySLDData/NuMagSANSlib_XraySLDData.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   // File         : NuMagSANSlib_XraySLDData.h
   // Author       : Michael Philipp ADAMS, M.Sc.
   // Company      : University of Luxembourg
   // Department   : Department of Physics and Materials Sciences
   // Group        : NanoMagnetism Group
   // Group Leader : Prof. Andreas Michels
   // Version      : 26 November 2024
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
   
   #include "NuMagSANSlib_XraySLDDataExplorer.h"
   
   using namespace std;
   
   struct XraySLDData {
   
       float* RotMat;  // rotation matrix R = [R0, R3, R6; R1, R4, R7; R2, R5, R8]
       float* x;       // position data x
       float* y;       // position data y
       float* z;       // position data z
       float* XraySLD; // X-ray scattering data
   
       unsigned long int* K;               // number of orientations
       unsigned long int* TotalAtomNumber; // total atom number
   
       unsigned int* NumberOfElements;
       unsigned long int* N_cum; // number of atoms in k-th object
       unsigned long int* N_act; // cummulated number of atoms from object to object
       unsigned long int* N_avg; // number of X-ray points
   };
   
   void allocate_XraySLDDataRAM(XraySLDData* XrayData, XraySLDDataProperties* XraySLDDataProp,
                                int XraySLDData_File_Index) {
       LogSystem::write("data file index: " + std::to_string(XraySLDData_File_Index));
       LogSystem::write("total atom number: " + std::to_string(XraySLDDataProp->TotalAtomNumber[0]));
   
       unsigned long int K = XraySLDDataProp->Number_Of_SubFolders;
       unsigned long int TotalAtomNumber = XraySLDDataProp->TotalAtomNumber[XraySLDData_File_Index - 1];
   
       XrayData->x = (float*)malloc(TotalAtomNumber * sizeof(float));
       XrayData->y = (float*)malloc(TotalAtomNumber * sizeof(float));
       XrayData->z = (float*)malloc(TotalAtomNumber * sizeof(float));
       XrayData->XraySLD = (float*)malloc(TotalAtomNumber * sizeof(float));
       XrayData->K = (unsigned long int*)malloc(sizeof(unsigned long int));
       XrayData->TotalAtomNumber = (unsigned long int*)malloc(sizeof(unsigned long int));
       XrayData->RotMat = (float*)malloc(9 * sizeof(float));
       XrayData->NumberOfElements = (unsigned int*)malloc(K * sizeof(int));
       XrayData->N_cum = (unsigned long int*)malloc(K * sizeof(unsigned long int));
       XrayData->N_act = (unsigned long int*)malloc(K * sizeof(unsigned long int));
       XrayData->N_avg = (unsigned long int*)malloc(sizeof(unsigned long int));
   
       if (!XrayData->x || !XrayData->y || !XrayData->z || !XrayData->XraySLD || !XrayData->N_avg || !XrayData->K ||
           !XrayData->TotalAtomNumber || !XrayData->RotMat) {
           perror("Memory alloation failed");
           exit(EXIT_FAILURE);
       }
   
       *XrayData->N_avg = 0;
       *XrayData->K = K;
       *XrayData->TotalAtomNumber = TotalAtomNumber;
   
       for (unsigned long int i = 0; i < TotalAtomNumber; i++) {
           XrayData->x[i] = 0.0;
           XrayData->y[i] = 0.0;
           XrayData->z[i] = 0.0;
           XrayData->XraySLD[i] = 0.0;
       }
   
       for (unsigned int i = 0; i < K; i++) {
           XrayData->NumberOfElements[i] = XraySLDDataProp->NumberOfElements[i][XraySLDData_File_Index - 1];
           XrayData->N_cum[i] = 0;
           XrayData->N_act[i] = 0;
       }
   }
   
   void allocate_XraySLDDataGPU(XraySLDData* XrayData, XraySLDData* XrayData_gpu, int XraySLDData_File_Index) {
   
       unsigned long int TotalAtomNumber = *XrayData->TotalAtomNumber;
   
       cudaMalloc(&XrayData_gpu->x, TotalAtomNumber * sizeof(float));
       cudaMalloc(&XrayData_gpu->y, TotalAtomNumber * sizeof(float));
       cudaMalloc(&XrayData_gpu->z, TotalAtomNumber * sizeof(float));
       cudaMalloc(&XrayData_gpu->XraySLD, TotalAtomNumber * sizeof(float));
       cudaMalloc(&XrayData_gpu->K, sizeof(unsigned long int));
       cudaMalloc(&XrayData_gpu->TotalAtomNumber, sizeof(unsigned long int));
       cudaMalloc(&XrayData_gpu->RotMat, 9 * sizeof(float));
       cudaMalloc(&XrayData_gpu->NumberOfElements, *XrayData->K * sizeof(unsigned int));
       cudaMalloc(&XrayData_gpu->N_cum, *XrayData->K * sizeof(unsigned long int));
       cudaMalloc(&XrayData_gpu->N_act, *XrayData->K * sizeof(unsigned long int));
       cudaMalloc(&XrayData_gpu->N_avg, sizeof(unsigned long int));
   
       cudaMemcpy(XrayData_gpu->N_avg, XrayData->N_avg, sizeof(unsigned long int), cudaMemcpyHostToDevice);
       cudaMemcpy(XrayData_gpu->K, XrayData->K, sizeof(unsigned long int), cudaMemcpyHostToDevice);
       cudaMemcpy(XrayData_gpu->TotalAtomNumber, XrayData->TotalAtomNumber, sizeof(unsigned long int),
                  cudaMemcpyHostToDevice);
       cudaMemcpy(XrayData_gpu->RotMat, XrayData->RotMat, 9 * sizeof(float), cudaMemcpyHostToDevice);
       cudaMemcpy(XrayData_gpu->NumberOfElements, XrayData->NumberOfElements, *XrayData->K * sizeof(unsigned int),
                  cudaMemcpyHostToDevice);
       cudaMemcpy(XrayData_gpu->N_cum, XrayData->N_cum, *XrayData->K * sizeof(unsigned long int), cudaMemcpyHostToDevice);
       cudaMemcpy(XrayData_gpu->N_act, XrayData->N_act, *XrayData->K * sizeof(unsigned long int), cudaMemcpyHostToDevice);
   
       LogSystem::write("");
       // copy data from Host to Device
       LogSystem::write("copy XraySLDData from RAM to GPU...");
       cudaMemcpy(XrayData_gpu->x, XrayData->x, TotalAtomNumber * sizeof(float), cudaMemcpyHostToDevice);
       LogSystem::write("  x done...");
       cudaMemcpy(XrayData_gpu->y, XrayData->y, TotalAtomNumber * sizeof(float), cudaMemcpyHostToDevice);
       LogSystem::write("  y done...");
       cudaMemcpy(XrayData_gpu->z, XrayData->z, TotalAtomNumber * sizeof(float), cudaMemcpyHostToDevice);
       LogSystem::write("  z done...");
       cudaMemcpy(XrayData_gpu->XraySLD, XrayData->XraySLD, TotalAtomNumber * sizeof(float), cudaMemcpyHostToDevice);
       LogSystem::write("  XraySLD done...");
       LogSystem::write("");
       LogSystem::write("data loaded...");
       LogSystem::write("");
   }
   
   void read_XraySLDData(XraySLDData* XrayData, XraySLDDataProperties* XraySLDDataProp, InputFileData* InputData,
                         int XraySLDData_File_Index) {
   
       LogSystem::write("");
       LogSystem::write("load XraySLDData...");
   
       unsigned long int K = *XrayData->K;
   
       for (int i = 0; i < 9; i++) {
           XrayData->RotMat[i] = InputData->RotMat[i];
       }
   
       string filename;
       unsigned long int n = 0;
       float x_buf, y_buf, z_buf, XraySLD_buf;
       ifstream fin;
       float x_mean = 0.0;
       float y_mean = 0.0;
       float z_mean = 0.0;
   
       unsigned long int N_act = 0;
       unsigned long int N_cum = 0;
   
       for (unsigned long int k = 1; k <= K; k++) {
   
           N_act = XrayData->NumberOfElements[k - 1];
           XrayData->N_act[k - 1] = N_act;
   
           filename = XraySLDDataProp->GlobalFolderPath + "/" + XraySLDDataProp->SubFolderNames_Nom + "_" + to_string(k) +
                      "/" + XraySLDDataProp->SubFolder_FileNames_Nom + "_" + to_string(XraySLDData_File_Index) + "." +
                      XraySLDDataProp->SubFolder_FileNames_Type;
   
           LogSystem::write(filename);
   
           fin.open(filename);
           n = 0;
           x_mean = 0.0;
           y_mean = 0.0;
           z_mean = 0.0;
   
           // read in the data and calculate the spatial average position
           while (fin >> x_buf >> y_buf >> z_buf >> XraySLD_buf) {
   
               XrayData->x[n + N_cum] = x_buf * InputData->XYZ_Unit_Factor;
               XrayData->y[n + N_cum] = y_buf * InputData->XYZ_Unit_Factor;
               XrayData->z[n + N_cum] = z_buf * InputData->XYZ_Unit_Factor;
               XrayData->XraySLD[n + N_cum] = XraySLD_buf;
   
               x_mean += XrayData->x[n + N_cum] / N_act;
               y_mean += XrayData->y[n + N_cum] / N_act;
               z_mean += XrayData->z[n + N_cum] / N_act;
   
               n += 1;
           }
           fin.close();
   
           // centering of the xyz-data set
           for (int l = 0; l < N_act; l++) {
               XrayData->x[l + N_cum] = XrayData->x[l + N_cum] - x_mean;
               XrayData->y[l + N_cum] = XrayData->y[l + N_cum] - y_mean;
               XrayData->z[l + N_cum] = XrayData->z[l + N_cum] - z_mean;
           }
   
           N_cum += N_act;
           if (k < K) {
               XrayData->N_cum[k] = N_cum;
           }
           LogSystem::write("N_act: " + std::to_string(N_act) + ", " + "N_cum: " + std::to_string(N_cum));
       }
   
       *XrayData->N_avg = (unsigned long int)(((float)N_cum) / ((float)K));
       LogSystem::write("N_avg: " + std::to_string(*XrayData->N_avg));
       LogSystem::write("read (x,y,z,XraySLD) data finished...");
   }
   
   void replication_read_XraySLDData(XraySLDData* XrayData, XraySLDDataProperties* XraySLDDataProp,
                                     InputFileData* InputData, int XraySLDData_File_Index) {
   
       LogSystem::write("");
       LogSystem::write("load replicated XraySLDData...");
   
       unsigned long int K = *XrayData->K;
   
       for (int i = 0; i < 9; i++) {
           XrayData->RotMat[i] = InputData->RotMat[i];
       }
   
       string filename;
       unsigned long int n = 0;
       float x_buf, y_buf, z_buf, XraySLD_buf;
       ifstream fin;
       float x_mean = 0.0;
       float y_mean = 0.0;
       float z_mean = 0.0;
   
       unsigned long int N_act = XrayData->NumberOfElements[0];
       unsigned long int N_cum = 0;
   
       filename = XraySLDDataProp->GlobalFolderPath + "/" + XraySLDDataProp->SubFolderNames_Nom + "_1" + "/" +
                  XraySLDDataProp->SubFolder_FileNames_Nom + "_" + to_string(XraySLDData_File_Index) + "." +
                  XraySLDDataProp->SubFolder_FileNames_Type;
   
       LogSystem::write(filename);
   
       std::vector<float> x_template(N_act);
       std::vector<float> y_template(N_act);
       std::vector<float> z_template(N_act);
       std::vector<float> xray_sld_template(N_act);
   
       fin.open(filename);
       n = 0;
   
       while (fin >> x_buf >> y_buf >> z_buf >> XraySLD_buf) {
   
           x_template[n] = x_buf * InputData->XYZ_Unit_Factor;
           y_template[n] = y_buf * InputData->XYZ_Unit_Factor;
           z_template[n] = z_buf * InputData->XYZ_Unit_Factor;
           xray_sld_template[n] = XraySLD_buf;
   
           x_mean += x_template[n] / N_act;
           y_mean += y_template[n] / N_act;
           z_mean += z_template[n] / N_act;
   
           n += 1;
       }
       fin.close();
   
       for (unsigned long int l = 0; l < N_act; l++) {
           x_template[l] = x_template[l] - x_mean;
           y_template[l] = y_template[l] - y_mean;
           z_template[l] = z_template[l] - z_mean;
       }
   
       for (unsigned long int k = 1; k <= K; k++) {
   
           XrayData->N_act[k - 1] = N_act;
   
           for (unsigned long int l = 0; l < N_act; l++) {
               XrayData->x[l + N_cum] = x_template[l];
               XrayData->y[l + N_cum] = y_template[l];
               XrayData->z[l + N_cum] = z_template[l];
               XrayData->XraySLD[l + N_cum] = xray_sld_template[l];
           }
   
           N_cum += N_act;
           if (k < K) {
               XrayData->N_cum[k] = N_cum;
           }
           LogSystem::write("replicated object " + std::to_string(k) + ": N_act: " + std::to_string(N_act) + ", " +
                            "N_cum: " + std::to_string(N_cum));
       }
   
       *XrayData->N_avg = (unsigned long int)(((float)N_cum) / ((float)K));
       LogSystem::write("N_avg: " + std::to_string(*XrayData->N_avg));
       LogSystem::write("read replicated (x,y,z,XraySLD) data finished...");
   }
   
   void init_XraySLDData(XraySLDData* XrayData, XraySLDData* XrayData_gpu, XraySLDDataProperties* XraySLDDataProp,
                         InputFileData* InputData, int XraySLDData_File_Index) {
   
       allocate_XraySLDDataRAM(XrayData, XraySLDDataProp, XraySLDData_File_Index);
       if (InputData->Xray_SLD_ReplicationImport_flag) {
           replication_read_XraySLDData(XrayData, XraySLDDataProp, InputData, XraySLDData_File_Index);
       } else {
           read_XraySLDData(XrayData, XraySLDDataProp, InputData, XraySLDData_File_Index);
       }
       allocate_XraySLDDataGPU(XrayData, XrayData_gpu, XraySLDData_File_Index);
   }
   
   void free_XraySLDData(XraySLDData* XrayData, XraySLDData* XrayData_gpu) {
   
       LogSystem::write("free XraySLDData...");
   
       //  cudaError_t err;
   
       free(XrayData->x);
       free(XrayData->y);
       free(XrayData->z);
       free(XrayData->XraySLD);
       free(XrayData->K);
       free(XrayData->TotalAtomNumber);
       free(XrayData->RotMat);
       free(XrayData->NumberOfElements);
       free(XrayData->N_cum);
       free(XrayData->N_act);
       free(XrayData->N_avg);
   
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->x);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->y);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->z);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->XraySLD);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->K);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->TotalAtomNumber);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->RotMat);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->NumberOfElements);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->N_cum);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->N_act);
       cudaDeviceSynchronize();
       cudaFree(XrayData_gpu->N_avg);
       cudaDeviceSynchronize();
   
       LogSystem::write("free XraySLDData finished.");
   }
   
   void disp_XraySLDData(XraySLDData* XrayData) {
       for (int k = 0; k < *XrayData->TotalAtomNumber; k++) {
           cout << XrayData->x[k] << " " << XrayData->y[k] << " " << XrayData->z[k] << " " << XrayData->XraySLD[k] << " "
                << "\n";
       }
   }
