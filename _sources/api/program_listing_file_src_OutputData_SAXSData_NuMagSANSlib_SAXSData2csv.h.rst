
.. _program_listing_file_src_OutputData_SAXSData_NuMagSANSlib_SAXSData2csv.h:

Program Listing for File NuMagSANSlib_SAXSData2csv.h
====================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_OutputData_SAXSData_NuMagSANSlib_SAXSData2csv.h>` (``src/OutputData/SAXSData/NuMagSANSlib_SAXSData2csv.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   #pragma once
   
   #include "NuMagSANSlib_SAXSDataTable.h"
   
   void writeSAXSCSV(const std::string& filename, unsigned long length, const std::vector<SAXSColumn>& columns) {
       std::ofstream fout(filename);
       if (!fout.is_open()) {
           throw std::runtime_error("Could not open file: " + filename);
       }
   
       // Header
       for (size_t i = 0; i < columns.size(); ++i) {
           fout << columns[i].name;
           if (i < columns.size() - 1)
               fout << ",";
       }
       fout << "\n";
   
       // Data
       for (unsigned long n = 0; n < length; ++n) {
           for (size_t i = 0; i < columns.size(); ++i) {
               fout << columns[i].data[n];
               if (i < columns.size() - 1)
                   fout << ",";
           }
           fout << "\n";
       }
   
       fout.close();
   }
   
   void write2CSVtable_SAXSData(InputFileData* InputData, SAXSData* Data, int Data_File_Index, bool write_2D,
                                bool write_1D, int StructData_File_Index = 0, int RotData_File_Index = 0,
                                bool write_corr_1D = false, bool write_corr_2D = false, bool write_pair_dist_1D = false) {
       LogSystem::write("");
       LogSystem::write("write SAXS data to csv-files...");
   
       std::string target_foldername = InputData->SANSDataFoldername + "/SAXS_" + std::to_string(Data_File_Index) + "/";
   
       if (StructData_File_Index > 0) {
           target_foldername += "StructData_" + std::to_string(StructData_File_Index) + "/";
       }
   
       if (RotData_File_Index > 0) {
           target_foldername += "RotData_" + std::to_string(RotData_File_Index) + "/";
       }
   
       // mkdir(target_foldername.c_str(), 0777);
       std::filesystem::create_directories(target_foldername);
   
       // ------------------- SAXS2D -------------------
       if (write_2D) {
           unsigned long L = (*Data->N_q) * (*Data->N_theta);
   
           auto columns = build_SAXS2D_columns(Data);
   
           writeSAXSCSV(target_foldername + "SAXS2D.csv", L, columns);
   
           LogSystem::write("SAXS2D finished...");
       }
   
       // ------------------- SAXS1D -------------------
       if (write_1D) {
           auto columns = build_SAXS1D_columns(Data);
   
           writeSAXSCSV(target_foldername + "SAXS1D.csv", (*Data->N_q), columns);
   
           LogSystem::write("SAXS1D finished...");
       }
   
       // ------------------- Corr1D -------------------
       if (write_corr_1D || write_pair_dist_1D) {
           auto columns = build_SAXSCorr1D_columns(Data, write_corr_1D, write_pair_dist_1D);
   
           writeSAXSCSV(target_foldername + "Corr1D.csv", (*Data->N_r), columns);
   
           LogSystem::write("Corr1D finished...");
       }
   
       // ------------------- Corr2D -------------------
       if (write_corr_2D) {
           unsigned long L = (*Data->N_r) * (*Data->N_alpha);
   
           auto columns = build_SAXSCorr2D_columns(Data);
   
           writeSAXSCSV(target_foldername + "Corr2D.csv", L, columns);
   
           LogSystem::write("Corr2D finished...");
       }
   }
