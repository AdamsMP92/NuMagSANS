
.. _program_listing_file_src_OutputData_SAXSData_NuMagSANSlib_SAXSDataTable.h:

Program Listing for File NuMagSANSlib_SAXSDataTable.h
=====================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_OutputData_SAXSData_NuMagSANSlib_SAXSDataTable.h>` (``src/OutputData/SAXSData/NuMagSANSlib_SAXSDataTable.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   #pragma once
   
   #include <string>
   #include <vector>
   
   #include "NuMagSANSlib_SAXSDataStruct.h"
   
   struct SAXSColumn {
       std::string name;
       const float* data;
       SAXSColumn(const std::string& n, const float* d) : name(n), data(d) {}
   };
   
   std::vector<SAXSColumn> build_SAXS2D_columns(SAXSData* Data) {
       std::vector<SAXSColumn> columns;
   
       columns.emplace_back("qz", Data->qz_2D);
       columns.emplace_back("qy", Data->qy_2D);
       columns.emplace_back("q", Data->q_2D);
       columns.emplace_back("theta", Data->theta_2D);
   
       columns.emplace_back("I_SAXS", Data->I_SAXS_2D);
   
       return columns;
   }
   
   std::vector<SAXSColumn> build_SAXS1D_columns(SAXSData* Data) {
       std::vector<SAXSColumn> columns;
   
       columns.emplace_back("q", Data->q_1D);
   
       columns.emplace_back("I_SAXS", Data->I_SAXS_1D);
   
       return columns;
   }
   
   std::vector<SAXSColumn> build_SAXSCorr1D_columns(SAXSData* Data, bool write_corr_1D, bool write_pair_dist_1D) {
       std::vector<SAXSColumn> columns;
   
       columns.emplace_back("r", Data->r_1D);
   
       if (write_pair_dist_1D)
           columns.emplace_back("p_SAXS", Data->p_SAXS);
   
       if (write_corr_1D)
           columns.emplace_back("c_SAXS", Data->c_SAXS);
   
       return columns;
   }
   
   std::vector<SAXSColumn> build_SAXSCorr2D_columns(SAXSData* Data) {
       std::vector<SAXSColumn> columns;
   
       columns.emplace_back("rz", Data->rz_2D);
       columns.emplace_back("ry", Data->ry_2D);
       columns.emplace_back("r", Data->r_2D);
       columns.emplace_back("alpha", Data->alpha_2D);
   
       columns.emplace_back("C_SAXS", Data->Corr_SAXS_2D);
   
       return columns;
   }
