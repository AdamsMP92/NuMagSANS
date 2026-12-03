
.. _program_listing_file_src_OutputData_SAXSData_NuMagSANSlib_SAXSDataStruct.h:

Program Listing for File NuMagSANSlib_SAXSDataStruct.h
======================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_OutputData_SAXSData_NuMagSANSlib_SAXSDataStruct.h>` (``src/OutputData/SAXSData/NuMagSANSlib_SAXSDataStruct.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   #pragma once
   
   struct SAXSData {
   
       unsigned int* N_q;     // number of q-values
       unsigned int* N_theta; // number of theta-values
       unsigned int* N_r;     // number of r-values
       unsigned int* N_alpha; // number of alpha-values
   
       float* q_min; // minimum q-value
       float* q_max; // maximum q-value
       float* r_max; // maximum r-value
   
       float* dq;     // step-size of q
       float* dtheta; // step-size of theta
       float* dr;     // step-size of r
       float* dalpha; // step-size of alpha
   
       float* qy_2D;    // 2D qy-scattering vector
       float* qz_2D;    // 2D qz-scattering vector
       float* q_2D;     // 2D q-scattering vector
       float* theta_2D; // 2D theta-scattering vector
   
       float* ry_2D;    // 2D ry-correlation space coordinate
       float* rz_2D;    // 2D rz-correlation space coordinate
       float* r_2D;     // 2D r-correlation space coordinate
       float* alpha_2D; // 2D angle-correlation space coordinate
   
       float* q_1D; // 1D scattering vector
       float* r_1D; // 1D correlation space coordinate
   
       float* I_SAXS_2D; // SAXS cross section
       float* Corr_SAXS_2D;
       float* I_SAXS_1D;
       float* p_SAXS;
       float* c_SAXS;
   };
