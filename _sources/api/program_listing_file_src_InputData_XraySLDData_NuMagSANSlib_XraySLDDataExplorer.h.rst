
.. _program_listing_file_src_InputData_XraySLDData_NuMagSANSlib_XraySLDDataExplorer.h:

Program Listing for File NuMagSANSlib_XraySLDDataExplorer.h
===========================================================

|exhale_lsh| :ref:`Return to documentation for file <file_src_InputData_XraySLDData_NuMagSANSlib_XraySLDDataExplorer.h>` (``src/InputData/XraySLDData/NuMagSANSlib_XraySLDDataExplorer.h``)

.. |exhale_lsh| unicode:: U+021B0 .. UPWARDS ARROW WITH TIP LEFTWARDS

.. code-block:: cpp

   // File         : NuMagSANSlib_XraySLDDataExplorer.h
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
   #include <limits.h>
   
   using namespace std;
   
   struct XraySLDDataProperties {
   
       string GlobalFolderPath;
   
       string SubFolderNames_Nom;
       int Number_Of_SubFolders;
   
       string SubFolder_FileNames_Nom;
       string SubFolder_FileNames_Type;
       int Number_Of_Files_In_SubFolder;
   
       int** NumberOfElements;
   
       unsigned long int* TotalAtomNumber; // Total number of atoms
   };
   
   // ###############################################################################################################################################
   // helper functions
   // ##############################################################################################################################
   // ###############################################################################################################################################
   
   void get_GlobalXraySLDDataPath(std::string Local_XraySLDDataPath, XraySLDDataProperties* XraySLDDataProp) {
   
       char tmp[PATH_MAX];
       getcwd(tmp, PATH_MAX); // Get the current working directory
       std::string tmp_string = tmp;
       // XraySLDDataProp->GlobalFolderPath = tmp_string + "/" + Local_XraySLDDataPath;
       XraySLDDataProp->GlobalFolderPath = Local_XraySLDDataPath;
       LogSystem::write("found global XraySLDDataPath: " + XraySLDDataProp->GlobalFolderPath);
       LogSystem::write("");
   }
   
   void NumberOfEntriesInXraySLDFile(int* NumberOfColumns, string filename) {
   
       ifstream fin;
       fin.open(filename);
       std::string line;
   
       float x, y, z, XraySLD;
   
       int line_counter = 0;
       int error_counter = 0;
   
       while (std::getline(fin, line)) {
           std::istringstream ss(line);
           if (ss >> x >> y >> z >> XraySLD) {
               line_counter += 1;
           } else {
               error_counter++;
               //          std::cerr << "Error in row: " << line_counter + error_counter << ": " << line << "\n";
           }
       }
       fin.close();
       *NumberOfColumns = line_counter;
   }
   
   bool check_number_of_elements_in_folders_XraySLDData(XraySLDDataProperties* XraySLDDataProp) {
   
       // Read number of elements in each subfolder
       int Number_Of_Elements[XraySLDDataProp->Number_Of_SubFolders];
       string current_path;
       for (int k = 0; k < XraySLDDataProp->Number_Of_SubFolders; k++) {
           current_path =
               XraySLDDataProp->GlobalFolderPath + "/" + XraySLDDataProp->SubFolderNames_Nom + "_" + std::to_string(k + 1);
           Number_Of_Elements[k] = count_NumberOfElements(current_path);
           if (Number_Of_Elements[k] == 0) {
               LogSystem::write(" ->-> Error: XraySLDData object folder is empty: " + current_path);
               return false;
           }
       }
       LogSystem::write("");
   
       // check whether number of elements in each subfolder is the same
       bool Check_Flag = true;
       for (int k = 1; k < XraySLDDataProp->Number_Of_SubFolders; k++) {
           if (Number_Of_Elements[k] != Number_Of_Elements[0]) {
               Check_Flag = false;
               break;
           }
       }
       if (Check_Flag) {
           LogSystem::write("Each folder got the same number of elements: " + std::to_string(Number_Of_Elements[0]));
           XraySLDDataProp->Number_Of_Files_In_SubFolder = Number_Of_Elements[0];
       }
       return Check_Flag;
   }
   
   bool check_element_names_XraySLDData(XraySLDDataProperties* XraySLDDataProp) {
   
       // read names of elements in folder with index 1
       std::string ElementNames[XraySLDDataProp->Number_Of_Files_In_SubFolder];
       std::string current_path;
       bool ElementNames_CheckFlag = false;
       std::string FileNames_Type[XraySLDDataProp->Number_Of_SubFolders];
       std::string FileNames_Nom[XraySLDDataProp->Number_Of_SubFolders];
   
       for (int k = 0; k < XraySLDDataProp->Number_Of_SubFolders; k++) {
   
           ElementNames_CheckFlag = false;
   
           // read all element names in current_path directory
           current_path =
               XraySLDDataProp->GlobalFolderPath + "/" + XraySLDDataProp->SubFolderNames_Nom + "_" + std::to_string(k + 1);
           read_FolderNames(current_path, ElementNames, XraySLDDataProp->Number_Of_Files_In_SubFolder);
   
           // check element names in folder 1
           CheckStrings_ElementNames(ElementNames, XraySLDDataProp->Number_Of_Files_In_SubFolder, &ElementNames_CheckFlag,
                                     &FileNames_Nom[k], &FileNames_Type[k]);
   
           if (ElementNames_CheckFlag != true) {
               return false;
           }
       }
   
       // Compare Nom and Type
       for (int k = 1; k < XraySLDDataProp->Number_Of_SubFolders; k++) {
           if (FileNames_Type[k] != FileNames_Type[0] || FileNames_Nom[k] != FileNames_Nom[0]) {
               return false;
           }
       }
   
       // Store correct Nom and Type
       XraySLDDataProp->SubFolder_FileNames_Nom = FileNames_Nom[0];
       XraySLDDataProp->SubFolder_FileNames_Type = FileNames_Type[0];
   
       return true;
   }
   
   bool check_Subfolders_XraySLDData(XraySLDDataProperties* XraySLDDataProp) {
   
       // count number of subfolders
       XraySLDDataProp->Number_Of_SubFolders = count_NumberOfFolders(XraySLDDataProp->GlobalFolderPath);
       LogSystem::write("Number of Subfolders: " + std::to_string(XraySLDDataProp->Number_Of_SubFolders));
       if (XraySLDDataProp->Number_Of_SubFolders == 0) {
           return false;
       }
   
       // Read all subfolder names
       std::string SubFolderNames[XraySLDDataProp->Number_Of_SubFolders];
       read_FolderNames(XraySLDDataProp->GlobalFolderPath, SubFolderNames, XraySLDDataProp->Number_Of_SubFolders);
   
       bool FolderNames_CheckFlag = false;
       CheckStrings_FolderNames(SubFolderNames, XraySLDDataProp->Number_Of_SubFolders, &FolderNames_CheckFlag,
                                &XraySLDDataProp->SubFolderNames_Nom);
   
       LogSystem::write("We found the Nom: " + XraySLDDataProp->SubFolderNames_Nom);
       LogSystem::write("FolderNames CheckFlag: " + std::string(FolderNames_CheckFlag ? "true" : "false"));
   
       return FolderNames_CheckFlag;
   }
   
   bool check_Subfolder_FileNames_XraySLDData(XraySLDDataProperties* XraySLDDataProp) {
   
       bool Elements_CheckFlag = check_number_of_elements_in_folders_XraySLDData(XraySLDDataProp);
   
       if (Elements_CheckFlag) {
   
           bool Element_Names_CheckFlag = check_element_names_XraySLDData(XraySLDDataProp);
   
           if (Element_Names_CheckFlag) {
               LogSystem::write("We found the Nom: " + XraySLDDataProp->SubFolder_FileNames_Nom +
                                ", and the file Type: " + XraySLDDataProp->SubFolder_FileNames_Type);
               LogSystem::write("");
               return true;
           } else {
               return false;
           }
       } else {
           return false;
       }
   }
   
   bool check_FileDimensions_XraySLDData(XraySLDDataProperties* XraySLDDataProp, bool FastLoad) {
   
       string filename;
       // allocate memory
       XraySLDDataProp->NumberOfElements = new int*[XraySLDDataProp->Number_Of_SubFolders];
       for (int i = 0; i < XraySLDDataProp->Number_Of_SubFolders; i++) {
           XraySLDDataProp->NumberOfElements[i] = new int[XraySLDDataProp->Number_Of_Files_In_SubFolder];
       }
       // read the file information
       for (int i = 0; i < XraySLDDataProp->Number_Of_SubFolders; i++) {
           for (int j = 0; j < XraySLDDataProp->Number_Of_Files_In_SubFolder; j++) {
               if (!FastLoad || j == 0) {
                   filename = XraySLDDataProp->GlobalFolderPath + "/" + XraySLDDataProp->SubFolderNames_Nom + "_" +
                              std::to_string(i + 1) + "/" + XraySLDDataProp->SubFolder_FileNames_Nom + "_" +
                              std::to_string(j + 1) + "." + XraySLDDataProp->SubFolder_FileNames_Type;
                   // NumberOfNonZeroMagneticMomentsInFile(&XraySLDDataProp->NumberOfNonZeroMoments[i][j],
                   // &XraySLDDataProp->NumberOfElements[i][j], filename);
                   NumberOfEntriesInXraySLDFile(&XraySLDDataProp->NumberOfElements[i][j], filename);
               } else {
                   XraySLDDataProp->NumberOfElements[i][j] = XraySLDDataProp->NumberOfElements[i][0];
               }
           }
       }
       return true;
   }
   
   void CountAtomNumbers_XraySLDData(XraySLDDataProperties* XraySLDDataProp) {
   
       XraySLDDataProp->TotalAtomNumber = new unsigned long int[XraySLDDataProp->Number_Of_Files_In_SubFolder];
   
       for (int k = 0; k < XraySLDDataProp->Number_Of_Files_In_SubFolder; k++) {
           XraySLDDataProp->TotalAtomNumber[k] = 0;
           for (int i = 0; i < XraySLDDataProp->Number_Of_SubFolders; i++) {
               XraySLDDataProp->TotalAtomNumber[k] += XraySLDDataProp->NumberOfElements[i][k];
           }
       }
   }
   
   bool ApplyReplicationImport_XraySLDData(XraySLDDataProperties* XraySLDDataProp, int NumberOfReplications) {
   
       if (NumberOfReplications <= 0) {
           LogSystem::write(" ->-> Error: XraySLDData replication count must be larger than zero.");
           return false;
       }
   
       if (XraySLDDataProp->Number_Of_SubFolders != 1) {
           LogSystem::write(" ->-> Error: XraySLDData replication import requires exactly one physical template object.");
           LogSystem::write("Physical XraySLDData object folders: " +
                            std::to_string(XraySLDDataProp->Number_Of_SubFolders));
           return false;
       }
   
       LogSystem::write("XraySLDData replication import active.");
       LogSystem::write("Physical XraySLDData object folders: 1");
       LogSystem::write("Effective XraySLDData object count: " + std::to_string(NumberOfReplications));
   
       std::vector<int> TemplateNumberOfElements(XraySLDDataProp->Number_Of_Files_In_SubFolder);
   
       for (int j = 0; j < XraySLDDataProp->Number_Of_Files_In_SubFolder; j++) {
           TemplateNumberOfElements[j] = XraySLDDataProp->NumberOfElements[0][j];
       }
   
       delete[] XraySLDDataProp->NumberOfElements[0];
       delete[] XraySLDDataProp->NumberOfElements;
   
       XraySLDDataProp->Number_Of_SubFolders = NumberOfReplications;
       XraySLDDataProp->NumberOfElements = new int*[XraySLDDataProp->Number_Of_SubFolders];
   
       for (int i = 0; i < XraySLDDataProp->Number_Of_SubFolders; i++) {
           XraySLDDataProp->NumberOfElements[i] = new int[XraySLDDataProp->Number_Of_Files_In_SubFolder];
           for (int j = 0; j < XraySLDDataProp->Number_Of_Files_In_SubFolder; j++) {
               XraySLDDataProp->NumberOfElements[i][j] = TemplateNumberOfElements[j];
           }
       }
   
       return true;
   }
   
   // Routine that checks number of subfolders in XraySLDData directory
   bool XraySLDData_Observer(std::string Local_XraySLDDataPath, XraySLDDataProperties* XraySLDDataProp,
                             InputFileData* InputData) {
   
       LogSystem::write("##########################################################################################");
       LogSystem::write("## Run - XraySLDData Directory Explorer ######################################################");
       LogSystem::write("##########################################################################################");
       LogSystem::write("FastLoad mode: " + std::string(InputData->FastLoad_flag ? "true" : "false"));
       LogSystem::write("");
   
       bool CheckFlag = false;
   
       // get global path of the XraySLDData directory
       get_GlobalXraySLDDataPath(Local_XraySLDDataPath, XraySLDDataProp);
       DIR* directory = opendir(XraySLDDataProp->GlobalFolderPath.c_str());
       if (directory == nullptr) {
           LogSystem::write(" ->-> Error: Could not open XraySLDData directory: " + XraySLDDataProp->GlobalFolderPath);
           return false;
       }
       closedir(directory);
   
       // check the subfolder names
       bool Subfolder_CheckFlag = check_Subfolders_XraySLDData(XraySLDDataProp);
       if (!Subfolder_CheckFlag) {
           return false;
       }
   
       // Check the files in each subfolder
       bool Subfolder_Elements_CheckFlag = check_Subfolder_FileNames_XraySLDData(XraySLDDataProp);
       if (!Subfolder_Elements_CheckFlag) {
           return false;
       }
   
       bool FileDimensions_CheckFlag = check_FileDimensions_XraySLDData(XraySLDDataProp, InputData->FastLoad_flag);
   
       bool ReplicationImport_CheckFlag = true;
       if (InputData->Xray_SLD_ReplicationImport_flag) {
           ReplicationImport_CheckFlag =
               ApplyReplicationImport_XraySLDData(XraySLDDataProp, InputData->Xray_SLD_NumberOfReplications);
       }
   
       CountAtomNumbers_XraySLDData(XraySLDDataProp);
   
       for (int i = 0; i < XraySLDDataProp->Number_Of_Files_In_SubFolder; i++) {
           LogSystem::write("total number of atoms in the data set " + std::to_string(i + 1) + ": " +
                            std::to_string(XraySLDDataProp->TotalAtomNumber[i]));
       }
   
       LogSystem::write("##########################################################################################");
       LogSystem::write("## Stop - XraySLDData Directory Explorer #####################################################");
       LogSystem::write("##########################################################################################");
       LogSystem::write("");
   
       if (Subfolder_CheckFlag && Subfolder_Elements_CheckFlag && FileDimensions_CheckFlag &&
           ReplicationImport_CheckFlag) {
           CheckFlag = true;
       }
   
       return CheckFlag;
   }
