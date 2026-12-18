REACTIVATION MINI ENVIRONMENT
This mini environment is meant to show how real-time memory reactivation can be detected and potentially upregulated.
The full environment necessary during scanning require OpenNFT software. To simplify, this provides the minimal code necessary to simulate what goes on at the scanner: real-time preprocessing, multivariate pattern correlation with pre-computed reactivation template, comparison to a baseline reactivation threshold. rest_nf_reactivation.m computes reactivation frequency given a template, and raw rest and neurofeedback session dicoms.
Script requires following environment variables: export RTFMRI_ROOT="$HOME/..."; export RTFMRI_DICOM_ROOT="$HOME/..."
Requires MATLAB . Native SPM binaries might need to match OS and architecture. Functions are custom (@Troy Houser), from OpenNFT softwarre, or from SPM.
Data layout conforms to a specific study. 
Data layout:
data/rtfMRI_subjects/s102/day1/rest/procVols/procVol*.nii (266 volumes)
data/rtfMRI_subjects/s102/day1/rest/motCorrParam.txt
data/rtfMRI_subjects/s102/day1/Four_ROI_reactivation/{FFA_original,PPA_original,FFA_VVS,PPA_VVS}/TARGET_ROI.nii and TARGET_template.nii
data/rtfMRI_subjects/s102/day1/OpenNFT/Data_Run_1/NF_Data_1/s102_1_P.mat and s102_1_mainLoopData.mat
data/devs_data/subj102/dicoms/eager/sorted_by_series/rt_run1/*.dcm (270)


