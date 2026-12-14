#!/usr/bin/env bash
# Laura Belli, September 2026
# script to preprocess anatomical T1 nifti file for fMRI data analysis
export PATH=/mnt/c/Users/lbelli/ants-2.6.5-ubuntu-24.04-X64-gcc/ants-2.6.5/bin:$PATH
export PATH=/mnt/c/Users/lbelli/c3d-1.1.0-Linux-x86_64/bin:$PATH

# set template dir and name
sdir="../derivatives/templates"
std="MNI152lin_T1_1mm"

# specify subjects
subjects=("15")

for sub in "${subjects[@]}"; do
#set dir
	adir="../derivatives/sub-${sub}/anat"
	anat="sub-${sub}_T1w"
    rdir="../derivatives/sub-${sub}/reg"

	echo "Processing subject ${sub}"

    # 1. bias field correction on T1
    # ImageMath is part of the ANTs suite. I downloaded the version for ubuntu 24.04 from here: https://github.com/ANTsX/ANTs/releases
    # then unzip and run: export PATH=/mnt/c/Users/lbelli/ants-2.6.5-ubuntu-24.04-X64-gcc/ants-2.6.5/bin:$PATH
	# BFC helps with skullstripping
	echo "Truncating Image Intensity and running N4BiasFieldCorrection on ${anat}"
	ImageMath 3 "${adir}/${anat}_trunc.nii.gz" TruncateImageIntensity "${adir}/${anat}-RAS.nii.gz" 0.02 0.98 256
	N4BiasFieldCorrection -d 3 -i "${adir}/${anat}_trunc.nii.gz" -o "${adir}/${anat}_bfc.nii.gz"

    # 2. Skull stripping
	dir="../derivatives/sub-${sub}/anat"
	docker pull freesurfer/synthstrip:latest
	docker run --rm -v "${dir}:/input" -v "${dir}:/output" freesurfer/synthstrip:latest -i input/sub-${sub}_T1w_bfc.nii.gz -o output/sub-${sub}_T1w_ss_brain.nii.gz  -m output/sub-${sub}_T1w_ss_brain_mask.nii.gz


    # 3. segmentation
	anat_in="${anat}_ss_brain"
	Atropos -d 3 -a "${adir}/${anat_in}.nii.gz" \
    	-o "${adir}/${anat}_ss_seg.nii.gz" \
    	-x "${adir}/${anat}_ss_brain_mask.nii.gz" -i kmeans[3] \
    	--use-partial-volume-likelihoods \
    	-v 1

    # 4. registration T1 -> MNI
    # T1 is 1mm MPRAGE isotropic, reference atlas is MNI152lin_T1_1mm_brain.nii.gz from here ~/fsl/data/linearMNI

	echo "Normalizing ${anat} to ${std}"

	fixed="${sdir}/${std}_brain.nii.gz"
	moving="${adir}/${anat}_ss_brain.nii.gz"
	pfx="${rdir}/sub-${sub}_T1w_ss2MNI_"          # must match the script: sub-XX_T1w + "2MNI_"

	antsRegistration -d 3 -v 1 -z 1 \
        	-r "[${fixed},${moving},1]" \
        	-o "[${pfx},${pfx}Warped.nii.gz,${pfx}InverseWarped.nii.gz]" \
        	-x "[${sdir}/${std}_brain_mask.nii.gz,${adir}/${anat}_ss_brain_mask.nii.gz]" \
        	-n Linear -u 0 -w "[0.005,0.995]" \
        	-t Rigid[0.1] \
            	-m "MI[${fixed},${moving},1,48,Regular,0.1]" \
            	-c "[1000x500x250x100,1e-6,10]" -f 8x4x2x1 -s 3x2x1x0vox \
        	-t Affine[0.1] \
            	-m "MI[${fixed},${moving},1,48,Regular,0.1]" \
            	-c "[1000x500x250x100,1e-6,10]" -f 8x4x2x1 -s 3x2x1x0vox \
        	-t "SyN[0.1,3,0]" \
            	-m "CC[${fixed},${moving},1,5]" \
            	-c "[100x70x50x20,1e-6,10]" -f 8x4x2x1 -s 3x2x1x0vox
done
