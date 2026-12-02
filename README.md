# Angiogenesis experimental data analysis code  
### This repository contains all the codes required to analyse the dataset available at the DOI: 10.5281/zenodo.24711447 used in the paper titled "Mechanical signature of angiogenesis: understanding the responses of extracellular matrix to sprouting vascular networks" currently (02-12-2026) under review with Biophysical Journal  

Programming Language used: Python and MATLAB  

Step1 : All the images are separated from the raw stack and saved in a folder  
Step2 : Combining the slices by max intensity projection for slices that are well foccussed and the ones consisting bulk of the branches (use code: combine_slices.py)  
Step3 : Using PIVlab in Matlab to perform a PIV analysis and saving the velocity data in a mat file. (used GUI and hence no code available)  
Step4 : Analysis of the velocity data, integrate the data to extract displacements, Hencky strains and other data and saved into a mat file. (use code: calculate_all_variables_in_the_domain.m)  
Step4 : Analysis of images to calculate the sprout outgrowth, G. (use code: calculate_all_variables_at_outer_circle.m)  
Step5 : Correlation calculations (use code: test_correlation.m)  
Step6 : Identifying tip locations (Refer to the paper at the DOI: 10.1063/5.0180703)  
Step7 : Other data to plot the scatter plots of divergence, E_2 and E_1 strains at tip locations (use code: scatter_plot_div_e1_e2.m)  
  
Step8 : Analysis with tracking of individual particles. (use code: individual_particle_tracking.ipynb and noise_floor_calculations.ipynb)  
