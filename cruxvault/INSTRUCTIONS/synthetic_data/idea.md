

i think the synthetic data generation must start by modifying the average signal track (per assay-type average of the training set) in many different controlled and science-based ways.

  

let's assume there's one average "real biological ground truth" that we can get from the per-assay type average across the whole training set. we can think of this as the eta in the NB formula. or as the "fold enrichment" pure signal that Max's variant uses ([https://github.com/mlibbrecht/01_2026-10-19_research/blob/main/projects/03_2026-10-20_epi_imputation/sprints/27_2026-12-05_eic_recipe/report.html](https://github.com/mlibbrecht/01_2026-10-19_research/blob/main/projects/03_2026-10-20_epi_imputation/sprints/27_2026-12-05_eic_recipe/report.html))

  

synthetic data generation then is figuring out what controlled and biologically reasonable covariate effect can we introduce into the real biological ground truth to make candi training data that is not sparse, and with better coverage.

  

here's we are talking about assuming the average as the biological ground truth (nothing celltype specific)

and then going through different set of transformations and functions, we finally sample data from it (with randomness) to make the candi training data.

  

the core of our synthetic data lies in these transformations and functions. some examples could be:

- something simulating sequencing depth effect
    
- something simulating dedup effect
    
- something simulating read length or fragment effect
    
  
essentially, for any covariate type that candi accepts as input, we want to be able to simulate that covariate effects in the final synthetic read out.
