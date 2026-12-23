# Myers Manuscript Readme

This repository cantains the code for the Derdeyn lab 10x single cell VDJ analysis, somatic hypermutation and BLI figure generation for the Myers Manuscript

### Data  
--------------------
BioProject: PRJNA1357351

### Code description 
--------------------

* 1.CR_align_mult.sh - alignment code using cellranger (would need to download cellranger v9.0.1)
* 2.SC_VDJ_analysis.r - code that does VDJ analysis using scRepetoire
* 3.SHManalysis.r - code that performs somatic hypermutation analysis (percent identity between sequences and germline across SOSIPs)
* 4.BLI_analysis.r - generates figures for BLI data
* MyersManuscriptENV.yml - contains conda enviornment for running code 

### Citation 
--------------------

Myers A, Chandravanshi M, Whitmore LS, Kohrn BF, Negash A, Nguyen DN, Ralli-Jain P, Cruickshank K, Upadhyay AA, Charles T, Edwards CT, Hunter E, Amara RR, Korzeniowski MK, Niu L, Pozharski E, Tolbert WD, Bosinger SE, Kennedy SR, Pazgier M, Derdeyn CA. HIV-1 BG505 SOSIP immunization induced B cell expansion targeting the 465-glycan hole, with neutralizing antibodies exhibiting distinct binding modes and mechanisms of virus inhibition. PLoS Pathog. 2026 Jun 5;22(6):e1014268. doi: 10.1371/journal.ppat.1014268. PMID: 42247468; PMCID: PMC13262937.
