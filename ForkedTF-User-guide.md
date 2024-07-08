## Representing Transcription Factor Dimer Binding Sites Using Forked-Position Weight Matrices and Forked-Sequence Logos
Matthew Dyer<sup>1,†</sup>, Roberto Tirado-Magallanes<sup>2,†</sup>, Aida Ghayour-Khiavi<sup>1,3,†</sup>, Quy Xiao Xuan Lin<sup>2</sup>, Walter Santana<sup>4</sup>, Hamid Usefi<sup>3</sup>, Morgane Thomas-Chollier<sup>4</sup>, Sudhakar Jha<sup>2,5</sup>, Denis Thieffry<sup>1,4,6</sup> and Touati Benoukraf<sup>1,2</sup>

<sup>1</sup> Division of BioMedical Sciences, Faculty of Medicine, Memorial University of Newfoundland, St. John’s, NL, Canada.
<sup>2</sup> Cancer Science Institute of Singapore, National University of Singapore, Singapore, Singapore.
<sup>3</sup> Department of Mathematics and Statistics, Faculty of Science, Memorial University of Newfoundland, St. John’s, NL, Canada.
<sup>4</sup> Computational Systems Biology team, Institut de Biologie de l’ENS (IBENS), Département de biologie, École normale supérieure, CNRS, INSERM, Université PSL, Paris, France.
<sup>5</sup> Oklahoma State University, Physiological Sciences, Stillwater, Oklahoma, United States.
<sup>6</sup> U900 Institut Curie, INSERM, Mines, Université PSL, Paris, France.

<sup>†</sup> These authors contributed equally to this work


**Current version:** 1.3.0 \| **Last Update:** July 8<sup>th</sup>, 2024

### Abstract

ForkedTF is an R-library that generates Forked-PMW (FPMW) and Forked-Sequence Logos (F-Logos) to provide a more accurate representation of the sequence affinity (DNA sequence and DNA methylation level) of a TF of interest, along with a separate list of partner TFs. Unlike current methods that combine binding sites of dimer TFs into a single PWM/logo, FPWM and F-Logo represent the PWM and sequence logos of dimer partners as separate entities that branch off from the main TF motif. As a result, forkedTF improves PWM models of TF dimers, leading to an enhanced understanding of TF cooperativity and offering a new approach for precise TFBS prediction.

### Installation
The forkedTF R-library is an R library that relies on the following dependencies: 

#### Dependencies

-   [TFregulomeR](https://github.com/benoukraflab/TFregulomeR) (\>= 2.3)
-   [ggplot2](https://cran.r-project.org/web/packages/ggplot2/index.html) (\>= 3.3.0)
-   [gridExtra](https://cran.r-project.org/web/packages/gridExtra/index.html) (\>= 2.3)
-   [gridGraphics](https://cran.r-project.org/web/packages/gridGraphics/index.html) (\>= 0.4.1)
-   [ggseqlogo](https://cran.r-project.org/web/packages/ggseqlogo/index.html) (\>= 0.1)
-   [cowplot](https://cran.r-project.org/web/packages/cowplot/index.html) (\>= 1.0.0)
-   [grid](https://www.rdocumentation.org/packages/grid/versions/3.6.1) (\>= 3.6.1)

While these libraries are supposed to be installed or updated during forkedTF installation, knowing the dependencies helps troubleshoot if the installation fails. 

#### forkedTF R-library installation

forkedTF is available on GitHub and can be installed using `remotes` and `BiocManager` as shown below.

``` r
if (!require("remotes", quietly = TRUE))
    install.packages("remotes")
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("benoukraflab/forkedTF")
```


### Co-Factor exploration

To investigate the potential binding partners of a specific TF in a particular cell line, we have developed the `miniCofactorReport()` function. This function offers a streamlined version of the `cofactorReport` included in the TFregulomeR package. By simply specifying the TF and cell line of interest, `miniCofactorReport()` will access the comprehensive "TFregulomeR compendium", analyze the data, and identify the top 9 co-binding partners. Finally, it will generate a PDF report summarizing the findings.

``` r
library(forkedTF)
miniCofactorReport( TF = "CEBPB", cell = "K562" )
```

<img src="https://github.com/benoukraflab/forkedTF/blob/master/inst/readme_pictures/MM1_HSA_K562_CEBPB_cofactor_minireport-ratio.png" width=50% height=50%>


You can explore various cell line-TF combinations using the `dataBrowser()` function in TFregulomeR. To retrieve all the available TFs for the "K562" cell line, you can execute the following command:

``` r
library(TFregulomeR)
all_record <- dataBrowser() # Extract all the entries in the TFregulomeR compendium
cell_tf <- cbind(all_record$cell_tissue_name, all_record$TF) # keep the relevant information in a data frame

cell_of_interest <- "K562" # cell line of interest
cell_tf[grep(cell_of_interest,cell_tf), 2]
```

## Creation of an FPWM

To generate a Forked Positioning Weight Matrix (FPWM), we create multiple PWMs, each representing a group of peaks from the main TF that overlap with the binding partners of interest. We have developed a function called `createFPWM()` that requires the main TF of interest (mainTF), a list or vector of binding partners (`partners`), the cell line (`cell`), and the position of the binding site to be forked (`forkPosition`) as input. An application scenario could involve identifying the most frequent co-binding partners of a TF in a specific cell line using `miniCofactorReport()`, followed by creating an FPWM object based on the co-factor report. Here, we demonstrate the creation of an FPWM object based on the top binding partners observed in the aforementioned co-factor report.

`createFPWM` can take the IDs in the TFregulomeR compendium as inputs.

``` r
FPWM_CEBPB_K562 <- createFPWM(mainTF = "CEBPB",
                            partners = c("CEBPD", "ATF4", "ATF7", "ATF3", "JUND", "FOS"),
                                cell = "K562", 
                        forkPosition = 5)
```

Alternatively, we can create the same FPWM by providing the IDs from the TFregulomeR compendium as input. In this mode, you can use `mainTF_MMID` to specify the ID of the main TF and `partners_MMID` to provide a list or vector of IDs for the binding partners. It is not necessary to specify the cell line separately since that information is already incorporated within the IDs themselves.

``` r
FPWM_CEBPB_K562_bis <- createFPWM(mainTF_MMID = "MM1_HSA_K562_CEBPB",
                                partners_MMID = c("MM1_HSA_K562_CEBPD",
                                                  "MM1_HSA_K562_ATF4",
                                                  "MM1_HSA_K562_ATF7",
                                                  "MM1_HSA_K562_ATF3",
                                                  "MM1_HSA_K562_JUND",
                                                  "MM1_HSA_K562_FOS"),
                                 forkPosition = 5)
```

It is not uncommon for a specific TF to be absent in one cell line but present in another. To address this limitation, we can compare peaks from different cell lines to create an FPWM. To do so, you can provide the TF IDs from TFregulomeR as input, as illustrated below:

``` r
FPWM_different_celllines <- createFPWM(mainTF_MMID = "MM1_HSA_K562_CEBPB",
                                     partners_MMID = c("MM1_HSA_HCT116_CEBPB",
                                                       "MM1_HSA_K562_ATF4",
                                                       "MM1_HSA_GM12878_ATF3"),
                                      forkPosition = 5)
```

## Visualizing FPWM: Forked-Logo

The FPWM can be visualized using the `plotFPWM` function, which generates a PDF file containing a forked-logo representation. In this logo, the initial bases before the fork correspond to the main TF of interest. The main TF motif is connected to the fork, and the continuation of the logo depends on the specific binding partner. The logos also indicate the methylation levels for each nucleotide within the binding site. Additionally, the percentage displayed on top of each forked arrow represents the degree of overlap between the TF of interest and each binding partner. You can specify the output filename with `pdfName` and customize the width and height of the PDF using appropriate parameters.

``` r
plotFPWM( FPWM_CEBPB_K562, pdfName = "FPWM_CEBPB_K562.pdf" )
```
<img src="https://github.com/benoukraflab/forkedTF/blob/master/inst/readme_pictures/fpwm_plot.png" width=50% height=50%>

## Reverse complement FPWM when the core motif is on the second half of the motif positions.

It is possible for the core motif to appear in the second half of the motif, while the motif of the binding partners is located at the beginning. This scenario is observed in the case of the cofactors of JUND in HepG2, as demonstrated in the following miniCofactorReport:

``` r
miniCofactorReport( TF = "JUND", cell = "HepG2" )
```

<img src="https://github.com/benoukraflab/forkedTF/blob/master/inst/MM1_HSA_HepG2_JUND_cofactor_minireport.PNG" width=50% height=50%>


In such situations, when the core motif appears in the second half of the motif positions while the partners' motif is at the beginning, the FPWM should be created with the `flipMatrix = TRUE` parameter to reverse-complement the individual PWMs. Additionally, the `forkPosition` parameter should be set to the position immediately before the core main TF motif, which, in this case, is position 6.

``` r
flipped_fpwm <- createFPWM(mainTF ="JUND",
                        partners = c("JUN","FOS", "ATF1", "FOSL2", "CREM", "ATF2","ATF7","CREB1","GMEB2"),
                        cell = "HepG2", 
                        forkPosition = 6,
                        flipMatrix = TRUE)
```

The resulting FPWM can be generated with `plotFPWM`.

``` r
plotFPWM(flipped_fpwm, pdfName="flipped_fpwm.pdf")
```

<img src="https://github.com/benoukraflab/forkedTF/blob/master/inst/flipped_fpwm.png" width=50% height=50%>


## Writing FPWMs into a FPWM-Transfac format and standard Transfac format.

One of the most standard manners to represent a TF binding motif is through the Transfac format. Therefore, we propose a modified version of this format called FPWMtransfac. In this format, the main TF ID is stored as the "parentLogo," while the partners are referred to as "leafLogos." Information regarding overlap percentage, the number of motifs found in the overlapped peaks, and the total number of overlapped peaks are contained in the "overlappingScore," "numberOfMotifs," and "numberOfOverlappingPeaks" fields, respectively. Each comma-separated value in those fields corresponds to the TF in that position in leafLogos. For example, the first value in `overlappingScore` corresponds to the first TF in leafLogos, the second value corresponds to the second TF, and so forth. The same applies to the nucleotide frequency matrix. Positions 1 to the forkPosition represent the main TF shown in the parentLogo field, while the subsequent values after the forkPosition correspond to the binding partners in the order shown in the leafLogos field.

``` r
FPWM_CEBPB_2partners <- createFPWM(mainTF = "CEBPB",
                                 partners = c("ATF4","JUND"),
                                     cell = "K562", 
                             forkPosition = 5)

write.FPWM( FPWM = FPWM_CEBPB_2partners, format = "FPWMtransfac", fileName = "FPWM_CEBPB_2partners.FPWMtransfac")
```

Here is an example of how the output in FPWMtransfac format appears:
<img src="https://github.com/benoukraflab/forkedTF/blob/master/inst/FPWMtransfac-format.png">


There are numerous sequence analysis tools that utilize the Transfac format as input. Therefore, we have included the option to write FPWM in the standard Transfac format, where each combination of mainTF + partner is presented as an independent matrix along with all the other information contained in an FPWM.

``` r
write.FPWM( FPWM = FPWM_CEBPB_2partners, format = "transfac", fileName = "FPWM_CEBPB_2partners.transfac")
```

This is what the output looks like in Transfac format:
<img src="https://github.com/benoukraflab/forkedTF/blob/master/inst/FPWM-Transfac-format.png">


## Creating FPWMs with three different matrix value options.
In a standard Transfac matrix, the sum of all the elements in a row is the same for every row. This is because all the positions in the matrix are derived from the same number of peaks/binding regions. However, in FPWMs, certain parts of the matrix are constructed using varying numbers of peaks/binding regions, depending on the overlap between the main TF and its partners. We have provided three different options for outputting the matrix values:

* __Count matrix__: Raw counts from the intersection of peaks. The sum of elements in a row can differ across rows
* __Probability matrix__: The counts in a row are divided by the sum of the elements in that row. The sum of elements in a row is always = 1
* __Scaled Count matrix__: Counts are scaled to the highest value from the sum of elements across all rows. The sum of elements in a row is always the same.


``` r
# Count Matrix option [Default]
FPWM_CEBPB_2partners <- createFPWM(mainTF = "CEBPB",
                                             partners = c("ATF4","JUND"),
                                                 cell = "K562", 
                                         forkPosition = 5)
                                    
write.FPWM( FPWM = FPWM_CEBPB_2partners, 
            format = "FPWMtransfac", 
            fileName = "FPWM_CEBPB_2partners.FPWMtransfac")
```

``` r
# Probability Matrix option
FPWM_CEBPB_2partners_probability <- createFPWM(mainTF = "CEBPB",
                                             partners = c("ATF4","JUND"),
                                                 cell = "K562", 
                                         forkPosition = 5,
                                    probabilityMatrix = TRUE) # Probability option

write.FPWM( FPWM = FPWM_CEBPB_2partners_probability, 
            format = "FPWMtransfac", fileName = 
              "FPWM_CEBPB_2partners_probability.FPWMtransfac")
```

``` r
# Scaled Count Matrix option
FPWM_CEBPB_2partners_scaledCounts <- createFPWM(mainTF = "CEBPB",
                                              partners = c("ATF4","JUND"),
                                                  cell = "K562", 
                                          forkPosition = 5,
                                  scaleFrequencyCounts = TRUE) # Scaled Count option

write.FPWM( FPWM = FPWM_CEBPB_2partners_scaledCounts, 
            format = "FPWMtransfac", 
            fileName = "FPWM_CEBPB_2partners_scaledCounts.FPWMtransfac")
```

## Saving FPWMs as RDS

Lastly, FPWM objects can be easily saved/read into an RDS using R built-in functions:

``` r
# To save in RDS:
saveRDS(FPWM_CEBPB_K562,"FPWM_CEBPB_K562.rds")

# To read RDS:
FPWM_CEBPB_K562 <- readRDS("FPWM_CEBPB_K562.rds")
```
