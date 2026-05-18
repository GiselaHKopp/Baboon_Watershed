---
title: "Data"
output: html_notebook
editor_options:
  chunk_output_type: inline
---

# Data



Data compiled and used in this project


```r
library(tidyverse)
#> -- Attaching packages ------------------------------------------------------------------------------------------- tidyverse 1.3.0 --
#> v ggplot2 3.3.2     v purrr   0.3.4
#> v tibble  3.0.3     v dplyr   1.0.2
#> v tidyr   1.1.2     v stringr 1.4.0
#> v readr   1.3.1     v forcats 0.5.0
#> -- Conflicts ---------------------------------------------------------------------------------------------- tidyverse_conflicts() --
#> x dplyr::filter() masks stats::filter()
#> x dplyr::lag()    masks stats::lag()
library(ggplot2)
library(ggthemes)
library(ggforce)
library(ggridges)
library(ggsci)
library(wesanderson)
library(ggallin)
```


## Data collection
We collected samples for aDNA extraction from baboon mummies from several museum collections: one baboon mummy from the Egyptian Collection, University of Tübingen, ten mummies from the Musée des Confluences, Lyon, through a collaboration with C. Ottoni (Sapienza University of Rome) und W. van Neer (KU Leuven), and, through a collaboration with N. Dominy (Dartmouth College, USA) five mummies from the Petrie Museum of Egyptian Archeology, University College London, and one mummie from the British Museum, London. In addition, we received tissue and bone samples for comparative purposes from baboon specimen with clear geographic provenance, focussing on the northern distribution of baboons, from several museum collections.

## Data generation
Mummy aDNA has been extracted from 50-150mg bone powder and inner tooth pulp following the protocol by Schuenemann et al. (2017), DNA from museum samples has been extracted following the protocol by Haus et al. (2013). For sequencing, we will chose 48 samples based on DNA quality and geographic coverage and employed two different approaches: 24 samples with satisfying DNA concentration (at least 4 ng/µl) were shotgun sequenced on an Illumina platform to obtain complete mitochondrial genomes. For 24 samples with low DNA concentration (including all mummy samples), we used capture techniques based on custom RNA baits for DNA enrichment and Illumina sequencing to obtain complete mitochondrial genomes (Schuenemann et al., 2017; Wasef et al. 2019). After strict quality control, we used complete mitochondrial genomes for phylogenetic reconstructions with both Maximum Likelihood and Bayesian approaches. 


```r
samples_overview <- read.csv("vignettes/data/Samples_received_overview-interim202103.csv", header = TRUE, sep = ";", as.is = TRUE)
str(samples_overview)
#> 'data.frame':	88 obs. of  12 variables:
#>  $ Sample_No     : chr  "94" "95" "96" "97" ...
#>  $ Sample_type   : chr  "museum" "museum" "museum" "museum" ...
#>  $ Museum        : chr  "NHM London" "NHM London" "NHM London" "NHM London" ...
#>  $ museum_ID     : chr  "ZD.1947.586" "ZD.1939.1022" "ZD.1907.7.8.11" "ZD.1939.1020" ...
#>  $ Taxon         : chr  "Papio anubis" "Papio anubis" "Papio anubis" "Papio anubis" ...
#>  $ Origin_Country: chr  "Sierra Leone" "Niger" "CAR" "Niger" ...
#>  $ Latitude      : num  8.55 17 8 17.41 -0.48 ...
#>  $ Longitude     : num  -11.49 7.56 20 8.29 26.38 ...
#>  $ Material      : chr  NA NA NA NA ...
#>  $ Comments      : chr  "papio?" "nigeriae" NA "nigeriae" ...
#>  $ DNA_conc      : num  NA NA NA NA NA NA NA NA NA NA ...
#>  $ sequenced     : chr  "y" "y" "y" "y" ...
```



## Data processing
First we evaluate the quality of the data and the different sequencing approaches.
An overview of the data as of March 2021 is stored in *Samples_analysis_overview-interim202103.csv*


```r
data_overview <- read.csv("vignettes/data/Samples_analysis_overview-interim202103.csv", header = TRUE, sep = ";", as.is = TRUE)
str(data_overview)
#> 'data.frame':	62 obs. of  22 variables:
#>  $ Sample_No                       : chr  "94" "95" "96" "97" ...
#>  $ Sample_type                     : chr  "museum " "museum " "museum " "museum " ...
#>  $ Museum                          : chr  "NHM London" "NHM London" "NHM London" "NHM London" ...
#>  $ library                         : chr  "shotgun" "shotgun" "shotgun" "shotgun" ...
#>  $ Sequencing_Facility             : chr  "TAL" "TAL" "TAL" "TAL" ...
#>  $ Sequencing_Platform             : chr  "HiSeq4000" "HiSeq4000" "HiSeq4000" "HiSeq4000" ...
#>  $ Sequencing_Strategy             : chr  "SE50" "SE50" "SE50" "SE50" ...
#>  $ original_resequence             : chr  "original  " "original  " "original  " "original  " ...
#>  $ Total_Reads                     : int  18752641 17084642 19677146 6318457 10333107 14067819 13726927 15384318 4190622 17856124 ...
#>  $ Trimmomatic_input.read.pairs    : int  NA NA NA NA NA NA NA NA NA NA ...
#>  $ Trimmomatic_Surviving.reads     : int  18326431 16619629 17825162 5909239 9230126 13241012 12600778 15274053 4111331 14211533 ...
#>  $ Trimmomatic_dropped.read_percent: num  2.27 2.72 9.41 6.48 10.67 ...
#>  $ BWA_paired.reads                : int  NA NA NA NA NA NA NA NA NA NA ...
#>  $ BWA_mapped.reads                : int  62525 53809 69976 26106 49513 43263 46598 85615 18606 60408 ...
#>  $ BWA_mapped_percent              : num  0.34 0.32 0.39 0.44 0.54 0.33 0.37 0.56 0.45 0.43 ...
#>  $ Initial_Coverage                : num  38.2 33.6 78.7 19.5 47.3 ...
#>  $ Initial_Coverage_Stdev          : num  13.78 12.66 29.01 7.74 16.18 ...
#>  $ LibComplexity_total.reads       : int  62525 53809 69976 26106 49513 43263 46598 85615 NA 60408 ...
#>  $ LibComplexity_distinct.reads    : int  15470 15161 15629 12177 14794 14387 14680 15993 NA 15396 ...
#>  $ Duplication_percent             : num  0.59 0.55 0.63 0.37 0.54 0.5 0.52 0.67 NA 0.59 ...
#>  $ Final_Coverage                  : num  23 20.7 38.7 14.6 29.2 ...
#>  $ Final_Coverage_Stdev            : num  6.7 6.21 11.7 5.02 7.4 5.63 5.33 9.43 NA 6.32 ...
```

Combine sample and analysis information


```r
data_overview <- dplyr::left_join(data_overview, samples_overview, by = "Sample_No")
data_overview <- dplyr::rename(data_overview, Sample_type = Sample_type.x)
data_overview <- dplyr::rename(data_overview, Museum = Museum.x)
str(data_overview)
#> 'data.frame':	62 obs. of  33 variables:
#>  $ Sample_No                       : chr  "94" "95" "96" "97" ...
#>  $ Sample_type                     : chr  "museum " "museum " "museum " "museum " ...
#>  $ Museum                          : chr  "NHM London" "NHM London" "NHM London" "NHM London" ...
#>  $ library                         : chr  "shotgun" "shotgun" "shotgun" "shotgun" ...
#>  $ Sequencing_Facility             : chr  "TAL" "TAL" "TAL" "TAL" ...
#>  $ Sequencing_Platform             : chr  "HiSeq4000" "HiSeq4000" "HiSeq4000" "HiSeq4000" ...
#>  $ Sequencing_Strategy             : chr  "SE50" "SE50" "SE50" "SE50" ...
#>  $ original_resequence             : chr  "original  " "original  " "original  " "original  " ...
#>  $ Total_Reads                     : int  18752641 17084642 19677146 6318457 10333107 14067819 13726927 15384318 4190622 17856124 ...
#>  $ Trimmomatic_input.read.pairs    : int  NA NA NA NA NA NA NA NA NA NA ...
#>  $ Trimmomatic_Surviving.reads     : int  18326431 16619629 17825162 5909239 9230126 13241012 12600778 15274053 4111331 14211533 ...
#>  $ Trimmomatic_dropped.read_percent: num  2.27 2.72 9.41 6.48 10.67 ...
#>  $ BWA_paired.reads                : int  NA NA NA NA NA NA NA NA NA NA ...
#>  $ BWA_mapped.reads                : int  62525 53809 69976 26106 49513 43263 46598 85615 18606 60408 ...
#>  $ BWA_mapped_percent              : num  0.34 0.32 0.39 0.44 0.54 0.33 0.37 0.56 0.45 0.43 ...
#>  $ Initial_Coverage                : num  38.2 33.6 78.7 19.5 47.3 ...
#>  $ Initial_Coverage_Stdev          : num  13.78 12.66 29.01 7.74 16.18 ...
#>  $ LibComplexity_total.reads       : int  62525 53809 69976 26106 49513 43263 46598 85615 NA 60408 ...
#>  $ LibComplexity_distinct.reads    : int  15470 15161 15629 12177 14794 14387 14680 15993 NA 15396 ...
#>  $ Duplication_percent             : num  0.59 0.55 0.63 0.37 0.54 0.5 0.52 0.67 NA 0.59 ...
#>  $ Final_Coverage                  : num  23 20.7 38.7 14.6 29.2 ...
#>  $ Final_Coverage_Stdev            : num  6.7 6.21 11.7 5.02 7.4 5.63 5.33 9.43 NA 6.32 ...
#>  $ Sample_type.y                   : chr  "museum" "museum" "museum" "museum" ...
#>  $ Museum.y                        : chr  "NHM London" "NHM London" "NHM London" "NHM London" ...
#>  $ museum_ID                       : chr  "ZD.1947.586" "ZD.1939.1022" "ZD.1907.7.8.11" "ZD.1939.1020" ...
#>  $ Taxon                           : chr  "Papio anubis" "Papio anubis" "Papio anubis" "Papio anubis" ...
#>  $ Origin_Country                  : chr  "Sierra Leone" "Niger" "CAR" "Niger" ...
#>  $ Latitude                        : num  8.55 17 8 17.41 -0.48 ...
#>  $ Longitude                       : num  -11.49 7.56 20 8.29 26.38 ...
#>  $ Material                        : chr  NA NA NA NA ...
#>  $ Comments                        : chr  "papio?" "nigeriae" NA "nigeriae" ...
#>  $ DNA_conc                        : num  NA NA NA NA NA NA NA NA NA NA ...
#>  $ sequenced                       : chr  "y" "y" "y" "y" ...
```



For the different sequencing strategies, we compare the reads that passed Quality control (FastCQ and Trimmotaic) depending on the sequencing strategy.

```r
theme_set(theme_bw()) #set theme to black and white

#compare reads (y-axis) between sequencing strategies (x-axis, sorted to have SE50 first) and color according to library prep (shotgun vs. capture)
ggplot(data_overview, aes(x = factor(Sequencing_Strategy, level = c("SE50", "PE100")), y = Trimmomatic_Surviving.reads, color = paste(library, Sample_type), shape = original_resequence)) + 
  
   scale_color_manual(values = wes_palette("Zissou1", n = 3)) +

  geom_point(size = 2, alpha = 0.6, aes(group = Sample_No), position = position_dodge(0.5)) + #make points, transparent, and group samples
  
  #geom_boxplot(alpha = 0.4, outlier.shape = NA) + #add boxplots but do not show them in legend
  
  #geom_violin(alpha = 0.5) + #or add violin plots
  
  
  geom_line(aes(group = Sample_No), color = "grey", position = position_dodge(0.5), show.legend = FALSE) + #add line to connect samples present in both library approaches
  
  stat_summary(fun = median, geom = "point", size = 5, alpha = 0.3, position = position_dodge(0.5)) +
  
  labs(x = "sequencing strategy", y = "reads after quality filtering") + #adjust axis labels
  
 
  theme(legend.title = element_blank()) + #remove legend title
  
  theme(panel.grid.major.x = element_blank())  #remove x-axis grid lines
```

<img src="2_data_files/figure-html/figure compare amount of reads per sequencing strategy-1.png" width="672" />

For the different library approaches (shotgun and capture enrichment, respectively), we compare the reads that mapped in BWA.


```r
theme_set(theme_bw()) #set theme to black and white

#compare reads (y-axis) between sequencing strategies (x-axis) and color according to library prep (shotgun vs. capture)
ggplot(data_overview, aes(x = factor(library, level = c("shotgun", "capture")), y = BWA_mapped.reads, color = Sample_type, shape = original_resequence)) +

  geom_boxplot(alpha = 0.4, show.legend = FALSE, outlier.shape = NA) + #add boxplots but don't include them in legend
  
  geom_point(size = 2, alpha = 0.6, position = position_jitterdodge(0.1)) + #make points, transparent, jitter a bit and group samples
  
 
  
  #geom_violin(alpha = 0.5) + #or add violin plots
  
  #geom_line(aes(group = Sample_No), color = "grey", position = position_jitterdodge(0.1), show.legend = FALSE) + #add line to connect samples present in both library approaches
  
  labs(x = "library", y = "mapped reads (BWA)") + #adjust axis labels
  
   scale_color_manual(values = wes_palette("Zissou1", n = 2)) +

  theme(legend.title = element_blank()) + #remove legend title
  
  theme(panel.grid.major.x = element_blank()) + #remove x-axis grid lines
  
  facet_zoom(ylim = c(0, 1000000), zoom.size = 1) #zoom in lower parts of y axis
```

<img src="2_data_files/figure-html/figure mapped reads per library type-1.png" width="672" />


```r
theme_set(theme_bw()) #set theme to black and white

#compare reads (y-axis) between sequencing strategies (x-axis) and color according to library prep (shotgun vs. capture)
ggplot(data_overview, aes(x = fct_reorder(paste(library, Sample_type, original_resequence),BWA_mapped.reads), y = BWA_mapped.reads, color = paste(library, Sample_type), shape = original_resequence)) +

  geom_boxplot(alpha = 0.4, show.legend = FALSE, outlier.shape = NA) + #add boxplots but don't include them in legend
  
  geom_point(size = 3, alpha = 0.6, aes(group = Sample_No), position = position_dodge(0.2)) + #make points, transparent, and group samples
  
    #geom_violin(alpha = 0.5) + #or add violin plots
  
  geom_line(aes(group = Sample_No), color = "darkgrey", position = position_dodge(0.2), show.legend = FALSE) + #add line to connect samples present in both library approaches
  
  #stat_summary(fun = median, geom = "point", size = 5, alpha = 0.3, position = position_dodge(0.5)) +
  
  facet_wrap(~Sample_type) +
  
  scale_y_log10() +
  
  annotation_logticks(sides = "l") +
  
  labs(x = "", y = "mapped reads (BWA)") + #adjust axis labels
  
   scale_color_manual(values = wes_palette("Zissou1", n = 5)) +
  
  scale_x_discrete(guide = guide_axis(n.dodge=3)) + #avoid overlap of x-axis labels

  theme(legend.title = element_blank()) + #remove legend title
  
  theme(panel.grid.major.x = element_blank()) + #remove x-axis grid lines
  
  theme(axis.ticks.x = element_blank(), axis.text.x = element_blank()) #remove x-axis ticks and text
```

<img src="2_data_files/figure-html/figure mapped reads per library type logartihmic-1.png" width="672" />



Maybe more informative about the success of the approaches is to compare for the different library approaches (shotgun and capture enrichment, respectively), % reads that mapped in BWA.


```r
theme_set(theme_bw()) #set theme to black and white

#compare reads (y-axis) between sequencing strategies (x-axis) and color according to library prep (shotgun vs. capture)
ggplot(data_overview, aes(x = fct_reorder(paste(library, Sample_type, original_resequence),BWA_mapped.reads), y = BWA_mapped_percent, color = paste(library, Sample_type), shape = original_resequence)) +

  geom_boxplot(alpha = 0.4, show.legend = FALSE, outlier.shape = NA) + #add boxplots but don't include them in legend
  
  geom_point(size = 3, alpha = 0.6, aes(group = Sample_No), position = position_dodge(0.2)) + #make points, transparent, and group samples
  
    #geom_violin(alpha = 0.5) + #or add violin plots
  
  geom_line(aes(group = Sample_No), color = "darkgrey", position = position_dodge(0.2), show.legend = FALSE) + #add line to connect samples present in both library approaches
  
  #stat_summary(fun = median, geom = "point", size = 5, alpha = 0.3, position = position_dodge(0.5)) +
  
  facet_wrap(~Sample_type) +
  
  scale_y_log10(labels = abbreviate) +
  
  annotation_logticks(sides = "l") +
  
  labs(x = "", y = "% mapped reads (BWA)") + #adjust axis labels
  
  scale_color_manual(values = wes_palette("Zissou1", n = 5)) +
  
  scale_x_discrete(guide = guide_axis(n.dodge=3)) + #avoid overlap of x-axis labels

  theme(legend.title = element_blank()) + #remove legend title
  
  theme(legend.position = "bottom") + #put legend at bottom
  
  theme(panel.grid.major.x = element_blank()) + #remove x-axis grid lines
  
  theme(axis.ticks.x = element_blank(), axis.text.x = element_blank()) #remove x-axis ticks and text
```

<img src="2_data_files/figure-html/figure percentage mapped reads per library type-1.png" width="672" />

Finally, let's have a look at the coverage


```r

theme_set(theme_bw()) #set theme to black and white

#relate initial coverage (y-axis) to final coverage (x-axis), color according to library prep (shotgun vs. capture) and sample type, shape according to original run or resequencing
ggplot(data_overview, aes(x = Final_Coverage, y = Initial_Coverage, color = paste(library, Sample_type), shape = original_resequence)) +
  
  geom_line(aes(group = Sample_No), color = "lightgrey", show.legend = FALSE) + #connect same samples
  
  geom_point(size = 3, alpha = 0.8, aes(group = Sample_No)) + #add points with slight transparency
  
  scale_y_log10() + #make y-axis logarithmic
  
  scale_x_log10() + #make x-axis logarithmic
  
  annotation_logticks() +
  
  labs(x = "final mt coverage", y = "initial mt coverage (incl. duplicates)") + #adjust axis labels
  
  scale_color_manual(values = wes_palette("Zissou1", n = 5))
#> Warning: Removed 5 row(s) containing missing values (geom_path).
#> Warning: Removed 5 rows containing missing values (geom_point).
```

<img src="2_data_files/figure-html/figure initial and final coverage-1.png" width="672" />

```r
  
  theme(legend.title = element_blank()) + #set legend title
  
  theme(legend.position = c(.8, .3),
        legend.background = element_rect(fill = "white")) #place legend in panel
#> List of 3
#>  $ legend.title     : list()
#>   ..- attr(*, "class")= chr [1:2] "element_blank" "element"
#>  $ legend.background:List of 5
#>   ..$ fill         : chr "white"
#>   ..$ colour       : NULL
#>   ..$ size         : NULL
#>   ..$ linetype     : NULL
#>   ..$ inherit.blank: logi FALSE
#>   ..- attr(*, "class")= chr [1:2] "element_rect" "element"
#>  $ legend.position  : num [1:2] 0.8 0.3
#>  - attr(*, "class")= chr [1:2] "theme" "gg"
#>  - attr(*, "complete")= logi FALSE
#>  - attr(*, "validate")= logi TRUE
```


Finally, let's have a look at the coverage


```r

theme_set(theme_bw()) #set theme to black and white

#relate number of reads (y-axis) to final coverage (x-axis), color according to library prep (shotgun vs. capture) and sample type, shape according to original run or resequencing
ggplot(data_overview, aes(x = Final_Coverage, y = Trimmomatic_Surviving.reads, color = paste(library, Sample_type), shape = original_resequence)) +
  
  geom_line(aes(group = Sample_No), color = "lightgrey", show.legend = FALSE) + #connect same samples
  
  geom_point(alpha = 0.8, aes(group = Sample_No, size = BWA_mapped_percent)) + #add points with slight transparency
  
  geom_vline(xintercept = 10, linetype = "dashed") + #include vertical line to show coverage cutoff
  
    scale_y_log10(breaks = scales::trans_breaks("log10", function(x) 10^x),
    labels = scales::trans_format("log10", scales::math_format(10^.x))) + #make y-axis logarithmic
  
  scale_x_log10() + #make x-axis logarithmic
  
  #annotation_logticks() +
  
  labs(x = "final mt coverage", y = "reads (after quality filtering)", 
       size = "% reads mapped\nto mtGenome", color ="", shape = "") + #adjust axis and legend labels
  
   scale_color_manual(values = wes_palette("Zissou1", n = 5))
#> Warning: Removed 5 row(s) containing missing values (geom_path).
#> Warning: Removed 5 rows containing missing values (geom_point).
```

<img src="2_data_files/figure-html/figure number of reads and final coverage-1.png" width="672" />


C-Curve


```r
theme_set(theme_bw()) #set theme to black and white

#relate number of distinct reads (y-axis) to total reads (x-axis), color according to library prep (shotgun vs. capture) and sample type, shape according to original run or resequencing
ggplot(data_overview, aes(x = LibComplexity_total.reads, y = LibComplexity_distinct.reads, color = paste(library, Sample_type, original_resequence), shape = Sequencing_Strategy)) +
  
  geom_line(aes(group = Sample_No), color = "lightgrey", show.legend = FALSE) + #connect same samples
  
  geom_point(alpha = 0.8, aes(group = Sample_No, size = Final_Coverage)) + #add points with slight transparency
  
  theme(panel.grid.minor.x = element_blank(), panel.grid.minor.y = element_blank()) + #remove x/y-axis grid lines
  
  labs(x = "total mapped reads", y = "distinct mapped reads", 
       size = "Final mt coverage", color ="", shape = "") + #adjust axis and legend labels
  
   scale_color_manual(values = wes_palette("Zissou1", n = 5))
#> Warning: Removed 6 row(s) containing missing values (geom_path).
#> Warning: Removed 6 rows containing missing values (geom_point).
```

<img src="2_data_files/figure-html/figure c-curve-1.png" width="672" />

comparison to total surviving reads from Trimmomatic to distinct mapped reads


```r
theme_set(theme_bw()) #set theme to black and white

#relate number of distinct reads (y-axis) to total surviving reads (x-axis), color according to library prep (shotgun vs. capture) and sample type, shape according to original run or resequencing
ggplot(data_overview, aes(x = Trimmomatic_Surviving.reads, y = LibComplexity_distinct.reads, color = paste(library, Sample_type, original_resequence), shape = Sequencing_Strategy)) +
  
  #geom_line(aes(group = Sample_No), color = "lightgrey", show.legend = FALSE) + #connect same samples
  stat_smooth(method = "lm", se = FALSE, size = 0.3, linetype = "dashed") +
  
  geom_point(alpha = 0.8, aes(group = Sample_No, size = Final_Coverage)) + #add points with slight transparency
  
  theme(panel.grid.minor.x = element_blank(), panel.grid.minor.y = element_blank()) + #remove x/y-axis grid lines
  
  labs(x = "total surviving reads (Trimmomatic)", y = "distinct mapped reads", 
       size = "final mt coverage", color ="", shape = "") + #adjust axis and legend labels
  
   scale_color_manual(values = wes_palette("Zissou1", n = 5))
#> `geom_smooth()` using formula 'y ~ x'
#> Warning: Removed 6 rows containing non-finite values (stat_smooth).
#> Warning: Removed 6 rows containing missing values (geom_point).
```

<img src="2_data_files/figure-html/figure total surving reads to distinct mapped reads-1.png" width="672" />


comparison to total surviving reads from Trimmomatic to total mapped reads


```r

theme_set(theme_bw()) #set theme to black and white

#relate number of distinct reads (y-axis) to total surviving reads (x-axis), color according to library prep (shotgun vs. capture) and sample type, shape according to original run or resequencing
ggplot(data_overview, aes(x = Trimmomatic_Surviving.reads, y = LibComplexity_total.reads, color = paste(library, Sample_type, original_resequence), shape = Sequencing_Strategy)) +
  
  geom_line(aes(group = Sample_No), color = "lightgrey", show.legend = FALSE) + #connect same samples
 
  geom_point(alpha = 0.8, aes(group = Sample_No, size = Final_Coverage)) + #add points with slight transparency
  
  theme(panel.grid.minor.x = element_blank(), panel.grid.minor.y = element_blank()) + #remove x/y-axis grid lines
  
  labs(x = "total surviving reads (Trimmomatic)", y = "total mapped reads", 
       size = "final mt coverage", color ="", shape = "") + #adjust axis and legend labels
  
   scale_color_manual(values = wes_palette("Zissou1", n = 5))
#> Warning: Removed 6 row(s) containing missing values (geom_path).
#> Warning: Removed 6 rows containing missing values (geom_point).
```

<img src="2_data_files/figure-html/figure total surving reads to total mapped reads-1.png" width="672" />

Comparison distinct mapped reads to DNA concentration


```r
theme_set(theme_bw()) #set theme to black and white

#relate number of distinct reads (y-axis) to DNA concentration (x-axis), color according to library prep (shotgun vs. capture) and sample type, shape according to original run or resequencing
ggplot(data_overview, aes(x = DNA_conc, y = LibComplexity_distinct.reads, color = paste(library, Sample_type, original_resequence), shape = Sequencing_Strategy)) +
  
  geom_line(aes(group = Sample_No), color = "lightgrey", show.legend = FALSE) + #connect same samples
  
  geom_point(alpha = 0.8, aes(group = Sample_No, size = Final_Coverage)) + #add points with slight transparency
  
  scale_x_log10() +
  
  scale_y_log10() +
  
  theme(panel.grid.minor.x = element_blank(), panel.grid.minor.y = element_blank()) + #remove x/y-axis grid lines
  
  labs(x = "DNA concentration (ng/ul)", y = "distinct mapped reads", 
       size = "Final mt coverage", color ="", shape = "") + #adjust axis and legend labels
  
   scale_color_manual(values = wes_palette("Zissou1", n = 5))
#> Warning: Removed 28 row(s) containing missing values (geom_path).
#> Warning: Removed 28 rows containing missing values (geom_point).
```

<img src="2_data_files/figure-html/figure distinct reads DNA concentration-1.png" width="672" />


plot mt coverage and st.dv.


```r
theme_set(theme_bw()) #set theme to black and white

#plot final mt coverage (y-axis) including st.dev for every sample (x-axis), color according to library prep (shotgun vs. capture) and sample type, shape according to original run or resequencing
ggplot(data_overview, aes(x = reorder(Sample_No, Initial_Coverage), y = Final_Coverage, color = paste(library, Sample_type, original_resequence), shape = Sequencing_Strategy)) +
  
  geom_point(aes(y=Final_Coverage), alpha = 0.9) +
  
  geom_point(aes(y=Initial_Coverage), alpha = 0.4) +
  
  geom_errorbar(aes(ymin = Final_Coverage - Final_Coverage_Stdev, ymax = Final_Coverage + Final_Coverage_Stdev)) +
  
  geom_errorbar(aes(ymin = Initial_Coverage - Initial_Coverage_Stdev, ymax = Initial_Coverage + Initial_Coverage_Stdev), alpha = 0.4) +
  
  geom_hline(yintercept = 10, linetype = "dashed") + #include horizontal line to show coverage cutoff
  
  scale_y_continuous(trans = pseudolog10_trans, breaks = c(0, 10, 100, 1000, 10000)) +
  
  coord_cartesian(ylim = c(0, 10000)) +
  
  labs(x = "sample", y = "initial & final mt coverage (mean+-sd)", 
       color ="", shape = "") + #adjust axis and legend labels
  
  theme(axis.text.x = element_text(angle = 50, vjust = 1, hjust = 1, size = 8)) +
  
  scale_x_discrete(guide = guide_axis(n.dodge=2)) + #avoid overlap of x-axis labels
  
  
  scale_color_manual(values = wes_palette("Zissou1", n = 5))
#> Warning: Removed 5 rows containing missing values (geom_point).
```

<img src="2_data_files/figure-html/mt coverage-1.png" width="672" />





















---
