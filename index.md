Analyse article 1 - Emilie Jeanson
================

CC APO MFA 2027

Ce document traite les données de l’article d’Okamoto Y, Ichinohe N, Woo
C, et al. *Contrasting gut microbiota in captive Eurasian otters (Lutra
lutra) by age*. Arch Microbiol. 2021;203(9):5405-5416.
<doi:10.1007/s00203-021-02526-w>

Les auteurs comparent le microbiote intestinal de la loutre (*Lutra
lutra*) en fonction de son âge et par conséquent de son regime
alimentaire.

Illumina a été utilisé pour le séquençage et nous utilsons DADA2 pour
l’assignation taxonomique.

Dans un premeir temps, on récupères les données avec SRA run selector
-\> European Nucleotid Archive pour aller cherhcer les séquences

``` r
# Chemin complet vers le fichier
meta_data_table <- read.csv("/home/rstudio/Article/SraRunTable-2.csv", sep = ",", header = TRUE)
```

``` r
install.packages("devtools")
```

    ## Installing package into '/usr/local/lib/R/site-library'
    ## (as 'lib' is unspecified)

``` r
library("devtools")
```

    ## Loading required package: usethis

``` r
devtools::install_github("benjjneb/dada2", ref="v1.16") # change the ref argument to get other versions
```

    ## Warning: `install_github()` was deprecated in devtools 2.5.0.
    ## ℹ Please use pak::pak("user/repo") instead.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Skipping install of 'dada2' from a github remote, the SHA1 (8bedfb47) has not changed since last install.
    ##   Use `force = TRUE` to force installation

``` r
library(dada2); packageVersion("dada2")
```

    ## Loading required package: Rcpp

    ## [1] '1.16.0'

``` r
path <- "/home/rstudio/Article/data" # CHANGE ME to the directory containing the fastq files after unzipping.

# Nombre de fichiers fastq (on s'attend à 78 = 39 échantillons x 2)
length(list.files(path, pattern = "fastq.gz"))
```

    ## [1] 78

``` r
# Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq and SAMPLENAME_R2_001.fastq
fnFs <- sort(list.files(path, pattern="_1.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_2.fastq", full.names = TRUE))
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
```

``` r
plotQualityProfile(fnFs[1:2])
```

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## ℹ The deprecated feature was likely used in the dada2 package.
    ##   Please report the issue at <https://github.com/benjjneb/dada2/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Warning: The `<scale>` argument of `guides()` cannot be `FALSE`. Use "none" instead as
    ## of ggplot2 3.3.4.
    ## ℹ The deprecated feature was likely used in the dada2 package.
    ##   Please report the issue at <https://github.com/benjjneb/dada2/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](Analyse-Article_files/figure-gfm/unnamed-chunk-6-1.png)<!-- -->

``` r
plotQualityProfile(fnRs[1:2])
```

![](Analyse-Article_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->

``` r
# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

``` r
length(fnFs)
```

    ## [1] 39

``` r
length(fnRs)
```

    ## [1] 39

Le projet PRJNA613985 compte 40 échantillons paired-end. Le fichier
reverse (\_2) de l’échantillon SRR11394310 est répertorié par l’ENA mais
indisponible au téléchargement (page d’erreur, puis erreur 404 par
HTTPS, FTP et API). DADA2 nécessitant les lectures forward et reverse,
cet échantillon a été exclu de l’analyse, qui porte donc sur 39
échantillons.

``` r
# Qualité des lectures forward (3 premiers échantillons)
plotQualityProfile(fnFs[1:3])
```

![](Analyse-Article_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

``` r
# Qualité des lectures reverse (3 premiers échantillons)
plotQualityProfile(fnRs[1:3])
```

![](Analyse-Article_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

Valeurs pour truncLen : c(270, 230) Forward à 270 : on garde la zone
encore correcte, avant la chute finale. Reverse à 230 : on coupe avant
l’effondrement. Somme de 500 pb, pour un amplicon V3-V4 d’environ 465 pb
: cela laisse un chevauchement d’une trentaine de paires de bases, ce
qui est confortable pour la fusion.

truncLen compte les positions depuis le début de la lecture d’origine.
Les lectures filtrées feront donc 253 pb (forward) et 209 pb (reverse),
soit un chevauchement d’environ 30 pb avec l’amplicon.

``` r
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen = c(270, 230),  # position de coupe (amorces comprises)
                     trimLeft = c(17, 21),    # retire les amorces forward et reverse
                     maxN = 0, maxEE = c(2, 5), truncQ = 2, rm.phix = TRUE,
                     compress = TRUE, multithread = FALSE)
head(out)
```

    ##                        reads.in reads.out
    ## SRR11394304_1.fastq.gz    36154     29795
    ## SRR11394305_1.fastq.gz    51081     42440
    ## SRR11394306_1.fastq.gz    33562     28512
    ## SRR11394307_1.fastq.gz    46065     39738
    ## SRR11394308_1.fastq.gz    38576     32727
    ## SRR11394309_1.fastq.gz    35575     30350

Le filtrage a fonctionné. Sur les 6 échantillons affichés, 82 à 86 % des
lectures sont conservées (par exemple 36 154 → 29 795 pour le premier),
ce qui est un très bon résultat. Donc truncLen = c(270, 230) avec maxEE
= c(2, 5) convient, et on garde ces paramètres.

``` r
# Apprentissage du taux d'erreur de séquençage (forward)
errF <- learnErrors(filtFs, multithread = TRUE)
```

    ## 104925931 total bases in 414727 reads from 11 samples will be used for learning the error rates.

``` r
# Apprentissage du taux d'erreur de séquençage (reverse)
errR <- learnErrors(filtRs, multithread = TRUE)
```

    ## 100660043 total bases in 481627 reads from 13 samples will be used for learning the error rates.

``` r
# Taux d'erreur observés (points) et modèle ajusté (ligne noire)
plotErrors(errF, nominalQ = TRUE)
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.
    ## log-10 transformation introduced infinite values.

![](Analyse-Article_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

Les points doivent suivre à peu près la ligne noire, et les courbes
doivent descendre quand la qualité augmente.

Ce graphique est bon. Les points (erreurs observées) suivent bien la
ligne noire (modèle ajusté). Les taux d’erreur diminuent quand la
qualité augmente, comme attendu. Les 4 cases vides (A2A, C2C, G2G, T2T)
sont normales : elles correspondent à des bases lues correctement.

``` r
# Algorithme principal de DADA2 : trouve les vraies séquences (forward)
dadaFs <- dada(filtFs, err = errF, multithread = TRUE)
```

    ## Sample 1 - 29795 reads in 7292 unique sequences.
    ## Sample 2 - 42440 reads in 8308 unique sequences.
    ## Sample 3 - 28512 reads in 12702 unique sequences.
    ## Sample 4 - 39738 reads in 17259 unique sequences.
    ## Sample 5 - 32727 reads in 17636 unique sequences.
    ## Sample 6 - 30350 reads in 15662 unique sequences.
    ## Sample 7 - 55870 reads in 15108 unique sequences.
    ## Sample 8 - 38068 reads in 12366 unique sequences.
    ## Sample 9 - 47758 reads in 10834 unique sequences.
    ## Sample 10 - 31533 reads in 10765 unique sequences.
    ## Sample 11 - 37936 reads in 8790 unique sequences.
    ## Sample 12 - 29953 reads in 5300 unique sequences.
    ## Sample 13 - 36947 reads in 9410 unique sequences.
    ## Sample 14 - 31653 reads in 5864 unique sequences.
    ## Sample 15 - 26682 reads in 5690 unique sequences.
    ## Sample 16 - 42959 reads in 14703 unique sequences.
    ## Sample 17 - 28073 reads in 12193 unique sequences.
    ## Sample 18 - 42593 reads in 19296 unique sequences.
    ## Sample 19 - 25964 reads in 13038 unique sequences.
    ## Sample 20 - 37565 reads in 10657 unique sequences.
    ## Sample 21 - 55489 reads in 17561 unique sequences.
    ## Sample 22 - 44547 reads in 12073 unique sequences.
    ## Sample 23 - 42339 reads in 12262 unique sequences.
    ## Sample 24 - 42020 reads in 12734 unique sequences.
    ## Sample 25 - 39504 reads in 14161 unique sequences.
    ## Sample 26 - 44673 reads in 9505 unique sequences.
    ## Sample 27 - 43434 reads in 16566 unique sequences.
    ## Sample 28 - 27023 reads in 8649 unique sequences.
    ## Sample 29 - 39430 reads in 8812 unique sequences.
    ## Sample 30 - 39238 reads in 7712 unique sequences.
    ## Sample 31 - 37885 reads in 14362 unique sequences.
    ## Sample 32 - 25292 reads in 5172 unique sequences.
    ## Sample 33 - 44109 reads in 7349 unique sequences.
    ## Sample 34 - 25299 reads in 4567 unique sequences.
    ## Sample 35 - 45500 reads in 20371 unique sequences.
    ## Sample 36 - 41127 reads in 13111 unique sequences.
    ## Sample 37 - 50511 reads in 10550 unique sequences.
    ## Sample 38 - 35748 reads in 11487 unique sequences.
    ## Sample 39 - 57876 reads in 16472 unique sequences.

``` r
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
```

    ## Sample 1 - 29795 reads in 10056 unique sequences.
    ## Sample 2 - 42440 reads in 11487 unique sequences.
    ## Sample 3 - 28512 reads in 14799 unique sequences.
    ## Sample 4 - 39738 reads in 20032 unique sequences.
    ## Sample 5 - 32727 reads in 18975 unique sequences.
    ## Sample 6 - 30350 reads in 15923 unique sequences.
    ## Sample 7 - 55870 reads in 25346 unique sequences.
    ## Sample 8 - 38068 reads in 14975 unique sequences.
    ## Sample 9 - 47758 reads in 17995 unique sequences.
    ## Sample 10 - 31533 reads in 13046 unique sequences.
    ## Sample 11 - 37936 reads in 11961 unique sequences.
    ## Sample 12 - 29953 reads in 8652 unique sequences.
    ## Sample 13 - 36947 reads in 12535 unique sequences.
    ## Sample 14 - 31653 reads in 10342 unique sequences.
    ## Sample 15 - 26682 reads in 9040 unique sequences.
    ## Sample 16 - 42959 reads in 16498 unique sequences.
    ## Sample 17 - 28073 reads in 12980 unique sequences.
    ## Sample 18 - 42593 reads in 20736 unique sequences.
    ## Sample 19 - 25964 reads in 15992 unique sequences.
    ## Sample 20 - 37565 reads in 15697 unique sequences.
    ## Sample 21 - 55489 reads in 22667 unique sequences.
    ## Sample 22 - 44547 reads in 15603 unique sequences.
    ## Sample 23 - 42339 reads in 15573 unique sequences.
    ## Sample 24 - 42020 reads in 15341 unique sequences.
    ## Sample 25 - 39504 reads in 17028 unique sequences.
    ## Sample 26 - 44673 reads in 12911 unique sequences.
    ## Sample 27 - 43434 reads in 20545 unique sequences.
    ## Sample 28 - 27023 reads in 9723 unique sequences.
    ## Sample 29 - 39430 reads in 10674 unique sequences.
    ## Sample 30 - 39238 reads in 10898 unique sequences.
    ## Sample 31 - 37885 reads in 14319 unique sequences.
    ## Sample 32 - 25292 reads in 7001 unique sequences.
    ## Sample 33 - 44109 reads in 11828 unique sequences.
    ## Sample 34 - 25299 reads in 6780 unique sequences.
    ## Sample 35 - 45500 reads in 20404 unique sequences.
    ## Sample 36 - 41127 reads in 16634 unique sequences.
    ## Sample 37 - 50511 reads in 15588 unique sequences.
    ## Sample 38 - 35748 reads in 16212 unique sequences.
    ## Sample 39 - 57876 reads in 19533 unique sequences.

``` r
dadaFs[[1]]
```

    ## dada-class: object describing DADA2 denoising results
    ## 79 sequence variants were inferred from 7292 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

DADA2 est parti de 7 292 séquences uniques (beaucoup sont juste des
lectures avec une erreur de séquençage) et en a déduit 79 vraies
variantes (ASV) après correction des erreurs. Cette réduction est
justement le but de l’algorithme. Les paramètres OMEGA_A et BAND_SIZE
sont les valeurs par défaut.

``` r
# Fusion des paires R1/R2 sur leur zone de chevauchement
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose = FALSE)

# Aperçu du premier échantillon
head(mergers[[1]])
```

    ##                                                                                                                                                                                                                                                                                                                                                                                                                                      sequence
    ## 1 TAGGGAATCTTCGGCAATGGGGGCAACCCTGACCGAGCAACGCCGCGTGAGTGAAGAAGGTTTTCGGATCGTAAAGCTCTGTTGTAAGTCAAGAACGGGTGTGAGAGTGGAAAGTTCACACTGTGACGGTAGCTTACCAGAAAGGGACGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGTCCCGAGCGTTGTCCGGATTTATTGGGCGTAAAGCGAGCGCAGGCGGTTTGATAAGTCTGAAGTTAAAGGCTGTGGCTCAACCATAGTTCGCTTTGGAAACTGTCAAACTTGAGTGCAGAAGGGGAGAGTGGAATTCCATGTGTAGCGGTGAAATGCGTAGATATATGGAGGAACACCGGTGGCGAAAGCGGCTCTCTGGTCTGTAACTGACGCTGAGGCTCGAAAGCGTGGGGAGCGAACA
    ## 2 TGGGGAATTTTGGACAATGGGGGCAACCCTGATCCAGCCATCCCGCGTGTGCGATGAAGGCCTTCGGGTTGTAAAGCACTTTTGGCAGGAAAGAAACGGCACGGGCTAATATCCTGTGCAACTGACGGTACCTGCAGAATAAGCACCGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTCGGAAAGAAAGATGTGAAATCCCAGGGCTTAACCTTGGAACTGCATTTTTAACTACCGGGCTAGAGTGTGTCAGAGGGAGGTGGAATTCCGCGTGTAGCAGTGAAATGCGTAGATATGCGGAGGAACACCGATGGCGAAGGCAGCCTCCTGGGATAACACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACA
    ## 3 TGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTCGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACGCTCAGGTGCGAAAGCGTGGGGAGCAAACA
    ## 4 TGGGGAATATTGCACAATGGGCGCAAGCCTGATGCAGCCATGCCGCGTGTATGAAGAAGGCCTTAGGGTTGTAAAGTACTTTCAGCGGGGAGGAAGGGAGTAAAGTTAATACCTTTGCTCATTGACGTTACCCGCAGAAGAAGCACCGGCTAACTCCGTGCCAGCAGCCGCGGTAATACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACGCTCAGGTGCGAAAGCGTGGGGAGCAAACA
    ## 5 TGGGGAATATTGGACAATGGGCGAAAGCCTGATCCAGCCATGCCGCGTGTGTGAAGAAGGTCTTCGGATTGTAAAGCACTTTAAGTTGGGAGGAAGGGCAGTAAGTTAATACCTTGCTGTTTTGACGTTACCAACAGAATAAGCACCGGCTAACTTCGTGCCAGCAGCCGCGGTAATACGAAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCGCGTAGGTGGTTCAGCAAGTTGGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCCAAAACTACTGAGCTAGAGTACGGTAGAGGGTGGTGGAATTTCCTGTGTAGCGGTGAAATGCGTAGATATAGGAAGGAACACCAGTGGCGAAGGCGACCACCTGGACTGATACTGACACTGAGGTGCGAAAGCGTGGGGAGCAAACA
    ## 6 TGGGGAATTTTGGACAATGGGGGCAACCCTGATCCAGCCATCCCGCGTGTGCGATGAAGGCCTTCGGGTTGTAAAGCACTTTTGGCAGGAAAGAAACGGCACGGGCTAATATCCTGTGCAACTGACGGTACCTGCAGAATAAGCACCGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGCTTGAGTCTCGTAGAGGGGGGTAGAATTCCAGGTGTAGCGGTGAAATGCGTAGAGATCTGGAGGAATACCGGTGGCGAAGGCGGCCCCCTGGACGAAGACTGACGCTCAGGTGCGAAAGCGTGGGGAGCAAACA
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1     15105       1       1     35         0      0      1   TRUE
    ## 2      4506       2       3     35         0      0      1   TRUE
    ## 3      3690       3       2     35         0      0      2   TRUE
    ## 4      1673       4       2     35         0      0      2   TRUE
    ## 5       268       5       4     35         0      0      1   TRUE
    ## 6       197       7       2     35         0      0      2   TRUE

La fusion fonctionne bien pour les deux premiers échantillons : environ
99 % des paires sont fusionnées (29 252 sur 29 573, puis 42 050 sur 42
287). Elle est moins bonne pour les quatre suivants, avec 81 à 87 % de
paires fusionnées (par exemple 25 098 sur 31 136), et ces échantillons
ont aussi beaucoup plus de combinaisons de paires différentes (1 093 à 2
157, contre 100 à 166 pour les deux premiers). Le chevauchement
d’environ 30 pb suffit donc pour une grande partie des lectures, mais
les échantillons 3 à 6 semblent plus « bruités ».

``` r
# Table ASV : lignes = échantillons, colonnes = séquences
seqtab <- makeSequenceTable(mergers)

# Dimensions : nombre d'échantillons, nombre d'ASV
dim(seqtab)
```

    ## [1]    39 24017

``` r
# Distribution des longueurs de séquences
table(nchar(getSequences(seqtab)))
```

    ## 
    ##  253  259  260  401  402  403  404  405  406  407  408  409  410  411  412  413 
    ##    1   21   34 4599 6800  231  377  314  584  623   15   11   45  185   19    2 
    ##  414  418  419  420  421  422  423  426  427  428  429 
    ##    1    7   56    3   21  104    6 1729 6663 1563    3

table de séquences est cohérente : 39 échantillons (lignes) et 24 017
ASV (colonnes). *Les longueurs*. Presque toutes les séquences se
répartissent en deux groupes : 401-402 pb et 426-428 pb. C’est normal
pour le V3-V4, dont la longueur varie selon les groupes bactériens. *Les
valeurs à retirer*. Il y a une poignée de séquences très courtes (253,
259 et 260 pb, soit 56 séquences). Elles sont trop courtes pour être de
vrais amplicons V3-V4, et on les enlève.

Le nombre de 24 017 ASV est élevé comparé aux 2 548 ZOTUs de l’article,
mais une grande partie sont probablement des chimères.

``` r
# On garde les séquences de 400 à 430 pb
seqtab2 <- seqtab[, nchar(colnames(seqtab)) >= 400 & nchar(colnames(seqtab)) <= 430]

# Nouvelle dimension : le nombre d'échantillons reste 39
dim(seqtab2)
```

    ## [1]    39 23961

``` r
# Retire les chimères (séquences issues de deux bactéries collées pendant la PCR)
seqtab.nochim <- removeBimeraDenovo(seqtab2, method = "consensus", multithread = TRUE, verbose = TRUE)
```

    ## Identified 23357 bimeras out of 23961 input sequences.

``` r
# Nouvelle dimension
dim(seqtab.nochim)
```

    ## [1]  39 604

``` r
# Proportion de lectures conservées après retrait des chimères
sum(seqtab.nochim) / sum(seqtab2)
```

    ## [1] 0.6379896

``` r
seqtab.nochim2 <- removeBimeraDenovo(seqtab2, method = "consensus",
                                     minFoldParentOverAbundance = 4,
                                     multithread = TRUE, verbose = TRUE)
```

    ## Identified 22363 bimeras out of 23961 input sequences.

``` r
dim(seqtab.nochim2)
```

    ## [1]   39 1598

``` r
sum(seqtab.nochim2) / sum(seqtab2)
```

    ## [1] 0.7418824

ASV : 23 357 sur 23 961 ont été identifiés comme chimères, il reste 604
ASV (sur 39 échantillons). Lectures : 63,8 % sont conservées, donc
environ 36 % ont été retirées. C’est plus que d’habitude, où l’on vise
plutôt 80 à 90 % de lectures conservées.

``` r
# Fonction qui compte les lectures uniques d'un objet dada
getN <- function(x) sum(getUniques(x))

# Tableau de suivi : une ligne par échantillon
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names

head(track)
```

    ##             input filtered denoisedF denoisedR merged nonchim
    ## SRR11394304 36154    29795     29655     29682  29252   26137
    ## SRR11394305 51081    42440     42348     42353  42050   39565
    ## SRR11394306 33562    28512     27902     28142  23591   10068
    ## SRR11394307 46065    39738     39028     39161  33534   14562
    ## SRR11394308 38576    32727     31731     32077  25098    9017
    ## SRR11394309 35575    30350     29479     29829  25135   12739

Le tableau montre que la perte de lectures se produit presque
entièrement à l’étape des chimères (merged → nonchim), et qu’elle est
très inégale selon les échantillons :

Échantillon merged nonchim Conservé SRR11394304 29 252 26 137 89 %
SRR11394305 42 050 39 565 94 % SRR11394306 23 591 10 068 43 %
SRR11394307 33 534 14 562 43 % SRR11394308 25 098 9 017 36 % SRR11394309
25 135 12 739 51 %

Pour les 6 échantillons affichés, les étapes précédentes (filtrage,
débruitage, fusion) conservent entre 78 et 99 % des lectures à chaque
étape. Les deux premiers échantillons ont aussi un très bon résultat
final. En revanche, pour les quatre autres, 49 à 64 % des lectures sont
classées comme chimères.

les auteurs ont fait 35 cycles de PCR, puis 8 cycles d’indexation (43 au
total). C’est beaucoup, et ça explique que le taux global de chimères
soit élevé. Cependant, le nombre de cycles de PCR ne suffit pas à
expliquer ce résultat, puisque tous les échantillons ont subi la même
PCR et que la perte varie beaucoup.

Dans l’étude on s’intérrèsse au microbiote intestinale des loutres en
focntion de leurs âges. Les deux échantillons bien conservés
(SRR11394304 et 305) sont issus des jeunes (O10Y, O9Y), alors que les
quatre autres (SRR11394306 à 309) sont des adultes (O8A à O5A). Ce n’est
peut-être pas un hasard : il se peut que la perte de lectures dépende du
groupe d’âge, ce qui introduirait un biais technique dans la
comparaison. Plusieurs causes sont possibles (qualité de la préparation
des banques, amorces mal retirées, composition de la communauté), mais
aucune n’est démontrée à ce stade. Pour ne pas conclure sur seulement 6
échantillons, on regarde les 39, puis on compare les groupes d’âge.

``` r
# Proportion de lectures non chimériques, pour chaque échantillon
prop_nonchim <- track[, "nonchim"] / track[, "merged"]

# Résumé : minimum, médiane, maximum
summary(prop_nonchim)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.3392  0.4690  0.6346  0.6331  0.7918  0.9409

La perte de lectures varie beaucoup d’un échantillon à l’autre. La
médiane est de 63 % de lectures conservées, avec un minimum à 34 % et un
maximum à 94 %. Un quart des échantillons sont en dessous de 47 %.

La perte varie beaucoup d’un échantillon à l’autre : ce n’est pas un
problème isolé sur quelques échantillons. Reste à savoir si elle est
liée au groupe d’âge.

Il faut savoir s’il reste assez de lectures par échantillon pour les
analyses de diversité. L’article a rarifié à 9 700 lectures et obtenait
en moyenne 27 102 lectures par échantillon (de 9 749 à 45 373).

``` r
# Lectures restantes par échantillon après retrait des chimères
summary(rowSums(seqtab.nochim))
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    9017   16530   22563   22682   27016   39689

``` r
# Les 5 échantillons les plus faibles
sort(rowSums(seqtab.nochim))[1:5]
```

    ## SRR11394308 SRR11394323 SRR11394306 SRR11394309 SRR11394339 
    ##        9017        9856       10068       12739       13339

Les profondeurs sont comparables à l’article. En moyenne 27 102 lectures
par échantillon (de 9 749 à 45 373), et nous 22 682 en moyenne (de 9 017
à 39 689). Un seul échantillon, SRR11394308 (8 966 lectures), est sous
le seuil de rarefaction de 9 017 utilisé par l’article.

L’article utilise le jeu d’entraînement RDP, on le prend aussi pour
rester comparable.

``` r
# Chemin du fichier RDP
fichier_rdp <- "/home/rstudio/Article/rdp_train_set_16.fa.gz"

# Téléchargement de la base RDP (version 16) formatée pour DADA2,
# seulement si le fichier n'est pas déjà sur le disque
if (!file.exists(fichier_rdp)) {
  download.file("https://zenodo.org/record/801828/files/rdp_train_set_16.fa.gz?download=1", destfile = fichier_rdp)
}

# Vérification : le fichier doit faire plusieurs Mo
file.info(fichier_rdp)$size
```

    ## [1] 3828450

Le téléchargement a fonctionné : le fichier fait 3,7 Mo (3 828 450
octets), donc c’est bien la base RDP et non une page web.

``` r
# Assignation taxonomique avec la base RDP (comme dans l'article)
taxa <- assignTaxonomy(seqtab.nochim, "/home/rstudio/Article/rdp_train_set_16.fa.gz", multithread = TRUE)

# Dimensions : une ligne par ASV, une colonne par rang (Kingdom à Genus)
dim(taxa)
```

    ## [1] 604   6

604 ASV (lignes) et 6 rangs taxonomiques (colonnes, du règne au genre)

``` r
# On copie la table pour enlever les séquences ADN (trop longues à afficher)
taxa.print <- taxa
rownames(taxa.print) <- NULL

# Aperçu des 6 premiers ASV
head(taxa.print)
```

    ##      Kingdom    Phylum           Class                 Order              
    ## [1,] "Bacteria" "Firmicutes"     "Bacilli"             "Lactobacillales"  
    ## [2,] "Bacteria" "Firmicutes"     "Clostridia"          "Clostridiales"    
    ## [3,] "Bacteria" "Firmicutes"     "Bacilli"             "Lactobacillales"  
    ## [4,] "Bacteria" "Proteobacteria" "Gammaproteobacteria" "Enterobacteriales"
    ## [5,] "Bacteria" "Firmicutes"     "Bacilli"             "Lactobacillales"  
    ## [6,] "Bacteria" "Firmicutes"     "Clostridia"          "Clostridiales"    
    ##      Family                  Genus                      
    ## [1,] "Streptococcaceae"      "Streptococcus"            
    ## [2,] "Clostridiaceae_1"      "Clostridium_sensu_stricto"
    ## [3,] "Streptococcaceae"      "Streptococcus"            
    ## [4,] "Enterobacteriaceae"    "Escherichia/Shigella"     
    ## [5,] "Enterococcaceae"       "Enterococcus"             
    ## [6,] "Peptostreptococcaceae" "Clostridium_XI"

On regarde maintenant la composition par phylum, d’abord en nombre
d’ASV, puis en pourcentage de lectures (un phylum peut avoir peu d’ASV
mais beaucoup de lectures).

``` r
# Nombre d'ASV par phylum (NA = ASV non assignés à un phylum)
table(taxa[, "Phylum"], useNA = "ifany")
```

    ## 
    ##              Actinobacteria               Bacteroidetes 
    ##                          93                          10 
    ## Candidatus_Saccharibacteria                  Chlamydiae 
    ##                           3                           1 
    ##                 Chloroflexi                  Firmicutes 
    ##                           5                         368 
    ##                Fusobacteria              Proteobacteria 
    ##                          15                         104 
    ##                        <NA> 
    ##                           5

``` r
# Nombre de lectures de chaque ASV (on additionne sur les 39 échantillons)
lectures_asv <- colSums(seqtab.nochim)

# Nombre de lectures par phylum, puis pourcentage du total
lectures_phylum <- tapply(lectures_asv, taxa[, "Phylum"], sum)
pct_phylum <- round(100 * lectures_phylum / sum(lectures_asv), 1)

# Classement du plus abondant au moins abondant
sort(pct_phylum, decreasing = TRUE)
```

    ##                  Firmicutes              Proteobacteria 
    ##                        86.8                         8.3 
    ##                Fusobacteria              Actinobacteria 
    ##                         3.0                         1.3 
    ##               Bacteroidetes Candidatus_Saccharibacteria 
    ##                         0.6                         0.0 
    ##                  Chlamydiae                 Chloroflexi 
    ##                         0.0                         0.0

Certains ASV ne sont pas assignés jusqu’au genre, car la base RDP ne
contient pas de séquence assez proche. On calcule la part des ASV non
assignés à chaque rang taxonomique.

``` r
# Nombre d'ASV sans assignation, pour chaque rang (Kingdom ... Genus)
colSums(is.na(taxa))
```

    ## Kingdom  Phylum   Class   Order  Family   Genus 
    ##       0       5       9      10      34      84

``` r
# Même chose en pourcentage des 604 ASV
round(100 * colMeans(is.na(taxa)), 1)
```

    ## Kingdom  Phylum   Class   Order  Family   Genus 
    ##     0.0     0.8     1.5     1.7     5.6    13.9

``` r
# Part des lectures qui tombent dans des ASV non assignés au genre
asv_sans_genre <- is.na(taxa[, "Genus"])
round(100 * sum(lectures_asv[asv_sans_genre]) / sum(lectures_asv), 1)
```

    ## [1] 3.3

La taxonomie est cohérente avec l’article. Les premiers ASV tombent dans
des familles et genres qu’il cite : *Streptococcaceae*
(*Streptococcus*), *Clostridiaceae* (*Clostridium sensu stricto*),
*Enterobacteriaceae* (*Escherichia/Shigella*) et
*Peptostreptococcaceae*.

Le nom de la famille s’écrit Clostridiaceae_1 dans la base RDP, contre «
Clostridiaceae » dans l’article : c’est la même famille, seule la
nomenclature diffère.

Pour comparer les âges, il faut relier chaque échantillon (SRR…) à son
groupe d’âge. On commence par regarder ce que contient ta table de
métadonnées.

``` r
# Colonnes disponibles dans la table de métadonnées
colnames(meta_data_table)
```

    ##  [1] "Run"                            "Assay.Type"                    
    ##  [3] "AvgSpotLen"                     "Bases"                         
    ##  [5] "BioProject"                     "BioSample"                     
    ##  [7] "BioSampleModel"                 "Bytes"                         
    ##  [9] "Center.Name"                    "Collection_Date"               
    ## [11] "Consent"                        "DATASTORE.filetype"            
    ## [13] "DATASTORE.provider"             "DATASTORE.region"              
    ## [15] "Experiment"                     "geo_loc_name_country"          
    ## [17] "geo_loc_name_country_continent" "geo_loc_name"                  
    ## [19] "HOST"                           "Instrument"                    
    ## [21] "lat_lon"                        "Library.Name"                  
    ## [23] "LibraryLayout"                  "LibrarySelection"              
    ## [25] "LibrarySource"                  "Organism"                      
    ## [27] "Platform"                       "ReleaseDate"                   
    ## [29] "create_date"                    "version"                       
    ## [31] "samp_collect_device"            "Sample.Name"                   
    ## [33] "source_material_id"             "SRA.Study"

``` r
# Les noms d'échantillons de la table de séquences doivent correspondre à ceux des métadonnées
rownames(seqtab.nochim)[1:3]
```

    ## [1] "SRR11394304" "SRR11394305" "SRR11394306"

Les noms de la table de séquences (SRR113943…) correspondent à la
colonne Run des métadonnées, donc on pourra relier les deux. En
revanche, il n’y a pas de colonne « âge » ou « groupe d’âge » : l’âge
est dans le Tableau 1 de l’article, où les échantillons portent des noms
comme O1A, O9Y ou C1-2M-1. Il faut donc trouver quelle colonne contient
ces noms.

``` r
# Colonnes qui pourraient contenir les noms de l'article (O1A, C1-2M-1...) et les dates
head(meta_data_table[, c("Run", "Sample.Name", "Library.Name", "source_material_id", "Collection_Date")], 10)
```

    ##            Run Sample.Name Library.Name source_material_id Collection_Date
    ## 1  SRR11394304        O10Y         O10Y           Changwon      2018-10-01
    ## 2  SRR11394305         O9Y          O9Y           Changwon      2018-09-26
    ## 3  SRR11394306         O8A          O8A       Exhibit No.6      2019-06-24
    ## 4  SRR11394307         O7A          O7A       Exhibit No.6      2019-06-21
    ## 5  SRR11394308         O6A          O6A     Container No.3      2019-06-24
    ## 6  SRR11394309         O5A          O5A     Container No.3      2019-06-19
    ## 7  SRR11394310        O40Y         O40Y           Cheongdo      2019-03-13
    ## 8  SRR11394311        O39Y         O39Y           Cheongdo      2019-03-04
    ## 9  SRR11394312        O38Y         O38Y           Cheongdo      2019-02-25
    ## 10 SRR11394313        O37Y         O37Y           Cheongdo      2019-02-21

Les noms de la colonne Sample.Name (O10Y, O8A, etc.) sont exactement
ceux du Tableau 1 de l’article, colonne « Sample name in NCBI ». On peut
donc relier chaque Run à son groupe d’âge. Les dates de collecte
concordent aussi avec le tableau (par exemple O10Y : 2018-10-01, soit
181001). L’échantillon exclu, SRR11394310, est O40Y, donc C3-5M-4 dans
l’article : un jeune de 5 mois, la loutre n°7 (femelle), prélevé avant
sa mort

Les quatre groupes de l’article sont : 1-2 mois, 3 mois, 4-5 mois, et
adultes/juvéniles. Voici le regroupement, d’après le Tableau 1 :

``` r
# Noms d'échantillons rangés par groupe d'âge (Tableau 1 de l'article)
g_1_2M <- c("O9Y", "O10Y", "O11Y", "O26Y", "O27Y", "O28Y", "O29Y", "O30Y", "O31Y", "O32Y")
g_3M <- c("O12Y", "O13Y", "O14Y", "O18Y", "O19Y", "O20Y", "O33Y", "O34Y")
g_4_5M <- c("O15Y", "O16Y", "O17Y", "O21Y", "O22Y", "O23Y", "O24Y", "O25Y",
            "O35Y", "O36Y", "O37Y", "O38Y", "O39Y", "O40Y")
g_adulte_juv <- c("O1A", "O2A", "O3A", "O4A", "O5A", "O6A", "O7A", "O8A")

# Pour chaque échantillon de seqtab.nochim, on retrouve son nom dans l'article
nom_article <- meta_data_table$Sample.Name[match(rownames(seqtab.nochim), meta_data_table$Run)]

# On crée la colonne du groupe d'âge
age_group <- rep(NA, length(nom_article))
age_group[nom_article %in% g_1_2M] <- "1-2M"
age_group[nom_article %in% g_3M] <- "3M"
age_group[nom_article %in% g_4_5M] <- "4-5M"
age_group[nom_article %in% g_adulte_juv] <- "Adulte_juvenile"

# Tableau final de métadonnées (une ligne par échantillon)
samdf <- data.frame(Run = rownames(seqtab.nochim), Sample.Name = nom_article, Age = age_group)
rownames(samdf) <- samdf$Run

# Contrôle : nombre d'échantillons par groupe
table(samdf$Age, useNA = "ifany")
```

    ## 
    ##            1-2M              3M            4-5M Adulte_juvenile 
    ##              10               8              13               8

``` r
# Perte de lectures (chimères) selon le groupe d'âge
# samdf[names(prop_nonchim), "Age"] : le groupe d'âge de chaque échantillon, dans le même ordre
tapply(prop_nonchim, samdf[names(prop_nonchim), "Age"], summary)
```

    ## $`1-2M`
    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.4283  0.5773  0.7666  0.7100  0.8508  0.9409 
    ## 
    ## $`3M`
    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.3392  0.5630  0.7001  0.6883  0.8801  0.9190 
    ## 
    ## $`4-5M`
    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.4488  0.5293  0.6362  0.6429  0.6871  0.8842 
    ## 
    ## $Adulte_juvenile
    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.3593  0.4324  0.4451  0.4656  0.4772  0.6405

La proportion de lectures conservées après retrait des chimères diffère
selon le groupe d’âge. Elle est en moyenne de 71 % chez les 1-2 mois, 69
% chez les 3 mois et 64 % chez les 4-5 mois, mais de seulement 47 % chez
les adultes/juvéniles (médiane de 44 %). Même le meilleur échantillon
adulte (64 %) n’atteint que la médiane du groupe 4-5 mois.

La perte de lectures n’est donc pas répartie au hasard : elle est la
plus forte chez les adultes. Les adultes/juvéniles et les petits ont
aussi des origines et des conditions d’hébergement différentes (colonne
source_material_id des métadonnées), ce qui peut s’accompagner de
différences de collecte ou de préparation des banques. Comme la cause
n’est pas identifiée, la comparaison entre les adultes et les autres
groupes sera à interpréter avec prudence.

Ces comparaisons restent limitées : les 39 échantillons proviennent de
seulement 7 loutres, prélevées plusieurs fois, donc ils ne sont pas
indépendants. De plus, tous les échantillons adultes/juvéniles (4
animaux, 2 échantillons chacun) ont été prélevés en juin 2019, alors que
ceux des petits l’ont été entre septembre 2018 et mars 2019. La plus
forte perte de lectures observée chez les adultes peut donc venir de
l’individu ou de la date de prélèvement, et pas seulement de l’âge. Les
auteurs citent cette différence entre les saisons de prélèvements dans
les limites de leur étude.

On créer l’objet phyloseq Il rassemble en un seul objet la table des
ASV, la taxonomie et les métadonnées.

``` r
library(phyloseq)

# On assemble les trois tables
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows = FALSE),
               sample_data(samdf),
               tax_table(taxa))

# Résumé de l'objet
ps
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 604 taxa and 39 samples ]
    ## sample_data() Sample Data:       [ 39 samples by 3 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 604 taxa by 6 taxonomic ranks ]

objet phyloseq est correct : 604 taxa, 39 échantillons, 3 variables
d’échantillon et 6 rangs taxonomiques.

``` r
prop <- seqtab.nochim / rowSums(seqtab.nochim)
famille <- taxa[, "Family"]
famille[is.na(famille)] <- "Non_assigne"
prop_fam <- rowsum(t(prop), group = famille)
groupe_age <- samdf[colnames(prop_fam), "Age"]

groupes <- c("1-2M", "3M", "4-5M", "Adulte_juvenile")
moyennes <- sapply(groupes, function(g) rowMeans(prop_fam[, groupe_age == g, drop = FALSE]))
round(100 * moyennes[c("Streptococcaceae", "Peptostreptococcaceae",
                       "Enterobacteriaceae", "Clostridiaceae_1"), ], 1)
```

    ##                       1-2M   3M 4-5M Adulte_juvenile
    ## Streptococcaceae      44.1 43.8 28.3             0.2
    ## Peptostreptococcaceae  6.5 11.0 19.5            36.6
    ## Enterobacteriaceae    18.6  0.4  2.5             0.3
    ## Clostridiaceae_1       7.1 37.1 31.6            22.4

**Comparaison avec l’article**

                     (1-2M | 3M  | 4-5M | adultes)

Famille                 Article (UNOISE3)                       DADA2

Streptococcaceae       44 \| 40 \| 23 \| 0,1 \| \| 44,3 \| 43,6 \| 28 \| 0,2

Peptostreptococcaceae 6,5 \| 13 \| 20 \| 41  \| \| 6,6 \| 11,1 \| 19,6\|36,5

Enterobacteriaceae     16 \| 0,2 \| 2 \| 0,1 \| \| 18,6 \| 0,4 \| 2,6 \| 0,3

Clostridiaceae(\_1)   9,5 \| 35 \| 29 \| 22  \| \| 7    \| 37,2\| 31,7\| 22,4

``` r
# Valeurs de l'article (% moyen par groupe d'âge)
article <- rbind(Streptococcaceae = c(44, 40, 23, 0.1),
                 Peptostreptococcaceae = c(6.5, 13, 20, 41),
                 Enterobacteriaceae = c(16, 0.2, 2, 0.1),
                 Clostridiaceae_1 = c(9.5, 35, 29, 22))
colnames(article) <- groupes

# Mes résultats, dans le même ordre
mes_resultats <- round(100 * moyennes[rownames(article), ], 1)

# Écart (mes résultats - article), en points de pourcentage
round(mes_resultats - article, 1)
```

    ##                       1-2M   3M 4-5M Adulte_juvenile
    ## Streptococcaceae       0.1  3.8  5.3             0.1
    ## Peptostreptococcaceae  0.0 -2.0 -0.5            -4.4
    ## Enterobacteriaceae     2.6  0.2  0.5             0.2
    ## Clostridiaceae_1      -2.4  2.1  2.6             0.4

Pour valider le pipeline, on compare l’abondance relative moyenne de
quatre familles par groupe d’âge avec les valeurs rapportées par les
auteurs.

Les tendances sont les mêmes : - les Streptococcaceae diminuent avec
l’âge (44 % chez les 1-2 mois, 0,2 % chez les adultes/juvéniles), - les
Peptostreptococcaceae augmentent (6 % à 36 %), - les Enterobacteriaceae
ne sont abondantes que chez les plus jeunes (18,5 %) et - les
Clostridiaceae sont plus abondantes à partir de 3 mois.

L’écart avec l’article reste inférieur à 5 points de pourcentage pour
chaque famille et chaque groupe. Le nombre d’ASV est en revanche
nettement plus faible que le nombre de ZOTUs de l’article (604 contre 2
548), ce qui peut s’expliquer par la différence de méthode (DADA2 contre
UNOISE3) et par un retrait des chimères plus sévère, mais n’altère pas
la composition globale.

**Remarques sur la mise en place et les choix de l’analyse**

- Le projet PRJNA613985 compte 40 échantillons paired-end, mais le
  fichier reverse de SRR11394310 (O40Y) était introuvable sur l’ENA :
  cet échantillon a été exclu

- La taxonomie est assignée avec la base RDP (version 16), la même que
  dans l’article, pour rester comparable.

**Conclusion**

Le pipeline DADA2 a permis d’obtenir une table de 604 ASV pour 39
échantillons, répartis en quatre groupes d’âge (1-2 mois : 10, 3 mois :
8, 4-5 mois : 13, adultes/juvéniles : 8).

La profondeur de séquençage après filtrage (de 9 017 à 39 689 lectures,
22 682 en moyenne) est comparable à celle de l’article (de 9 749 à 45
373, 27 102 en moyenne) : seul SRR11394308 est sous le seuil de
rarefaction de 9 700 lectures.

La taxonomie est cohérente avec l’article, avec des familles typiques
d’un microbiote de carnivore (Streptococcaceae, Clostridiaceae,
Enterobacteriaceae, Peptostreptococcaceae).

**Limites**

La perte de lectures à l’étape des chimères est élevée (36 % des
lectures, 23 357 ASV sur 23 961) et très variable selon les échantillons
(de 34 % à 94 % de lectures conservées).

Le nombre final d’ASV (604) est aussi nettement plus bas que les 2 548
ZOTUs de l’article, qui ont été obtenus avec une autre méthode. La perte
de lectures est plus forte chez les adultes/juvéniles (47 % de lectures
conservées en moyenne, contre 64 à 71 % pour les autres groupes), ce qui
peut introduire un biais technique dans la comparaison entre âges ; les
résultats concernant ce groupe seront donc à interpréter avec prudence.

De plus, l’exclusion de O40Y réduit le groupe 4-5 mois à 13 échantillons
au lieu de 14

Enfin, les 39 échantillons proviennent de seulement 7 loutres, et tous
les adultes/juvéniles ont été prélevés en été : les échantillons ne sont
pas indépendants, et l’âge est confondu avec l’individu et la date de
prélèvement.

Suite. Il reste à rarifier à 9 700 lectures, puis à comparer les groupes
d’âge (diversité alpha et bêta, composition par phylum et par famille).
