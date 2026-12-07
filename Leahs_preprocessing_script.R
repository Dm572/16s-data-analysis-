### Load data into R, ensure you have downloaded all packages 

library(phyloseq)
library(ggplot2)
library(stringr)
library(decontam)
library(dplyr)
library(ape)
library(Biostrings)
library(tidyr)
library(vegan)

##Data was pre-processed in Qiime2,
#needs to be imported into Phyloseq, but first, on ALICE export 
#from qiime into phyloseq readable files:
#qiime tools export --input-path taxonomy.qza --output-path exported-tax
#qiime tools export --input-path rooted-tree.qza --output-path exported-tree
#qiime tools export --input-path rep-seqs-dada2.qza --output-path exported-seqs

# 1. Counts
otu <- read.delim("table.tsv", skip = 1, row.names = 1, check.names = FALSE)
otu <- as.matrix(otu)

# 2. Taxonomy
tax <- read.delim("taxonomy.tsv", row.names = 1)
tax_split <- separate(tax, Taxon,
                      into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"),
                      sep = ";\\s*", fill = "right")
taxm <- as.matrix(tax_split[, 1:7])

# 3. Build the phyloseq object
all_data <- phyloseq(
  otu_table(otu, taxa_are_rows = TRUE),
  tax_table(taxm),
  phy_tree(read.tree("tree.nwk")),
  refseq(readDNAStringSet("dna-sequences.fasta"))
)

# 4. Add sample metadata
map <- read.csv("sample_metadata.csv", na.strings = c("", "NA"))
map <- map[!is.na(map$sample.id) & map$sample.id != "", ]
rownames(map) <- map$sample.id
map$sample.id <- NULL

all_data

## All the data is now loaded into R as "all_data" 
#phyloseq-class experiment-level object
#otu_table()   OTU Table:         [ 2052 taxa and 35 samples ]
#tax_table()   Taxonomy Table:    [ 2052 taxa by 7 taxonomic ranks ]
#phy_tree()    Phylogenetic Tree: [ 2052 tips and 2048 internal nodes ]
#refseq()      DNAStringSet:      [ 2052 reference sequences ]

#Pre-processing 
#This looks at removing the Unidentified taxa, as well as renames the rank orders in the dataset. 
#Removing things that haven't been identified at the top ranks plus Cyanobacteria.



#Making a function: Change the OTU names

makeTaxLabel <- function(OTU, all_data) {
  OTU <- as.character(OTU) ##Turn taxa names into character 
  #View the otu id from qiime as a character 
  taxstrings <- as.character(tax_table(all_data)[OTU])
  empty_strings <- c("k__", "p__", "c__", "o__", "f__", "g__", "s__")
  tax_name <- NA #Making an empty list so you can fill it up later on
  tax_level <- length(taxstrings) #number of otus
  while (is.na(tax_name) | (tax_name %in% empty_strings)) {
    tax_name <- taxstrings[tax_level]
    tax_level <- tax_level - 1
  } #giving the highest rank name for each OTUm returning as a vector
  tax_name}

#Subsititute NA for the uncultured species/OTUs
tax_table(all_data) =gsub("s__uncultured_bacterium", 
                          as.character(NA), 
                          tax_table(all_data))
tax_table(all_data) =gsub("g__uncultured_bacterium",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("f__uncultured_bacterium",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("o__uncultured_organism",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("c__uncultured_bacterium",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("g__uncultured",
                          as.character(NA),
                          tax_table(all_data))                      
tax_table(all_data) =gsub("s__",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("s__uncultured",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("s__Subgroup",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("s__uncultured_organism",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("f__Family_XI_Incertae_Sedis",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("f__Family_XIII_Incertae_Sedis",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("f__Family_III_Incertae_Sedis",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("f__Family_Incertae_Sedis",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("g__Incertae_Sedis",
                          as.character(NA),
                          tax_table(all_data))
tax_table(all_data) =gsub("o__Order_II_Incertae_Sedis",
                          as.character(NA),
                          tax_table(all_data))


#Rename rank names, add the numbers to each of the taxa (ordering them) 

mynames = NULL
for (i in 1:length(taxa_names(all_data))){
  mynames <- rbind(mynames, c(makeTaxLabel(taxa_names(all_data)[i],all_data)))
} #binds to the tax table the OTU ids
mynames = gsub("s__", "", mynames)
mynames = gsub("g__", "", mynames)
mynames = gsub("f__", "", mynames)
mynames = gsub("o__", "", mynames)
mynames = gsub("c__", "", mynames)
mynames = gsub("p__", "", mynames)
OTUID = str_c(mynames[,1],"_",seq(1,length(taxa_names(all_data)),by=1))
tax_table(all_data) <- cbind(tax_table(all_data), mynames=OTUID)

Seq_name<-taxa_names(all_data)
tax_table(all_data)<-cbind(tax_table(all_data), Seq_name)
tax_table(all_data)[,9]
colnames(tax_table(all_data)) = c("Kingdom",
                                  "Phylum",
                                  "Class",
                                  "Order",
                                  "Family",
                                  "Genus",
                                  "Species",
                                  "OTUID", "Seq_name")

#rank_names(all_data) #renaming all the rank names

tax_table(all_data) <- gsub("k__", "", tax_table(all_data))
tax_table(all_data) <- gsub("p__", "", tax_table(all_data))
tax_table(all_data) <- gsub("c__", "", tax_table(all_data))
tax_table(all_data) <- gsub("o__", "", tax_table(all_data))
tax_table(all_data) <- gsub("f__", "", tax_table(all_data))
tax_table(all_data) <- gsub("g__", "", tax_table(all_data))
tax_table(all_data) <- gsub("s__", "", tax_table(all_data))

taxa_names(all_data) <- tax_table(all_data)[,8]

### There are 3 possible ways to decontaminate
#1 = with extraction controls 
#2 = with qPCR data
#3 = With both.

#I will run all 3 as tests to identify how they look. 


### I need to check the data, different sequencign companies 
#give different assignments, i.e unassigned, unclassified etc 
#1. Remove the unassigned/unclassified Kingdom Ranks and Archaea
#Also remove the chloroplast and mitochondria

summary(tax_table(all_data)[,1])
#Removed unassigned seqs @ kingdom level
all_data = subset_taxa(all_data, Kingdom !="k__Archaea")
all_data = subset_taxa(all_data, Kingdom !="Unassigned")

#Remove the chloroplast
#all_data = subset_taxa(all_data, Phylum !="Cyanobacteriota")
##all_data<-subset_taxa(all_data, Family!="Mitochondria" )#

summary(tax_table(all_data)[,3], maxsum = 50)

### I am skipping step 2, in Leahs samples, there is a filter to remove less than 20 reads, 
#this is for a huge dataset and not appropriate for mine 
#Figure this out 
 
## This is attaching metadata to all_data for the qPCR so it can then later 
#decontaminate
map <- read.csv("sample_metadata.csv", na.strings = c("", "NA"))
map <- map[!is.na(map$sample.id) & map$sample.id != "", ]
rownames(map) <- map$sample.id
map$sample.id <- NULL

sample_data(all_data) <- sample_data(map)

#3. Use qPCR data to identify contaminant OTUs 

sample_data(all_data)$qPCRCN[is.na(sample_data(all_data)$qPCRCN)] <- 0
sample_data(all_data)$bacterial_load<-sample_data(all_data)$qPCRCN
sample_data(all_data)$bacterial_load<-as.numeric(as.character(sample_data(all_data)$bacterial_load))

identify_contaminant_otus <- function(physeq,
                                      rho_cutoff = 1,
                                      tax_rank_levels_n = 9,
                                      pval = 0.05,
                                      qpcr_header_name = "bacterial_load",
                                      correction_method = "hochberg") {
  
  n <- dim(otu_table(physeq))[1]
  otu_cors <- data.frame(otu_name = row.names(otu_table(physeq)),
                         otu_sequences_number = as.vector(taxa_sums(physeq)),
                         pvalue = rep(0, n),
                         corrected_p.value = rep(0, n),
                         spearmans_rho = rep(0, n),
                         Family  = as.character(tax_table(physeq)[, tax_rank_levels_n - 4]),
                         Genus   = as.character(tax_table(physeq)[, tax_rank_levels_n - 3]),
                         Species = as.character(tax_table(physeq)[, tax_rank_levels_n - 2]))
  
  load <- as.vector(sample_data(physeq)[[qpcr_header_name]])
  
  for (i in 1:n) {
    temp <- cor.test(as.vector(otu_table(physeq)[i, ]), load,
                     method = "spearman", exact = FALSE)
    otu_cors[i, 3] <- temp$p.value
    otu_cors[i, 5] <- temp$estimate
    if (i %% 100 == 0) print(paste("Correlating OTU", i, "of", n))
  }
  
  print("correcting P.values")
  otu_cors$corrected_p.value <- p.adjust(otu_cors[, 3], correction_method)
  
  print("Generating Results Table")
  otu_output <- subset(otu_cors, corrected_p.value <= pval)
  otu_output <- subset(otu_output, spearmans_rho <= rho_cutoff)
  otu_output <- otu_output[order(otu_output$spearmans_rho), ]
  
  return(otu_output)
}

# ID contaminants  
potential_contaminants <- identify_contaminant_otus(all_data, rho_cutoff = -0.2, pval= 0.05)
potential_contaminants

potential_contaminants1 <- identify_contaminant_otus(all_data, rho_cutoff = -0.4, pval= 0.05)
potential_contaminants1

summary(sample_data(all_data))
 
#genotype      treatment    replicate           group   
#Length   :35   Length   :35   Min.   :1.000   Length   :35  
#N.unique : 7   N.unique : 4   1st Qu.:1.000   N.unique :12  
#N.blank  : 0   N.blank  : 0   Median :2.000   N.blank  : 0  
#Min.nchar: 5   Min.nchar: 5   Mean   :1.971   Min.nchar:13  
#Max.nchar:17   Max.nchar:17   3rd Qu.:3.000   Max.nchar:21  
#Max.   :3.000                 

#sample_type Extraction_batch  Extraction_date
#Length   :35   Min.   :1.000    Length   :35    
#N.unique : 4   1st Qu.:1.000    N.unique : 2    
#N.blank  : 0   Median :1.000    N.blank  : 0    
#Min.nchar: 5   Mean   :1.486    Min.nchar:10    
#Max.nchar: 7   3rd Qu.:2.000    Max.nchar:10    
#Max.   :2.000                    

#Extraction__method Kit_lotnumber      Qubit..ng.in.54uL.
#Length   :35       Min.   :1.84e+08   Length   :35      
#N.unique : 1       1st Qu.:1.84e+08   N.unique :33      
#N.blank  : 0       Median :1.84e+08   N.blank  : 0      
#Min.nchar:22       Mean   :1.84e+08   Min.nchar: 3      
#Max.nchar:22       3rd Qu.:1.84e+08   Max.nchar: 8      
#Max.   :1.84e+08   NAs      : 1      

#qPCRCt            qPCRCN   Log10qPCRCopy  
#Min.   :16.80   Length   :35   Min.   :3.111  
#1st Qu.:28.92   N.unique :35   1st Qu.:3.188  
#Median :29.13   N.blank  : 0   Median :3.240  
#Mean   :27.98   Min.nchar: 7   Mean   :3.518  
#3rd Qu.:29.34   Max.nchar:12   3rd Qu.:3.290  
#Max.   :29.66                  Max.   :6.222  

#bacterial_load 
#Min.   : 1291  
#1st Qu.: 1533  
#Median : 1621  
#Mean   : 2803  
#3rd Qu.: 1873  
#Max.   :36033  
#NAs    :3       
  
### Remove contaminants ###

# OTUs flagged by the qPCR correlation (rho <= -0.2, corrected p <= 0.05)
nrow(potential_contaminants)
#0
head(potential_contaminants)
#0

# remove them from all_data
tremove <- potential_contaminants$otu_name

all_working <- prune_taxa(!taxa_names(all_data) %in% tremove, all_data)

ntaxa(all_data)      # before
# 2052
ntaxa(all_working)   # after
#[1] 2052
#all_working
#phyloseq-class experiment-level object
#otu_table()   OTU Table:         [ 2052 taxa and 35 samples ]
#tax_table()   Taxonomy Table:    [ 2052 taxa by 9 taxonomic ranks ]
#sample_data() Sample Data:       [ 35 samples by 14 sample variables ]
#phy_tree()    Phylogenetic Tree: [ 2052 tips and 2048 internal nodes ]
#refseq()      DNAStringSet:      [ 2052 reference sequences ] 

## running with samples only as pupae is much more copies  
samples_only <- subset_samples(all_data, sample_type == "sample")
potential_contaminants <- identify_contaminant_otus(samples_only, rho_cutoff = -0.2, pval = 0.05)  
  
nrow(potential_contaminants)
#0
head(potential_contaminants)
#0

#4.Decontam  
#Use decontam to check if there are any other OTUs considered to be contaminants- Frequency
  
as.numeric(as.character(sample_data(all_working)$bacterial_load))
sample_data(all_working)$bacterial_load[sample_data(all_working)$bacterial_load==0] <- 0.1
sample_data(all_working)$bacterial_load[is.na(sample_data(all_working)$bacterial_load)]<-0.1

contamdf.freq1 <- isContaminant(all_working, method="frequency", conc="bacterial_load", threshold = 0.1)
head(contamdf.freq1)

table(contamdf.freq1$contaminant) #6 contaminants - TRUE, 2046 false
which(contamdf.freq1$contaminant)
#[1]  711  918  978 1040 1308 1729 

plot_frequency(all_working, taxa_names(all_working)[c(which(contamdf.freq1$contaminant))], conc="bacterial_load") + 
  xlab("DNA Concentration")

subset(contamdf.freq1, contaminant ==TRUE)  
  
#freq prev     p.freq p.prev          p contaminant
#Propionibacteriaceae_711   2.964402e-04    5 0.03646545     NA 0.03646545        TRUE
#Bifidobacterium_388775_918 1.890138e-05    3 0.03369037     NA 0.03369037        TRUE
#Austwickia_978             2.893999e-05    4 0.03057497     NA 0.03057497        TRUE
#UBA2999_1040               1.821263e-05    2 0.02412636     NA 0.02412636        TRUE
#Eubacterium_R_1308         2.349498e-05    3 0.08082234     NA 0.08082234        TRUE
#Methylobacterium_1729      6.540465e-05    2 0.08835650     NA 0.08835650        TRUE  
  
#In order to explore the data further the prevalence method was explored. 
# Mark the control samples as "negatives" (TRUE = control, FALSE = real sample)
sample_data(all_working)$Negative <- sample_data(all_working)$sample_type == "control"

# No mock community or other controls to drop, so just use all_working
all_neg <- all_working
table(sample_data(all_neg)$Negative)    # should show 30 FALSE and 5 TRUE

# Prevalence method
contamdf.prev <- isContaminant(all_neg, method = "prevalence",
                               neg = "Negative", threshold = 0.1)
table(contamdf.prev$contaminant)
#FALSE  TRUE 
#1912   140 

which(contamdf.prev$contaminant)

# [1]   66   70   71   76   79   80   86   87   88  111  141  156  212  251  298  331  335  339  340
#[20]  343  346  348  360  361  363  377  381  385  386  387  389  395  402  406  410  414  415  417
#[39]  421  425  428  432  435  436  443  536  547  623  654  662  746  760  771  777  806  838  874
#[58]  878  904  919  956  968 1012 1162 1252 1279 1280 1281 1284 1291 1292 1296 1302 1305 1310 1311
#[77] 1316 1317 1318 1326 1330 1335 1341 1343 1344 1347 1350 1361 1364 1366 1382 1383 1384 1385 1386
#[96] 1390 1392 1393 1394 1397 1398 1402 1403 1405 1406 1407 1408 1409 1419 1420 1431 1432 1449 1460
#[115] 1462 1477 1478 1479 1482 1488 1490 1494 1522 1527 1531 1540 1566 1570 1577 1585 1601 1615 1729
#[134] 1754 1769 1820 1845 1971 1979 1985

plot_frequency(all_neg,
               taxa_names(all_neg)[which(contamdf.prev$contaminant)],
               conc = "bacterial_load") +
  xlab("DNA Concentration")

subset(contamdf.prev, contaminant == TRUE)

## Using the prevalence method in decontam, with a threshold of 0.1, 140 contaminants were identified
#These OTUs were significantly more prevalent in negative controls.

#These will be removed:
tremove <- potential_contaminants$otu_name

all_working <- prune_taxa(!taxa_names(all_data) %in% tremove, all_data)

ntaxa(all_data)      # before
#2052
ntaxa(all_working)   # after
#2052

#This hasn't worked? Trying something else
all_data <- data.frame(subset(contamdf.prev, contaminant == TRUE))
all_data$ID <- row.names(all_data)
dremove <- as.factor(all_data$ID)
data_working <- all_working

for(OTU in dremove){ 
  print(length(taxa_names(data_working)))
  data_working <- subset_taxa(data_working, OTUID != OTU)
} 
all_working<-data_working

### All working can now be used for all further analysis. 

## Removing extraction controls and negative controls (pupae)
# as not super relevant for now - Pupae 
# may be relevant later:

all_working <- prune_samples(
  sample_data(all_working)$sample_type != "Extraction control" &
    sample_data(all_working)$sample_type != "Negative",
  all_working
)


# Make a new object with just the taxon abundances, sorted by most abundant
taxon_abund.pa = sort(taxa_sums(all_working))
taxon_abund.pa = as.data.frame(taxon_abund.pa)
taxon_abund.pa = as.data.frame(cbind(rownames(taxon_abund.pa), 
                                     taxon_abund.pa$taxon_abund.pa))
taxon_abund.pa$V2 = as.numeric(as.character(taxon_abund.pa$V2))

#Rename the column names
colnames(taxon_abund.pa)[1] = "OTU"
colnames(taxon_abund.pa)[2] = "Abundance"

#Make a column for prevelance
all_working.pa = all_working
otu_table(all_working.pa)[otu_table(all_working.pa)>0] <- 1


## Make a new object with just the taxon abundances, sorted by most abundant
taxon_abund1.pa = sort(taxa_sums(all_working.pa))
taxon_abund1.pa = as.data.frame(taxon_abund1.pa)
taxon_abund1.pa = as.data.frame(cbind(rownames(taxon_abund1.pa), 
                                      taxon_abund1.pa$taxon_abund1.pa))
taxon_abund1.pa$V2 = as.numeric(as.character(taxon_abund1.pa$V2))

#Add the Prevelance column
colnames(all_working)[3] = "prevalence"

#OTU Abundance
#2  Pedobacter_B_887417_55         1
#1     Sphingobacterium_44         1
#3 Bacteroides_H_857956_68         1
#4 Bacteroides_H_857956_73         1
#5 Bacteroides_H_857956_92         1
#6           Prevotella_95         1

##Recalculating total abundance 
otu <- as(otu_table(all_working), "matrix")

if (taxa_are_rows(all_working)) {
  abundance <- rowSums(otu)
} else {
  abundance <- colSums(otu)
}

taxon_abund.pa <- data.frame(
  OTU = names(abundance),
  Abundance = as.numeric(abundance)
)

taxon_abund.pa <- taxon_abund.pa[
  order(taxon_abund.pa$Abundance, decreasing = TRUE), 
]

##Calculating prevalence separately
all_working.pa <- all_working

otu_table(all_working.pa)[otu_table(all_working.pa) > 0] <- 1

otu <- as(otu_table(all_working.pa), "matrix")

if (taxa_are_rows(all_working.pa)) {
  prevalence <- rowSums(otu)
} else {
  prevalence <- colSums(otu)
}

taxon_abund.pa$Prevalence <- prevalence[
  match(taxon_abund.pa$OTU, names(prevalence))
]
#                           OTU Abundance Prevalence
#1007        Brevundimonas_1070    271803         35
#1561      Brucella_498865_1693     67707         33
#1541         Rhizobiaceae_1673     23617         30
#1650 Sphingobium_A_485959_1785     65158         35
#652          Cutibacterium_702     19350         17
#654          Cutibacterium_704     16678         34

#make another variable that is the percentage of the prevalence across 
#the samples and bind it together with the file, 
#so this dataframe has 3 variables. 
#this shows the percentage of samples in which the particular OTU is found

# Calculate percentage prevalence across all samples
Percent_Prevalence <- (taxon_abund.pa$Prevalence / nsamples(all_working)) * 100

# Bind percentage prevalence to the dataframe
taxon_abund.pa2 <- cbind(taxon_abund.pa, Percent_Prevalence)

# Convert columns to numeric
taxon_abund.pa2$Prevalence <- as.numeric(taxon_abund.pa2$Prevalence)

taxon_abund.pa2$Percent_Prevalence <- as.numeric(
  taxon_abund.pa2$Percent_Prevalence
)

# View the results
head(taxon_abund.pa2)

# Round percentages to 2 decimal places
taxon_abund.pa2[, "Percent_Prevalence"] <- format(
  round(taxon_abund.pa2[, "Percent_Prevalence"], 2),
  nsmall = 2
)

# Export dataframe as a CSV file
write.csv(taxon_abund.pa2, "taxon_abund.pa2.csv", row.names = FALSE)

#Plot them 
#This includes a function to sort, otherwise they will come out in the order 
#of the factor levels
ggplot(topbugs, aes(x = Abundance, y = reorder(OTU, Abundance))) +
  geom_point(aes(size = Percent_Prevelance,colour = Percent_Prevelance)) +   
  scale_colour_gradient(low="black", high="red")+  
  scale_fill_discrete(name="Prevelance") +  
  scale_size(range=c(1,6)) +  
  guides(color=guide_legend(), size = guide_legend()) +  
  xlab("Abundance") +   
  ggtitle("Most Common OTUs")+  
  scale_x_log10()+  
  theme(axis.title.y = element_blank()) 

## Check abundance range 
summary(taxon_abund.pa2$Abundance)
#  Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#1.0      3.0      9.0    392.5     51.0 271803.0 
max(taxon_abund.pa2$Abundance)
#1] 271803
head(taxon_abund.pa2, 20)

#Check how many OTUs would be retained
sapply(c(10, 50, 100, 500, 1000),
       function(x) sum(taxon_abund.pa2$Abundance > x))
#[1] 889 479 321 102  56

##Based on this, going to test with 50 reads, which would leave
#479 OTUs

# Select OTUs with more than ____ reads
topbugs <- subset(taxon_abund.pa2, Abundance > 5000)

# Select OTUs with ____ reads or fewer
otherbugs <- subset(taxon_abund.pa2, Abundance <= 5000)

# Calculate total abundance of other OTUs
sum(otherbugs$Abundance)
# [1] 72792

# Calculate total abundance of all OTUs
sum(taxon_abund.pa2$Abundance)
#[1] 750390

# Calculate number of OTUs grouped as Other
number_other <- nrow(otherbugs)

# Calculate total abundance of Other OTUs
other_abundance <- sum(otherbugs$Abundance)

# Create a new row for Other OTUs
other_row <- data.frame(
  OTU = paste(number_other, "Other OTUs"),
  Abundance = other_abundance,
  Prevalence = NA,
  Percent_Prevalence = NA
)

# Add Other OTUs to the topbugs dataframe
topbugs <- rbind(topbugs, other_row)


# Check dimensions and results
dim(topbugs) #[1] 103   4
head(topbugs)
tail(topbugs)

# Check total abundance is retained
sum(topbugs$Abundance) #750390
sum(taxon_abund.pa2$Abundance) #750390

# Export final dataframe
write.csv(topbugs, "topbugs.csv", row.names = FALSE)

#Plot them 
#This includes a function to sort, otherwise they will come out in the order 
#of the factor levels
topbugs$Percent_Prevalence <- as.numeric(
  as.character(topbugs$Percent_Prevalence)
)

ggplot(topbugs, aes(x = Abundance, y = reorder(OTU, Abundance))) +
  geom_point(aes(size = Percent_Prevalence,
                 colour = Percent_Prevalence)) +
  scale_colour_gradient(low = "black", high = "red") +
  scale_size(range = c(1, 6)) +
  guides(colour = guide_legend(),
         size = guide_legend()) +
  xlab("Abundance") +
  ggtitle("Most Common OTUs") +
  scale_x_log10() +
  theme(axis.title.y = element_blank())

 ##Rarefy ####
#rarefy
#samples with less than 1000 reads were removed from further analysis 
# Check the minimum number of reads per sample
# Remove samples with fewer than 1000 reads
all_work1 <- prune_samples(
  sample_sums(all_working) >= 1000,
  all_working
)

# Check how many samples remain
nsamples(all_work1)
#34

# Check the new minimum sequencing depth
min(sample_sums(all_work1))
#3853

# Rarefy the dataset
all_rare <- rarefy_even_depth(
  all_work1,
  sample.size = min(sample_sums(all_work1)),
  rngseed = 2384,
  replace = FALSE
)

# Check rarefaction worked
summary(sample_sums(all_rare))

##Rarefaction curve##
# Extract OTU table
otu <- as(otu_table(all_working), "matrix")

# Ensure samples are rows and OTUs are columns
if (taxa_are_rows(all_working)) {
  otu <- t(otu)
}
rarecurve(
  otu,
  step = 1000,
  label = FALSE,
  xlab = "Sequencing depth (number of reads)",
  ylab = "Number of observed OTUs",
  main = "Rarefaction curves"
)


###Stacked barplot of all data
plot_ordered_bar_x_order<-function (physeq, x = "Sample", 
                                    y = "Abundance", 
                                    fill = NULL, 
                                    leg_size = 0.5,
                                    title = NULL, facet_grid = NULL, order.var = NULL,pad_with_other = TRUE, rarefaction_level = NULL, bar_width = 0, bar_line_col = "black", line_weight = 0.2) 
{
  
  if(pad_with_other == TRUE & is.null(rarefaction_level)){
    warning("Initial Rarefaction level needed to calculate Other bar")
  }
  
  require(ggplot2)
  require(phyloseq)
  require(plyr)
  require(grid)
  bb <- psmelt(physeq)
  bb <- within(bb, Sample <- factor(Sample, levels =unique(bb[order(eval(parse(text=paste("bb$", order.var, sep = "")))),]$Sample)))
  other <- data.frame(Sample = aggregate(bb$Abundance, by=list(bb$Sample), FUN=sum)[,1], 
                      Other = rarefaction_level- aggregate(bb$Abundance, by=list(bb$Sample), FUN=sum)[,2])
  
  
  bdf <-data.frame(matrix(NA, ncol = ncol(bb), nrow=nrow(other)))
  colnames(bdf) <- colnames(bb)
  bdf$Sample <- other$Sample
  bdf$Abundance <- other$Other
  bdf$Genus <- "Other"
  bb <- rbind(bb, bdf)
  
  
  samp_names <- aggregate(bb$Abundance, by=list(bb$Sample), FUN=sum)[,1]
  .e <- environment()
  bb[,fill]<- factor(bb[,fill], rev(sort(unique(bb[,fill])))) #fill to genus
  
  
  bb<- bb[order(bb[,fill]),] # genus to fill
  p = ggplot(bb, aes_string(x = x, y = y, 
                            fill = fill), 
             environment = .e, ordered = FALSE)
  
  
  p = p +geom_bar(stat = "identity", 
                  position = "stack", 
                  color = bar_line_col, size = line_weight ) 
  
  p = p + theme(axis.text.x = element_text(angle = -90, hjust = 0))
  
  p = p + guides(fill = guide_legend(override.aes = list(colour = NULL), reverse=TRUE)) + theme(legend.key = element_rect(colour = "black")) 
  
  p = p + theme(legend.key.size = unit(leg_size, "cm"))
  
  if (!is.null(facet_grid)) {
    p <- p + facet_grid(~facet_grid)
  }
  
  if (!is.null(title)) {
    p <- p + ggtitle(title)
  }
  return(p)
}
## Generating a colour palette 
#First of all get all the taxa you want a colour for
# Here I want the genera that correspond to the top 20 otus

library(RColorBrewer)

# Top 50 most abundant OTUs
top_50 <- prune_taxa(
  names(sort(taxa_sums(all_rare), decreasing = TRUE)[1:50]),
  all_rare
)

# Remove "g__" prefix from genus names
tax_table(top_50) <- gsub("g__", "", tax_table(top_50))

# Genus names (6th column), unclassified ones labelled
genera <- as.character(tax_table(top_50)[, 6])
genera[is.na(genera) | genera == ""] <- "Unclassified"
genera <- unique(genera)
length(genera)     # 23
genera

# Palette with enough colours for every genus
custom_pal <- colorRampPalette(brewer.pal(12, "Paired"))(length(genera))
my_pal <- setNames(custom_pal, genera)
my_pal["Unclassified"] <- "grey70"     # optional: grey for unclassified

p <- plot_bar(top_50, fill = "Genus") +
  scale_fill_manual(values = my_pal)
p

library(vegan)

# Samples as rows, OTUs as columns
all_otu <- as(otu_table(all_rare), "matrix")
if (taxa_are_rows(all_rare)) all_otu <- t(all_otu)

# Bray-Curtis distances and hierarchical clustering
all_dist <- vegdist(all_otu, method = "bray")
all_hc   <- hclust(all_dist)

##Clustering by treatment 
library(dendextend)     

dend <- as.dendrogram(all_hc)
trt  <- as.character(data.frame(sample_data(all_rare))[labels(dend), "treatment"])

cols <- c(Control = "steelblue", Glyphosate = "firebrick",
          Pupae = "grey40", ExtractionControl = "black")
labels_colors(dend) <- cols[trt]
plot(dend, main = "Bray-Curtis clustering by treatment")
plot(all_hc, hang = -1, cex = 0.7,
     main = "Bray-Curtis clustering of samples")


library(ggdendro)
library(grid)

# Position of each sample along the dendrogram (1 = leftmost leaf)
hclust_plot_order <- data.frame(
  plot_order = match(all_hc$labels, all_hc$labels[all_hc$order]),
  row.names  = all_hc$labels
)

# Attach it to the sample data, matching by sample name
sample_data(all_rare)$plot_order <-
  hclust_plot_order[sample_names(all_rare), "plot_order"]

# Dendrogram plot
dend <- as.dendrogram(all_hc) %>% set("branches_lwd", .2)
gg_dend <- as.ggdend(dend)

pa1 <- ggplot(gg_dend, labels = FALSE) +
  theme(plot.margin = unit(c(0, -0.48, -0.8, -0.48), "cm"))
pa1

# Top 20 most abundant OTUs
top20_otus <- names(sort(taxa_sums(all_rare), decreasing = TRUE)[1:20])
top20 <- prune_taxa(top20_otus, all_rare)

# Clean genus names, and label unclassified ones to match the palette
tax_table(top20) <- gsub("g__", "", tax_table(top20))
tax_table(top20)[is.na(tax_table(top20)[, "Genus"]), "Genus"] <- "Unclassified"

tax_table(top20)
sample_sums(top20)

# Palette needs an "Other" colour for the padding bar
my_pal["Other"] <- "grey85"

pa2 <- plot_ordered_bar_x_order(top20,
                                fill = "Genus",
                                order.var = "plot_order",
                                rarefaction_level = unique(sample_sums(all_rare))) +
  theme(axis.title.x = element_blank()) +
  theme(axis.text.y = element_blank()) +
  scale_y_continuous(expand = c(0, 0)) +
  theme(axis.title.y = element_text(size = 6, face = "bold"),
        axis.text.x = element_blank(),
        axis.ticks.y = element_blank()) +
  theme(legend.title = element_text(size = 6, face = "bold")) +
  theme(legend.text = element_text(size = 6)) +
  theme(legend.key.size = unit(0.3, "cm")) +
  scale_fill_manual(values = my_pal, na.value = "grey")
pa2
