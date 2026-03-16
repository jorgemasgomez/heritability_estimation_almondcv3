
# Load libraries
library(asreml)
library(AGHmatrix)
library(ASRgenomics)
library(stringr)
library(dplyr)
library(magick)
###### Load #######
# Load Phenotypes
clonal <- read.csv("phenotype_combined_observed_predicted_weights.txt", header = TRUE, sep = "\t", na.strings = c(""))
clonal$EntryID <- as.factor(clonal$EntryID)
clonal$MotherID <- as.factor(clonal$MotherID)
clonal$FatherID <- as.factor(clonal$FatherID)
clonal$FamID <- as.factor(clonal$FamID)
clonal$Location <- as.factor(clonal$Location)
clonal$Year <- as.factor(clonal$Year)

# Check traits 
traits <- c("Betasitosterol", "C_16", "C_18", "C_18_1",
            "Cholesterol", "Fats",
            "Fiber", "Protein", "Stigmasterol",
            "Sucrose", "Total_Sterols")

clonal <- clonal %>%
  mutate(across(all_of(traits), as.numeric))

# Check weight traits 
wtss <- c("WT_Betasitosterol", "WT_C_16", "WT_C_18", "WT_C_18_1",
            "WT_Cholesterol", "WT_Fats",
            "WT_Fiber", "WT_Protein", "WT_Stigmasterol",
            "WT_Sucrose", "WT_Total_Sterols")

clonal <- clonal %>%
  mutate(across(all_of(wtss), as.numeric))


# Checks structure dataset
str(clonal)

head(clonal)

tt <- clonal %>% group_by(FamID, MotherID, FatherID) %>% summarize(count=n())

head(tt, 20)


hist(clonal$Fats)



# Load Pedigree
pedind <- read.csv("pedigree.txt", header=TRUE, sep = "\t")

pedind$Data <- ifelse(pedind$Offspring %in% clonal$EntryID, 1, 0)




###### Create A matrix #######
Am <- AGHmatrix::Amatrix(data = pedind[,1:3])
Am_filter <- Am[pedind$Data==1, pedind$Data==1]
graphics.off()
kk <- ASRgenomics::kinship.heatmap(K = Am_filter, dendrogram = TRUE)

# Calculate inverse

ainv <- asreml::ainverse(pedind)
head(ainv,10)
clonal$EntryAdd <- clonal$EntryID

###### Create G matrix #######

hapmap <- read.table("myG_2.txt", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)

# Format genotype
hapmap_to_numeric <- function(hapmap_data) {
  # Extraer IDs de individuos
  geno <- hapmap_data[, -(1:11)]  # Asumiendo las 11 primeras columnas son metadatos HapMap estándar
  markers <- hapmap_data$rs # o .`rs#` o SNP ID
  
  # Definir función de codificación
  encode_genotype <- function(gt, major, minor) {
    if (gt %in% c("NN", "N", "--", "00", "NA")) return(-9)
    if (gt == paste0(major, major)) return(0)
    if (gt == paste0(major, minor) || gt == paste0(minor, major)) return(1)
    if (gt == paste0(minor, minor)) return(2)
    return(-9)  # en caso de genotipos no estándar
  }
  
  # Inferir alelos y codificar
  geno_numeric <- matrix(nrow = nrow(geno), ncol = ncol(geno))
  rownames(geno_numeric) <- markers
  colnames(geno_numeric) <- colnames(geno)
  
  for (i in 1:nrow(hapmap_data)) {
    alleles <- unlist(strsplit(hapmap_data$alleles[i], split = "/|:"))
    major <- alleles[1]
    minor <- alleles[2]
    geno_numeric[i, ] <- sapply(geno[i, ], encode_genotype, major = major, minor = minor)
  }
  
  return(as.data.frame(geno_numeric))
}

genotype_numeric <- hapmap_to_numeric(hapmap)

genotype_numeric_t <- t(genotype_numeric)

# SNP Filtering
M_filter <- qc.filtering(M=genotype_numeric_t, marker.callrate = 0.2, ind.callrate = 0.2,
             maf = 0.05, na.string="-9", plots = TRUE)


G <- G.matrix(M=M_filter$M.clean, na.string=NA, 
                          method="VanRaden")$G

check_G <- kinship.diagnostics(K=G, diagonal.thr.small = 0.6,
                               diagonal.thr.large = 1.6,
                               duplicate.thr = 0.98)

G2A <- match.G2A(A=Am,G=G, clean = TRUE, ord = TRUE,
                 mism = TRUE, RMdiff = TRUE)
ls(G2A)
dim(G2A$Aclean)
dim(G2A$Gclean)
# Example 
G2A$Aclean[50:55,50:55]
G2A$Gclean[50:55,50:55]

# Comparison G vs A matrix
G2A$plotG2A
head(G2A$RM)


# Align matrix

G_align <- G.tuneup(G=G2A$Gclean, A=G2A$Aclean, align = TRUE)$Gb
G2A$Gclean[50:55,50:55]
G_align[50:55,50:55]

Ga2A <- match.G2A(A=Am,G=G_align, clean = TRUE, ord = TRUE,
                 mism = TRUE, RMdiff = TRUE)

Ga2A$plotG2A
dim(G_align)
kk <- ASRgenomics::kinship.heatmap(K = G_align, dendrogram = TRUE)

# Obtain inverse sparse 

Ginv.sparse <- G.inverse(G_align, sparseform = TRUE)$Ginv

# Filter phenotype dataset only genotyped individuals
clonal$EntryAdd <- clonal$EntryID
pheno.G <- match.kinship2pheno(K=G_align, pheno.data = clonal,indiv = "EntryAdd",clean = FALSE,mism = TRUE)
pheno.subset <- clonal[pheno.G$matchesP,]

# Create Ginverse

Ginv <- G.inverse(G_align, sparseform = FALSE)$Ginv
dim(Ginv)

###### Create H matrix #######


Hinv.sparse <- H.inverse(A=Am, G=Ginv,
                         lambda=0.9, sparseform = TRUE)

H <- H.matrix(A=Am, Ginv=Ginv, lambda = 0.9,
              sparseform = FALSE)

Am[50:55,50:55]
H[50:55,50:55]

clonal$EntryAdd <- clonal$EntryID
check_H <- kinship.diagnostics(K=H, diagonal.thr.small = 0.6,
                               diagonal.thr.large = 1.6,
                               duplicate.thr = 0.98,
                               sample.plot = 1)

kk <- ASRgenomics::kinship.heatmap(K = H, dendrogram = TRUE)




###  FOR ALL TRAITS #####
# Activate weights if you want to use it
traits <- c(
  'Fiber', 'Protein', 'Fats', 'Sucrose', 'C_16', 'C_18_1', 'C_18',
  'Cholesterol', 'Stigmasterol', 'Betasitosterol', 'Total_Sterols'

)

nice_labels <- c(
  'Fiber', 'Protein', 'Fats', 'Sucrose', 'C-16', 'C-18/1', 'C-18',
  'Cholesterol', 'Stigmasterol', 'Betasitosterol',  'Total Sterols'
)

clonal$EntryAdd <- clonal$EntryID

# Create folder
if (!dir.exists("plots")) dir.create("plots")

# Dataframe para almacenar todos los h2
h2_results <- data.frame(
  Trait = character(),
  h2_BLUP = numeric(), SE_BLUP = numeric(),
  h2_GBLUP = numeric(), SE_GBLUP = numeric(),
  h2_ssGBLUP = numeric(), SE_ssGBLUP = numeric(),
  stringsAsFactors = FALSE
)

for (trait in traits) {
  cat("Processing trait:", trait, "\n")
  
  
  formula_fixed <- as.formula(paste0(trait, " ~ Location + Year"))
  print(formula_fixed)
  # wt_col <- paste0("WT_", trait)
  # w_vector_clonal <- clonal[[wt_col]]
  # w_vector_subset <- pheno.subset[[wt_col]]
  # print(wt)

  
  # Modelos
  BLUP <- asreml(
    fixed = formula_fixed,
    random = ~ vm(EntryAdd, ainv),
    residual = ~ idv(units),
    na.action = na.method(y = "include"),
    workspace = 1e7,
    # weights = w_vector_clonal,
    data = clonal
    
  )
  
  GBLUP <- asreml(
    fixed = formula_fixed,
    random = ~ vm(EntryAdd, Ginv.sparse),
    residual = ~ idv(units),
    na.action = na.method(y = "include"),
    workspace = 1e7,
    # weights = w_vector_subset,
    data = pheno.subset
    
  )
  
  ssGBLUP <- asreml(
    fixed = formula_fixed,
    random = ~ vm(EntryAdd, Hinv.sparse),
    residual = ~ idv(units),
    na.action = na.method(y = "include"),
    workspace = 1e7,
    # weights = w_vector_clonal,
    data = clonal
    
  )
  
  # Results
  h2_BLUP     <- vpredict(BLUP, h2 ~ V1 / (V1 + V2))
  h2_GBLUP    <- vpredict(GBLUP, h2 ~ V1 / (V1 + V2))
  h2_ssGBLUP  <- vpredict(ssGBLUP, h2 ~ V1 / (V1 + V2))
  
  summary(ssGBLUP)$varcomp
  
  
  # Summary
  h2_results <- rbind(h2_results, data.frame(
    Trait = trait,
    h2_BLUP = h2_BLUP$Estimate, SE_BLUP = h2_BLUP$SE,
    h2_GBLUP = h2_GBLUP$Estimate, SE_GBLUP = h2_GBLUP$SE,
    h2_ssGBLUP = h2_ssGBLUP$Estimate, SE_ssGBLUP = h2_ssGBLUP$SE,
    stringsAsFactors = FALSE
  ))
}


if (!dir.exists("h2_estimates")) dir.create("h2_estimates")
# Save
write.table(h2_results, "h2_estimates/h2_summary.txt", sep = "\t", row.names = FALSE, quote = FALSE)

