
## -----------------------------------------------------------------------------------------------------
.libPaths()
library("devtools")
devtools::install_github("benjjneb/dada2", ref="v1.26")
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "http://cran.us.r-project.org")
BiocManager::install("ShortRead")
library(dada2)
library(ShortRead)
library(Biostrings)


## -----------------------------------------------------------------------------------------------------
path <- "/home/zarina.gallardo/data/FASTQ"

Fs <- sort(list.files(path, pattern = "_R1.fastq.gz", full.names = TRUE))
Rs <- sort(list.files(path, pattern = "_R2.fastq.gz", full.names = TRUE))
FWD <- "CTTGGTCATTTAGAGGAAGTAA" #ITS1-F
REV <- "GCTGCGTTCTTCATCGATGC" #ITS2

allOrients <- function(primer) {
    # Create all orientations of the input sequence
    require(Biostrings)
    dna <- DNAString(primer)  # The Biostrings works w/ DNAString objects rather than character vectors
    orients <- c(Forward = dna, Complement = Biostrings::complement(dna), Reverse = Biostrings::reverse(dna),
        RevComp = Biostrings::reverseComplement(dna))
    return(sapply(orients, toString))  # Convert back to character vector
}

FWD.orients <- allOrients(FWD)
REV.orients <- allOrients(REV)
FWD.orients
REV.orients

## -----------------------------------------------------------------------------------------------------
fnFs.filtN <- file.path(path, "filtN", basename(Fs)) # Put N-filtered files in filtN/ subdirectory
fnRs.filtN <- file.path(path, "filtN", basename(Rs))
filterAndTrim(Fs, fnFs.filtN, Rs, fnRs.filtN, maxN = 0, multithread = TRUE)

## -----------------------------------------------------------------------------------------------------
primerHits <- function(primer, fn) {
    # Counts number of reads in which the primer is found
    nhits <- vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE)
    return(sum(nhits > 0))
}
rbind(FWD.ForwardReads = sapply(FWD.orients, primerHits, fn = fnFs.filtN[[1]]), FWD.ReverseReads = sapply(FWD.orients,
    primerHits, fn = fnRs.filtN[[1]]), REV.ForwardReads = sapply(REV.orients, primerHits,
    fn = fnFs.filtN[[1]]), REV.ReverseReads = sapply(REV.orients, primerHits, fn = fnRs.filtN[[1]]))


## -----------------------------------------------------------------------------------------------------
cutadapt <- "/opt/apps/modulefiles/Apps/cutadapt/2.10.lua"
system2(cutadapt, args = "--version")

path.cut <- file.path(path, "cutadapt")
if(!dir.exists(path.cut)) dir.create(path.cut)
fnFs.cut <- file.path(path.cut, basename(Fs))
fnRs.cut <- file.path(path.cut, basename(Rs))

FWD.RC <- dada2:::rc(FWD)
REV.RC <- dada2:::rc(REV)
#Trim FWD adnd the reverse-complement of REV off of R1 (forward reads)
R1.flags <- paste("-g", FWD, "-a", REV.RC)
#Trim REV and the reverse-complement of FWD off of R2
R2.flags <- paste("-G", REV, "-A", FWD.RC)
for(i in seq_along(Fs)) {
  system2(cutadapt, args = c(R1.flags, R2.flags, "-n", 2, #-n 2 required to remove FWD and REV from reads
                             "-o", fnFs.cut[i], "-p", fnRs.cut[i], #output files
                             fnFs.filtN[i], fnRs.filtN[i])) #input files
}


## -----------------------------------------------------------------------------------------------------
rbind(FWD.ForwardReads = sapply(FWD.orients, primerHits, fn = fnFs.cut[[1]]), FWD.ReverseReads = sapply(FWD.orients, primerHits, fn = fnRs.cut[[1]]), REV.ForwardReads = sapply(REV.orients, primerHits, fn = fnFs.cut[[1]]), REV.ReverseReads = sapply(REV.orients, primerHits, fn = fnRs.cut[[1]]))

#Forward and reverse fastq filenames have the format:
cutFs <- sort(list.files(path.cut, pattern = "_R1.fastq.gz", full.names = TRUE))
cutRs <- sort(list.files(path.cut, pattern = "_R2.fastq.gz", full.names = TRUE))

#extract sample names, assuming filenames have format:
get.sample.name <- function(fname) strsplit(basename(fname), "_")[[1]][1]
sample.names <- unname(sapply(cutFs, get.sample.name))
head(sample.names)


## -----------------------------------------------------------------------------------------------------
plotQualityProfile(cutFs[1:2])
plotQualityProfile(cutRs[1:2])
#Reverse quality slightly lower than forward

#Filter ane trim
filtFs <- file.path(path.cut, "filtered", basename(cutFs))
filtRs <- file.path(path.cut, "filtered", basename(cutRs))

out <- filterAndTrim(cutFs, filtFs, cutRs, filtRs, maxN = 0, maxEE = c(2,2), truncQ = 2, minLen = 50, rm.phix = TRUE, compress = TRUE, multithread = TRUE) 
head(out)


## -----------------------------------------------------------------------------------------------------
errF <- learnErrors(filtFs, multithread = TRUE)
errR <- learnErrors(filtRs, multithread = TRUE)
plotErrors(errF, nominalQ = TRUE)
plotErrors(errR, nominalQ = TRUE)


## -----------------------------------------------------------------------------------------------------
dadaFs <- dada(filtFs, err=errF, multithread = TRUE)
dadaRs <- dada(filtRs, err=errR, multithread = TRUE)
dadaFs[[1]]


## -----------------------------------------------------------------------------------------------------
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose = TRUE)
head(mergers[[1]])


## -----------------------------------------------------------------------------------------------------
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
table(nchar(getSequences(seqtab)))


## -----------------------------------------------------------------------------------------------------
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE, verbose = TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim)/sum(seqtab)

getN <- function(x) sum(getUniques(x))
track <- cbind(out, getN(dadaFs), getN(dadaRs), getN(mergers), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nochim")
rownames(track) <- sample.names
track


## -----------------------------------------------------------------------------------------------------
unite.ref <- "/home/zarina.gallardo/data/tax/sh_general_release_dynamic_19.02.2025.fasta"
taxa <- assignTaxonomy(seqtab.nochim, unite.ref, multithread = TRUE, tryRC = TRUE)

