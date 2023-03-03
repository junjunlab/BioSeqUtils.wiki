
```R
library(BioSeqUtils)

# make object
mytest <- loadGenomeGTF(gtfPath = "hg38.ncbiRefSeq.gtf.gz",
                        genomePath = "hg38.fa.gz")

## GenomeGTF object for Extracting sequences.
## GTF file is loaded.
## genome file is loaded.
## representTrans slot is NULL.
## intron slot is NULL.

# ==============================================================================
# get rep transcript for one gene
filterRepTrans(mytest,geneId = "MYC",selecType = "lcds",topN = 1)

#   gid         tid tlen cdslen                         tname
# 1 MYC NM_002467.6 3721   1362 MYC|NM_002467.6|364|1726|3721

# return all transcript length
filterRepTrans(mytest,geneId = "MYC",selecType = "lcds",topN = 0)

#   gid            tid tlen cdslen                             tname
# 1 MYC    NM_002467.6 3721   1362     MYC|NM_002467.6|364|1726|3721
# 2 MYC NM_001354870.1 4515   1359 MYC|NM_001354870.1|1161|2520|4515

# lt mode
filterRepTrans(mytest,geneId = "MYC",selecType = "lt",topN = 1)

#   gid            tid tlen cdslen                         tname
# 1 MYC NM_001354870.1 4515   1359 MYC|NM_002467.6|364|1726|3721

# multiple genes
filterRepTrans(mytest,geneId = c("MYC","H19"),
               selecType = "lcds",topN = 1)

#   gid         tid tlen cdslen                         tname
# 1 H19 NR_002196.2 2348      0   H19|NR_002196.2|1|2348|2348
# 2 MYC NM_002467.6 3721   1362 MYC|NM_002467.6|364|1726|3721

# change sep
filterRepTrans(mytest,geneId = c("MYC","H19"),selecType = "lcds",
               topN = 1,sep = "/")

#   gid         tid tlen cdslen                         tname
# 1 H19 NR_002196.2 2348      0   H19/NR_002196.2/1/2348/2348
# 2 MYC NM_002467.6 3721   1362 MYC/NM_002467.6/364/1726/3721

# multiple genes with all transcript length
filterRepTrans(mytest,geneId = c("MYC","H19"),selecType = "lcds",topN = 0)

#   gid            tid tlen cdslen                             tname
# 1 H19    NR_002196.2 2348      0       H19|NR_002196.2|1|2348|2348
# 2 H19  NR_002196.2_2 2348      0       H19|NR_131223.1|1|2342|2342
# 3 H19    NR_131223.1 2342      0       H19|NR_131224.1|1|1239|1239
# 4 H19  NR_131223.1_2 2342      0     H19|NR_002196.2_2|1|2348|2348
# 5 H19    NR_131224.1 1239      0     H19|NR_131223.1_2|1|2342|2342
# 6 H19  NR_131224.1_2 1239      0     H19|NR_131224.1_2|1|1239|1239
# 7 MYC    NM_002467.6 3721   1362     MYC|NM_002467.6|364|1726|3721
# 8 MYC NM_001354870.1 4515   1359 MYC|NM_001354870.1|1161|2520|4515

# ==============================================================================
# get name
getLongName(mytest,transId = "NM_002467.6",sep = "|")

#   gid         tid                         tname
# 1 MYC NM_002467.6 MYC|NM_002467.6|364|1726|3721

# multiple ids
getLongName(mytest,geneName = c("MYC","H19"),sep = "|")

#   gid            tid                             tname
# 1 H19    NR_002196.2          H19|NR_002196.2|1|1|2348
# 2 H19    NR_131223.1          H19|NR_131223.1|1|1|2342
# 3 H19    NR_131224.1          H19|NR_131224.1|1|1|1239
# 4 H19  NR_002196.2_2        H19|NR_002196.2_2|1|1|2348
# 5 H19  NR_131223.1_2        H19|NR_131223.1_2|1|1|2342
# 6 H19  NR_131224.1_2        H19|NR_131224.1_2|1|1|1239
# 7 MYC    NM_002467.6     MYC|NM_002467.6|364|1726|3721
# 8 MYC NM_001354870.1 MYC|NM_001354870.1|1161|2520|4515

# geneId and transId combination
getLongName(mytest,geneId = "H19",transId = "NR_002196.2")

#   gid         tid                       tname
# 1 H19 NR_002196.2 H19|NR_002196.2|1|2348|2348

# ==============================================================================
# get 5UTR
getFeatureFromGenome(mytest,geneName = "MYC",type = "5UTR")

# DNAStringSet object of length 2:
#     width seq                                       names
# [1]   363 AACTCGCTGTAGTAATTCC...CCTTGCAGCTGCTTAGACG MYC|MYC|NM_002467.6
# [2]  1160 GGAGTTTATTCATAACGCG...CCTTGCAGCTGCTTAGACG MYC|MYC|NM_001354...

# messeage for no 5UTR ids
getFeatureFromGenome(mytest,geneName = "H19",type = "5UTR")

# Gene: NR_002196.2 5UTR is not found. Skiping this.
# Gene: NR_131223.1 5UTR is not found. Skiping this.
# Gene: NR_131224.1 5UTR is not found. Skiping this.
# Gene: NR_002196.2_2 5UTR is not found. Skiping this.
# Gene: NR_131223.1_2 5UTR is not found. Skiping this.
# Gene: NR_131224.1_2 5UTR is not found. Skiping this.
# DNAStringSet object of length 0

# get 3UTR
getFeatureFromGenome(mytest,geneName = "MYC",type = "3UTR")

# DNAStringSet object of length 2:
#     width seq                                       names
# [1]  1993 GGAAAAGTAAGGAAAACGA...AAATAATTACTTTCTTTGA MYC|MYC|NM_002467.6
# [2]  1993 GGAAAAGTAAGGAAAACGA...AAATAATTACTTTCTTTGA MYC|MYC|NM_001354...

# get CDS
getFeatureFromGenome(mytest,geneName = "MYC",type = "CDS")

# DNAStringSet object of length 2:
#     width seq                                       names
# [1]  1362 CTGGATTTTTTTCGGGTAG...GCTACGGAACTCTTGTGCG MYC|MYC|NM_002467.6
# [2]  1359 CTGGATTTTTTTCGGGTAG...GCTACGGAACTCTTGTGCG MYC|MYC|NM_001354...

# get exon
getFeatureFromGenome(mytest,geneName = "MYC",type = "exon")

# DNAStringSet object of length 2:
#     width seq                                       names
# [1]  3721 AACTCGCTGTAGTAATTCC...AAATAATTACTTTCTTTGA MYC|MYC|NM_002467.6
# [2]  4515 GGAGTTTATTCATAACGCG...AAATAATTACTTTCTTTGA MYC|MYC|NM_001354...

# given a gene ID
getFeatureFromGenome(mytest,geneId = "MYC",type = "CDS")

# DNAStringSet object of length 2:
#     width seq                                       names
# [1]  1362 CTGGATTTTTTTCGGGTAG...GCTACGGAACTCTTGTGCG MYC|MYC|NM_002467.6
# [2]  1359 CTGGATTTTTTTCGGGTAG...GCTACGGAACTCTTGTGCG MYC|MYC|NM_001354...

# given a transcipt ID
getFeatureFromGenome(mytest,transId = "NM_002467.6",type = "CDS")

# DNAStringSet object of length 1:
#     width seq                                       names
# [1]  1362 CTGGATTTTTTTCGGGTAG...GCTACGGAACTCTTGTGCG MYC|MYC|NM_002467.6

# given intron sequneces
getFeatureFromGenome(mytest,geneName = "MYC",type = "intron")

# getFeatureFromGenome is running [==================================] 100% in  0s
# DNAStringSet object of length 4:
#     width seq                                       names
# [1]  1624 GTAAGCACCGAAGTCCACT...TTTGTGTGCCCCGCTCCAG MYC|MYC|NM_002467...
# [2]  1376 GTAAGCGAAGCCCGCCCAG...TCTATTTCCTTTCTTAAAG MYC|MYC|NM_002467...
# [3]  1627 GTAAGCACCGAAGTCCACT...GTGTGCCCCGCTCCAGCAG MYC|MYC|NM_001354...
# [4]  1376 GTAAGCGAAGCCCGCCCAG...TCTATTTCCTTTCTTAAAG MYC|MYC|NM_001354...

# given intron sequneces for specific transcript
getFeatureFromGenome(mytest,geneName = "MYC",transId = "NM_002467.6",type = "intron")

# DNAStringSet object of length 2:
#     width seq                                       names
# [1]  1624 GTAAGCACCGAAGTCCACT...TTTGTGTGCCCCGCTCCAG MYC|MYC|NM_002467...
# [2]  1376 GTAAGCGAAGCCCGCCCAG...TCTATTTCCTTTCTTAAAG MYC|MYC|NM_002467...

# get seqs from multiple gene/transcripts
getFeatureFromGenome(mytest,geneName = c("MYC","H19"),type = "exon")

# Gene: NR_002196.2 chromosome chr11_ML143358v1_fix is not in genome file. Skiping this.
# Gene: NR_131223.1 chromosome chr11_ML143358v1_fix is not in genome file. Skiping this.
# Gene: NR_131224.1 chromosome chr11_ML143358v1_fix is not in genome file. Skiping this.
# DNAStringSet object of length 5:
#     width seq                                       names
# [1]  2348 AGTTAGAAAAAGCCCGGGC...ATAAACACTGTTACAGCAA H19|H19|NR_002196...
# [2]  2342 AGTTAGAAAAAGCCCGGGC...ATAAACACTGTTACAGCAA H19|H19|NR_131223...
# [3]  1239 AGAGGACCATGGCCCCGTA...ATAAACACTGTTACAGCAA H19|H19|NR_131224...
# [4]  3721 AACTCGCTGTAGTAATTCC...AAATAATTACTTTCTTTGA MYC|MYC|NM_002467.6
# [5]  4515 GGAGTTTATTCATAACGCG...AAATAATTACTTTCTTTGA MYC|MYC|NM_001354...

# get total genome seqs with intron and exon
getFeatureFromGenome(mytest,geneName = "MYC",type = "exon",geneSeq = TRUE)

# DNAStringSet object of length 2:
#     width seq                                       names
# [1]  6721 AACTCGCTGTAGTAATTCC...AAATAATTACTTTCTTTGA MYC|MYC|NM_002467.6
# [2]  7518 GGAGTTTATTCATAACGCG...AAATAATTACTTTCTTTGA MYC|MYC|NM_001354...

# fasta names
nameData = c("NM_002467.6","NM_002467.6")
names(nameData) <- c("I am MYC boss","I am makabaka")

getFeatureFromGenome(mytest,nameData = nameData,type = "exon")

# DNAStringSet object of length 2:
#     width seq                                       names
# [1]  3721 AACTCGCTGTAGTAATTCC...AAATAATTACTTTCTTTGA I am MYC boss
# [2]  3721 AACTCGCTGTAGTAATTCC...AAATAATTACTTTCTTTGA I am makabaka

# output fasta
seqs <- getFeatureFromGenome(mytest,transId = "NM_002467.6",type = "CDS")
Biostrings::writeXStringSet(seqs,filepath = "test.fa",format = "fasta")
# ==============================================================================
# get intron info
getIntronInfo(mytest,geneName = "MYC")

#   seqnames     start       end width strand                source
# 1     chr8 127736624 127738247  1624      + ncbiRefSeq.2022-10-28
# 2     chr8 127739020 127740395  1376      + ncbiRefSeq.2022-10-28
# 3     chr8 127736624 127738250  1627      + ncbiRefSeq.2022-10-28
# 4     chr8 127739020 127740395  1376      + ncbiRefSeq.2022-10-28
#     type score phase gene_id  transcript_id gene_name exon_number
# 1 intron    NA    NA     MYC    NM_002467.6       MYC           1
# 2 intron    NA    NA     MYC    NM_002467.6       MYC           2
# 3 intron    NA    NA     MYC NM_001354870.1       MYC           1
# 4 intron    NA    NA     MYC NM_001354870.1       MYC           2
#            exon_id
# 1    NM_002467.6.1
# 2    NM_002467.6.2
# 3 NM_001354870.1.1
# 4 NM_001354870.1.2

# define transcript_id
getIntronInfo(mytest,geneName = "MYC",transId = "NM_002467.6")

#   seqnames     start       end width strand                source
# 1     chr8 127736624 127738247  1624      + ncbiRefSeq.2022-10-28
# 2     chr8 127739020 127740395  1376      + ncbiRefSeq.2022-10-28
#     type score phase gene_id transcript_id gene_name exon_number
# 1 intron    NA    NA     MYC   NM_002467.6       MYC           1
# 2 intron    NA    NA     MYC   NM_002467.6       MYC           2
#         exon_id
# 1 NM_002467.6.1
# 2 NM_002467.6.2

# define geneid
getIntronInfo(mytest,geneId = "MYC",transId = "NM_002467.6")

#   seqnames     start       end width strand                source
# 1     chr8 127736624 127738247  1624      + ncbiRefSeq.2022-10-28
# 2     chr8 127739020 127740395  1376      + ncbiRefSeq.2022-10-28
#     type score phase gene_id transcript_id gene_name exon_number
# 1 intron    NA    NA     MYC   NM_002467.6       MYC           1
# 2 intron    NA    NA     MYC   NM_002467.6       MYC           2
#         exon_id
# 1 NM_002467.6.1
# 2 NM_002467.6.2

# multiple genes
getIntronInfo(mytest,geneName = c("MYC","H19"))
# getIntronInfo is running [=========================================] 100% in  0s
#                seqnames     start       end width strand                source   type score phase gene_id  transcript_id
# 1  chr11_ML143358v1_fix    188317    188397    81      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_002196.2
# 2  chr11_ML143358v1_fix    188521    188600    80      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_002196.2
# 3  chr11_ML143358v1_fix    188714    188808    95      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_002196.2
# 4  chr11_ML143358v1_fix    188944    189039    96      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_002196.2
# 5  chr11_ML143358v1_fix    188311    188397    87      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_131223.1
# 6  chr11_ML143358v1_fix    188521    188600    80      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_131223.1
# 7  chr11_ML143358v1_fix    188714    188808    95      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_131223.1
# 8  chr11_ML143358v1_fix    188944    189039    96      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_131223.1
# 9  chr11_ML143358v1_fix    188317    188397    81      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_131224.1
# 10 chr11_ML143358v1_fix    188521    188600    80      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_131224.1
# 11 chr11_ML143358v1_fix    188714    188808    95      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_131224.1
# 12 chr11_ML143358v1_fix    188944    193739  4796      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19    NR_131224.1
# 13                chr11   1995795   1995875    81      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_002196.2_2
# 14                chr11   1995999   1996078    80      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_002196.2_2
# 15                chr11   1996192   1996286    95      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_002196.2_2
# 16                chr11   1996422   1996517    96      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_002196.2_2
# 17                chr11   1995789   1995875    87      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_131223.1_2
# 18                chr11   1995999   1996078    80      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_131223.1_2
# 19                chr11   1996192   1996286    95      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_131223.1_2
# 20                chr11   1996422   1996517    96      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_131223.1_2
# 21                chr11   1995795   1995875    81      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_131224.1_2
# 22                chr11   1995999   1996078    80      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_131224.1_2
# 23                chr11   1996192   1996286    95      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_131224.1_2
# 24                chr11   1996422   2001217  4796      - ncbiRefSeq.2022-10-28 intron    NA    NA     H19  NR_131224.1_2
# 25                 chr8 127736624 127738247  1624      + ncbiRefSeq.2022-10-28 intron    NA    NA     MYC    NM_002467.6
# 26                 chr8 127739020 127740395  1376      + ncbiRefSeq.2022-10-28 intron    NA    NA     MYC    NM_002467.6
# 27                 chr8 127736624 127738250  1627      + ncbiRefSeq.2022-10-28 intron    NA    NA     MYC NM_001354870.1
# 28                 chr8 127739020 127740395  1376      + ncbiRefSeq.2022-10-28 intron    NA    NA     MYC NM_001354870.1
#    gene_name exon_number          exon_id
# 1        H19           4    NR_002196.2.4
# 2        H19           3    NR_002196.2.3
# 3        H19           2    NR_002196.2.2
# 4        H19           1    NR_002196.2.1
# 5        H19           4    NR_131223.1.4
# 6        H19           3    NR_131223.1.3
# 7        H19           2    NR_131223.1.2
# 8        H19           1    NR_131223.1.1
# 9        H19           4    NR_131224.1.4
# 10       H19           3    NR_131224.1.3
# 11       H19           2    NR_131224.1.2
# 12       H19           1    NR_131224.1.1
# 13       H19           4  NR_002196.2_2.4
# 14       H19           3  NR_002196.2_2.3
# 15       H19           2  NR_002196.2_2.2
# 16       H19           1  NR_002196.2_2.1
# 17       H19           4  NR_131223.1_2.4
# 18       H19           3  NR_131223.1_2.3
# 19       H19           2  NR_131223.1_2.2
# 20       H19           1  NR_131223.1_2.1
# 21       H19           4  NR_131224.1_2.4
# 22       H19           3  NR_131224.1_2.3
# 23       H19           2  NR_131224.1_2.2
# 24       H19           1  NR_131224.1_2.1
# 25       MYC           1    NM_002467.6.1
# 26       MYC           2    NM_002467.6.2
# 27       MYC           1 NM_001354870.1.1
# 28       MYC           2 NM_001354870.1.2

# multiple transcript_ids
getIntronInfo(mytest,transId = c("NR_002196.2","NM_002467.6"))

#               seqnames     start       end width strand                source   type
# 1 chr11_ML143358v1_fix    188317    188397    81      - ncbiRefSeq.2022-10-28 intron
# 2 chr11_ML143358v1_fix    188521    188600    80      - ncbiRefSeq.2022-10-28 intron
# 3 chr11_ML143358v1_fix    188714    188808    95      - ncbiRefSeq.2022-10-28 intron
# 4 chr11_ML143358v1_fix    188944    189039    96      - ncbiRefSeq.2022-10-28 intron
# 5                 chr8 127736624 127738247  1624      + ncbiRefSeq.2022-10-28 intron
# 6                 chr8 127739020 127740395  1376      + ncbiRefSeq.2022-10-28 intron
#   score phase gene_id transcript_id gene_name exon_number       exon_id
# 1    NA    NA     H19   NR_002196.2       H19           4 NR_002196.2.4
# 2    NA    NA     H19   NR_002196.2       H19           3 NR_002196.2.3
# 3    NA    NA     H19   NR_002196.2       H19           2 NR_002196.2.2
# 4    NA    NA     H19   NR_002196.2       H19           1 NR_002196.2.1
# 5    NA    NA     MYC   NM_002467.6       MYC           1 NM_002467.6.1
# 6    NA    NA     MYC   NM_002467.6       MYC           2 NM_002467.6.2
```

