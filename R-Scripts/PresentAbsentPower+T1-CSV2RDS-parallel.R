library(DescTools)
library(dplyr)
library(parallel)
library(filelock)




###### DESCRIPTION

# compute Power Statistics and T1 error from raw data produced by PresenAbsent3.py script
# in CSV format


###### OPTIONS

# Sets the path of the directory containing the output of FADE
setwd("~/Universita/Src/IdeaProjects/power_statistics/data/PresentAbsent/uniform,32")

bs <- "uniform"
similarities <- c('D2')

# Defines the name of the file containing a copy of the dataframe created by this script
# dfFilename <- "PresentAbsent-Power+T1.RDS"
# csvFilename <- 'PresentAbsentData-all.csv'
dfFilename <- "PresentAbsentEC-Power+T1-uniform,32.RDS"
csvFilename <- "PresentAbsentData-uniform-32-1000-20260920-1948.csv"
# nullModel <- 'ShuffledEColi'
nullModel <- 'Uniform'
T1Model <- paste( sep='', nullModel, '-T1')

trsh <- "Thresholds.csv"

###### CODE

if (file.exists(dfFilename)) {
  cat( sprintf("Data file %s exists. Do you want to overwrite (Y/N) ?\n", dfFilename))
  res <- readline()
  if (res != "Y") {
    quit(save="ask")
  }
}


getPower <- function( am, mes, threshold, similarityP)
{
  # se distanza (dissimilarità) conta il numero di risultati migliori (<) della soglia threshold
  # return (sum(am <= threshold) / length(am)) # è un data.frame non un vector
  tot <- 0
  for(v in am[[mes]]) {
    if (similarityP) {
      # strettamente maggiore (similarità) am non è ordinato risultato migliore per questo valore di gamma
      tot <- tot + if (v > threshold) 1 else 0
    } else {
      # strettamente minore (distanza) risultato migliore per questo valore di gamma
      tot <- tot + if (v < threshold) 1 else 0
    }
  }
  return (tot / nrow(am))
}


getT1error <- function( nm, threshold, similarityP)
{
  if (similarityP) {
    # se similarità conta il numero di risultati migliori (>) della soglia threshold
    return (sum(nm > threshold) / length(nm))
  }
  else {
    # se distanza (dissimilarità) conta il numero di risultati migliori (<) della soglia threshold
    return (sum(nm < threshold) / length(nm))
  }
}


# calcola la media dei valori di A/N di tutte le sequenze posizionate prima (<=) della soglia
getDensity <- function( df, measure, index)
{
  intersection <- "A"  # column A (count of k-mers common to seq1 e seq2)
  totalCount <- "N"    # total number of possible k-mers 4^K
  # index == 1000 => prendili tutti
  start <- if (index == nrow(df)) 0 else index

  while( start > 0) {
    if (df[[measure]][start] != df[[measure]][index]) {
      break
    }
    start <- start - 1
  }
  start <- start + 1
  # mean value of all values with distance == measure[index] index included
  # (index = position of the threshold value)
  a <- df[[intersection]][start:index]
  b <- df[[totalCount]][start:index]
  return ( c( mean( a / b), sd(a / b)))
}


T1Power <- function( len) {

  resultsDF <- data.frame( Measure = character(),  Model = character(), len = numeric(), gamma = double(),
                           k = numeric(), alpha=double(), threshold = double(),
                           power = double(), T1 = double(),
                           avnmAN = numeric(), avnmBN = numeric(), avnmCN = numeric(), avnmDN = numeric(),
                           sdnmAN = numeric(), sdnmBN = numeric(), sdnmCN = numeric(), sdnmDN = numeric(),
                           avamAN = numeric(), avamBN = numeric(), avamCN = numeric(), avamDN = numeric(),
                           sdamAN = numeric(), sdamBN = numeric(), sdamCN = numeric(), sdamDN = numeric(),
                           avT1AN = numeric(), avT1BN = numeric(), avT1CN = numeric(), avT1DN = numeric(),
                           sdT1AN = numeric(), sdT1BN = numeric(), sdT1CN = numeric(), sdT1DN = numeric(),
                           stringsAsFactors=FALSE)


  cat(sprintf("len = %d\n", len))
  for(kv in kValues)  {
    cat(sprintf("\tk = %d\n", kv))
    # Collect the Null-Model results
    nm <- filter( df, df$model == nullModel & df$seqLen == len & df$k == kv)
    if (nrow(nm) == 0) {
      cat(sprintf("Wrong nullModel: %s no row found\n", nullModel))
      stop("bad data")
    }

    for( mes in measures) {
      similarityP <- mes %in% similarities 
      cat(sprintf("\t\t%s (%s): ", mes, if (similarityP) 'similarity' else 'distance'))

      # we sort all the dataframe instead of the distance values vector for measure mes
      # sort(nm[[mes]], decreasing = similarityP) # distances are sorted in ascending order, similarities like D2 in descending
      nmSrt <- if (similarityP) arrange(nm, desc(.data[[mes]])) else arrange(nm, .data[[mes]])

      for( g in gValues) { # salta gamma == 0
        for(alpha in alphaValues) {
          # ndx <- round(length(nmDistances) * alpha)
          # threshold <- nmDistances[ndx] # solo vettore delle distanze
          ndx <- round(nrow(nmSrt) * alpha)
          ndx <- if (ndx < 1) 1 else ndx
          threshold <- nmSrt[ndx, mes] # row = ndx, col = measure mes
          cc <- getDensity(nmSrt, mes, nrow(nm)) # getDensity(nmSrt, mes, ndx) => fino alla threshold
          nmDensity <- cc[1]
          nmSD <- cc[2]
          # if (threshold == 1) {
          lck <- lock( trsh, exclusive = TRUE, timeout = Inf)
          if (!is.null(lck)) {
            logLine <- sprintf("%d, %d, %s, %.3f, %.3f, %.3f", len, kv, mes, g, alpha, threshold)
            write( logLine, file = trsh, append = TRUE)
            unlock(lck)
          }
          for(altMod in altModels ) {  # 2 alternative models "MotifRepl-U" "PatTransf-U"
            am <- filter( df, df$model == altMod & df$gamma == g & df$seqLen == len & df$k == kv)
            power <- getPower(am, mes, threshold, similarityP)
            cc <- getDensity(am, mes, nrow(am)) # per gli alternate model prende tutte ???
            amDensity = cc[1]
            amSD <- cc[2]
            #            cat(sprintf("AM: %s, power = %f  -  ", altMod, power))
            cat('.')
            if(altMod == altModels[1]) {
              # calcola solo una volta T1 una per ciascun AM
              nmT1 <- filter( df, df$model == T1Model & df$seqLen == len & df$k == kv)
              T1 <- getT1error(nmT1[[mes]], threshold, similarityP)
              #              cat(sprintf("T1-error = %f  -  ", T1))
            }
            resultsDF[nrow( resultsDF)+1,] <- list(mes, altMod, len, g, kv, alpha, threshold, power, T1,
                                                   mean(nm$A/nm$N), mean(nm$B/nm$N), mean(nm$C/nm$N), mean(nm$D/nm$N),
                                                   sd(nm$A/nm$N), sd(nm$B/nm$N), sd(nm$C/nm$N), sd(nm$D/nm$N),
                                                   mean(am$A/am$N), mean(am$B/am$N), mean(am$C/am$N), mean(am$D/am$N),
                                                   sd(am$A/am$N), sd(am$B/am$N), sd(am$C/am$N), sd(am$D/am$N),
                                                   mean(nmT1$A/nmT1$N), mean(nmT1$B/nmT1$N), mean(nmT1$C/nmT1$N), mean(nmT1$D/nmT1$N),
                                                   sd(nmT1$A/nmT1$N), sd(nmT1$B/nmT1$N), sd(nmT1$C/nmT1$N), sd(nmT1$D/nmT1$N)
            )
          }
        }
      }
      cat('\n')
    }
  }
  return( resultsDF)
}



columnClasses <- c(
      # 1  model	   2 gamma	  3 seqLen	 4 pairId	   5 k
      "character", "numeric", "integer", "integer", "integer",
      # 6  A	        B	         C	        D	        N
      "numeric", "numeric", "numeric", "numeric", "numeric",
      # 15 x misure present absent
      # 11 Anderberg Antidice Dice	     Gower	    Hamman	  Hamming	   Jaccard	  Kulczynski
      "numeric", "numeric", "numeric", "numeric", "numeric", "numeric", "numeric", "numeric",
      # 19 Matching	Ochiai	   Phi	     Russel	   Sneath     Tanimoto	  Yule
      "numeric", "numeric", "numeric", "numeric", "numeric", "numeric", "numeric",
      # 26 mash 4 x 3 (P value, Mash distance, A, N)
      "numeric", "numeric", "numeric", "numeric",
      "numeric", "numeric", "numeric", "numeric",
      "numeric", "numeric", "numeric", "numeric",
      # 38 D2,     D2z,      Euclidean, NormalizedEuclidean
      "numeric", "numeric", "numeric", "numeric",
      #  dati entropia 5 x seq x 2 (A-B)
      # sequence-A
      # 42 NKeysA 2*totalCntA deltaA	   HkA	      errorA
      "numeric", "numeric", "numeric", "numeric", "numeric",
      # sequence-B
      # 47 NKeysB	2*totalCntB deltaB	   HkB	      errorB
      "numeric", "numeric", "numeric", "numeric", "numeric")


df <-read.csv( file = csvFilename, colClasses = columnClasses)
df$model <- factor(df$model)
# df$gamma = factor(df$gamma)
# df$k = factor(df$k)
# df$seqLen = factor(df$seqLen)


ll <- levels(factor(df$gamma))
gValues <- as.double(ll[2:length(ll)])
kValues <- as.integer(levels(factor(df$k)))
lengths <- as.integer(levels(factor(df$seqLen)))
col <- colnames(df)
# measures <- c(col[11:25], col[27], col[31], col[35], col[38:40]) # con D2Z
measures <- c(col[11:25], col[27], col[31], col[35], col[38], col[40], col[41]) # senza D2Z
altModels <- levels(df$model)[1:2]

alphaValues <- c( 0.01, 0.05, 0.10)

write( "Len, K, Measure, Gamma, Alpha, Threshold\n", file = trsh, append = FALSE)

# r <- lapply(lengths, T1Power) # sequential
r <- mclapply( lengths, T1Power, mc.cores = 6) # concurrent

resultsDF <- r[[1]]
for( i in 2:length(r)) { 
  resultsDF <- rbind( resultsDF, r[[i]])
}

saveRDS( resultsDF, file = dfFilename)

cat(sprintf("Dataset %s %d rows saved.", dfFilename, nrow(resultsDF)))

