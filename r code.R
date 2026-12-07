library(ggplot2)
library(cluster)
library(treesurgeon)

#step 2
seqs <- read.FASTA("all_sequences.aln-fasta")

raw_distances <- dist.dna(
  seqs,
  model = "raw"
)

as.matrix(raw_distances)[1:3, 1:3]

original_sample <- sample(
  c("A", "T", "C", "G"),
  100,
  replace = TRUE
)

sequences <- rbind(original_sample, original_sample)
rownames(sequences) <- c("Seq1", "Seq2")

res <- numeric(100)

for (i in 1:1000) {
  
  if (runif(1) > 0.9) {
    site <- sample(1:100, 1)
    sequences[1, site] <-
      sample(
        setdiff(c("A", "C", "G", "T"), sequences[1, site]),
        1
      )
  }
  
  if (runif(1) > 0.9) {
    site <- sample(1:100, 1)
    sequences[2, site] <-
      sample(
        setdiff(c("A", "C", "G", "T"), sequences[2, site]),
        1
      )
  }
  
  if (i %% 10 == 0) {
    res[i / 10] <-
      dist.dna(as.DNAbin(sequences), model = "raw")[1]
  }
}

plot(
  seq(10, 1000, 10),
  res,
  type = "l",
  xlab = "Iteration",
  ylab = "Raw sequence distance",
  ylim = c(0, 1),
  main = "Observed sequence distance through time"
)

jc69 <- function(p) {
  -3 / 4 * log(1 - 4 * p / 3)
}

iterations <- seq(10, 1000, 10)

res_jc69 <- ifelse(res < 0.75, jc69(res), NA)

plot(
  iterations,
  res,
  type = "l",
  xlab = "Iteration",
  ylab = "Sequence distance",
  ylim = c(0, max(na.omit(res_jc69))),
  main = "Raw and JC69-corrected sequence distances"
)

lines(
  iterations,
  res_jc69,
  col = "red",
  lwd = 2
)

legend(
  "topleft",
  legend = c("Raw distance", "JC69-corrected distance"),
  col = c("black", "red"),
  lty = 1,
  lwd = 2
)

jc_dist <- ape::dist.dna(
  seqs,
  model = "JC69"
) 

pcoa_result <- cmdscale(
  jc_dist,
  k = 10,
  eig = TRUE
)

pcoa_df <- as.data.frame(pcoa_result$points)

colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))

eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])

p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA: Axes 1 and 2"
  ) +
  theme_classic()

p1

p2 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    title = "PCoA: Axes 3 and 4"
  ) +
  theme_classic()

p2

pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]

km <- kmeans(
  pcoa_coords,
  centers = 3,
  nstart = 25
)

pcoa_df$Cluster <- factor(km$cluster)

pcoa_dist <- dist(pcoa_coords)

k_values <- 2:10
mean_silhouette <- numeric(length(k_values))

for (i in seq_along(k_values)) {
  
  km_test <- kmeans(
    pcoa_coords,
    centers = k_values[i],
    nstart = 25
  )
  
  sil <- silhouette(km_test$cluster, pcoa_dist)
  
  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

plot(
  k_values,
  mean_silhouette,
  type = "b",
  pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "Mean silhouette width",
  main = "Choosing the Number of Clusters"
)

optimal_k <- k_values[which.max(mean_silhouette)]

set.seed(123)

km_optimal <- kmeans(
  pcoa_coords,
  centers = optimal_k,
  nstart = 25
)

pcoa_df$Clusters <- factor(km_optimal$cluster)

ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "K-means Clustering of Sequences",
    colour = "Cluster"
  ) +
  theme_classic()

groups <- km_optimal$cluster
dm <- as.matrix(jc_dist)

reps <- sapply(sort(unique(groups)), function(g) {
  members <- rownames(dm)[groups == g]
  members[which.min(rowSums(dm[members, members, drop = FALSE]))]
})
names(reps) <- paste0("Group_", sort(unique(groups)))
reps

ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA of Sequences Coloured by Food Outlet",
    colour = "Outlet"
  ) +
  theme_classic()

#step 3
rep_seqs <- del.gaps(seqs[reps])
write.FASTA(rep_seqs, "representatives.fasta")

#step 7
pdat <- read.phyDat("aligned_proteins.aln-fasta", format = "fasta", type = "AA")
pdat

prot_dist <- dist.ml(pdat, model = "JTT")
nj_tree <- nj(prot_dist)

OG <- which(nj_tree$tip.label == "Escherichia_coli_K-12_P0A8V2.1_OUTGROUP")

rooted_NJtree <- root_node(nj_tree, OG)

plot(rooted_NJtree, cex = 0.6, no.margin = TRUE)

bs <- bootstrap.phyDat(pdat, FUN = function(x) nj(dist.ml(x, model = "JTT")), bs = 100)

rooted_NJtree <- clade_support(trees = bs, con = rooted_NJtree, digits = 2)

plot(rooted_NJtree, cex = 0.6, no.margin = TRUE, use.edge.length = F)
nodelabels(text = rooted_NJtree$node.label, col = "darkred", cex = 0.6, frame = "none")

pcoa_df$Outlet <- substr(rownames(pcoa_df), 1, 9)
table(Cluster = pcoa_df$Clusters, Outlet = pcoa_df$Outlet)

pcoa_df[c("outlet_05_seq033", "outlet_08_seq092", "outlet_05_seq074",
          "outlet_02_seq053", "outlet_02_seq077"), "Clusters"]
