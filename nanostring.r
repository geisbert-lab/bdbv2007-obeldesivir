#!usr/bin/env Rscript

## setup -----------------------------------------------------------------------
rm(list=ls(all.names=TRUE))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(edgeR))
theme_set(ggpubr::theme_pubr() +
          theme(legend.background=element_rect(fill="transparent"),
                legend.position="right"))

# helper variables
group.shape <- c("Obeldesivir"=21, 
                 "Control, survived"=22, 
                 "Control, succumbed"=23)
group.col <- c("Obeldesivir"="#33A02C", 
               "Control, survived"="steelblue", 
               "Control, succumbed"="grey40")
stage.col <- c("Baseline"="white",
               "Pre-response"="#ffffcc",
               "Early"="#feb24c",
               "Middle"="#fc4e2a", 
               "Late"="#b10026",
               "Recovery"="grey80")
# for volcano
reg.col <- c(Up="#e41a1c", Down="#377eb8")
reg.size <- c(Up=1, Down=1)
group.size <- c("Obeldesivir"=1, 
                "Control, survived"=1, 
                "Control, succumbed"=1)

# figure builder
fig2 <- list()
sup6 <- list()

# helper functions
get.results <- function(coef, de.obj, th.lfc=1, th.pval=0.05) {
  # extract results for all genes
  resmat <- topTable(de.obj, coef=coef, number=Inf) %>%
            rownames_to_column("Gene") %>%
            # rename columns to make things easier
            rename(padj=adj.P.Val,
                   lfc=logFC) %>%
            # add significance column
            mutate(coef=coef,
                   psig=(padj <= th.pval),
                   fsig=(abs(lfc) >= th.lfc),
                   Significant=(psig & fsig))
  # add regulation column
  resmat$Regulation <- "None"
  resmat$Regulation[resmat$Significant & resmat$lfc > 0] <- "Up"
  resmat$Regulation[resmat$Significant & resmat$lfc < 0] <- "Down"
  # return
  select(resmat, Gene, lfc, padj, Significant, Regulation, coef)
}
de.time <- function(meta.mat, dge.obj) {
  # build model matrix
  modmat <- model.matrix(~Batch+Stage, data=meta.mat)
  colnames(modmat) <- str_remove(colnames(modmat), "^Stage")
  
  # run limma
  de <- dge.obj %>%
        voom(modmat) %>%
        lmFit(modmat) %>%
        eBayes(robust=TRUE)
  
  # get results for each contrast and return
  colnames(de)[3:length(colnames(de))] %>%
    lapply(get.results, de.obj=de) %>%
    do.call(rbind, .) %>%
    mutate(Stage=factor(coef, levels=c("Baseline", "Early", "Middle", "Late",
                                       "Recovery"))) %>%
    select(-coef)
}

## inputs ----------------------------------------------------------------------
# metadata
meta <- readxl::read_excel("data.xlsx", "animals")
meta <- readxl::read_excel("data.xlsx", "samplesheet.nanostring") %>%
        left_join(meta, by="NHP") %>%
        mutate(Batch=factor(Batch),
               Stage=factor(Stage, levels=names(stage.col)),
               Group=factor(Group, levels=names(group.shape))) %>%
        as.data.frame()
rownames(meta) <- meta$ID

# thresholded counts
cmat <- readxl::read_excel("data.xlsx", "matrix.nanostring") %>%
        # remove positive and negative controls
        filter(!str_detect(`Probe Name`, "^POS_|^NEG_")) %>%
        as.data.frame() %>%
        column_to_rownames("Probe Name") %>%
        as.matrix()

# align rows and column
x <- intersect(rownames(meta), colnames(cmat))
meta <- meta[x, ]
cmat <- cmat[, x]
rm(x)

# format counts as DGElist for downstream
cmat <- cmat %>%
        DGEList() %>%
        normLibSizes()

# save as non-log CPM for CIBERSORTx
cmat %>%
  cpm(log=FALSE) %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  write.table("nanostring/cibersort-input.tsv", 
              sep="\t", row.names=FALSE)
# once, run, load! :)
cibx <- read.csv("nanostring/cibersort-output.csv", check.names=FALSE) %>%
        filter(pval < 0.05) %>%
        # remove extra columns and celltypes with few samples > 0
        select(-pval, -Correlation, -RMSE, -sig.score,
               -starts_with("Macrophage"), # tissue-resident
               -`Naïve B`, -Tfh, -Tregs, -`Act. NK`, -`Act. Mast`) %>%
        # smoosh to long format
        reshape2::melt(id.vars="ID",
                       variable.name="Celltype",
                       value.name="Score") %>%
        # add metadata
        left_join(meta, by="ID")

# plot total samples
sup6$a <- meta %>%
          arrange(Death, NHP) %>%
          mutate(NHP=factor(NHP, levels=unique(NHP))) %>%
          ggplot(aes(DPI, NHP)) +
          geom_line(aes(group=NHP)) +
          geom_point(aes(fill=Group, shape=Group), size=3) +
          scale_shape_manual(NULL, values=group.shape) +
          scale_fill_manual(NULL, values=group.col) +
          labs(x=NULL, y=NULL, title="Samples for mRNA and protein analyses") 

## clustering ------------------------------------------------------------------
# get logCPM matrix and remove batch effect between historical controls and 
# current study
clst <- model.matrix(~0+Daterange, data=meta)
logcpm <- cmat %>%
          cpm(log=TRUE) %>%
          removeBatchEffect(batch=meta$Batch, design=clst)

# cluster with K-means using gap statistic
# min K = bl, early, middle, late (k=4)
# max k = all bleed days plus terminal
clst <- logcpm %>%
        t() %>%
        NbClust::NbClust(method="kmeans", index="gap",
                         min.nc=4, max.nc=length(unique(meta$Daterange)))
clst <- data.frame(Cluster=clst$Best.partition,
                   ID=names(clst$Best.partition))

# run PCA
pca <- logcpm %>%
       t() %>%
       prcomp()
# format PCs
pcs <- summary(pca)$importance["Proportion of Variance", 1:2]
pcs <- round(100*pcs)
pcs <- paste0(names(pcs), " (", pcs, "%)")
# add metadata and cluster info to PCA
pca <- pca$x %>%
       as.data.frame() %>%
       rownames_to_column("ID") %>%
       select(ID, PC1, PC2) %>%
       left_join(meta, by="ID") %>%
       left_join(clst, by="ID")

# plot PCA by cluster
pca %>%
  ggplot(aes(PC1, PC2)) +
  geom_hline(yintercept=0, linetype=3, col="lightgrey") +
  geom_vline(xintercept=0, linetype=3, col="lightgrey") +
  geom_point(aes(shape=Group, fill=as.character(Cluster)), size=3) +
  scale_shape_manual("Treatment", values=group.shape) +
  scale_fill_brewer("Cluster", palette="Set1") +
  labs(x=pcs[1], y=pcs[2], title="mRNA PCA: K-means") +
  guides(fill=guide_legend(override.aes=list(shape=21)),
         shape=guide_legend(override.aes=list(fill="black")))

# plot PCA by stage
sup6$b <- pca %>%
          ggplot(aes(PC1, PC2)) +
          geom_hline(yintercept=0, linetype=3, col="lightgrey") +
          geom_vline(xintercept=0, linetype=3, col="lightgrey") +
          geom_point(aes(shape=Group, fill=Stage), size=3) +
          scale_shape_manual(NULL, values=group.shape) +
          scale_fill_manual(NULL, values=stage.col) +
          labs(x=pcs[1], y=pcs[2], title="mRNA PCA: disease stage") +
          guides(fill=guide_legend(override.aes=list(shape=21, size=5)),
                 shape=guide_legend(override.aes=list(fill="black", size=5))) +
          theme(legend.position="none")
rm(clst, pca, pcs, logcpm)

meta %>%
  filter(Stage!="Pre-response") %>%
  group_by(Group, Stage) %>%
  summarise(Samples=n(),
            .groups="drop") %>%
  arrange(Samples)

# remove pre-response samples from downstream analyses
meta <- meta %>%
        filter(Stage!="Pre-response") %>%
        mutate(Stage=droplevels(Stage))
cmat <- cmat[, meta$ID]
cibx <- cibx %>%
        filter(ID %in% meta$ID) %>%
        mutate(Stage=droplevels(Stage))

# what mRNAs define early/middle/late disease stages?
# compare each stage to all others
rmat <- c("Early", "Middle", "Late") %>%
        lapply(function(i) {
          # set everything other than stage==i to "Other"
          modmat <- meta %>%
                    mutate(Stage=if_else(Stage!=i, "Other", Stage),
                           Stage=factor(Stage),
                           Stage=relevel(Stage, "Other"))
          modmat <- model.matrix(~Batch+Stage, data=modmat)
          colnames(modmat) <- c("Intercept", "Batch", i)
          # run limma
          cmat %>%
            voom(modmat) %>%
            lmFit(modmat) %>%
            eBayes(robust=TRUE) %>%
            get.results(i, .)
        }) %>%
        do.call(rbind, .) %>%
        rename(Stage=coef) %>%
        mutate(Stage=factor(Stage, levels=levels(meta$Stage)))
write.csv(rmat, "nanostring/results-stages.csv", row.names=FALSE, na="")
# format and save for IPA
rmat %>%
  select(Gene, Stage, lfc, padj) %>%
  reshape2::melt(id.vars=c("Gene", "Stage")) %>%
  mutate(variable=interaction(Stage, variable)) %>%
  reshape2::dcast(Gene ~ variable, value.var="value") %>%
  write.csv("nanostring/ipa-input-stage.csv", row.names=FALSE)
# identify top 10 genes uniquely enriched or depleted per stage
topgenes <- unique(rmat$Stage) %>%
            lapply(function(i) {
              # up-reg genes in stage==i not upreg in any other stages
              exclusion.list <- rmat %>%
                                filter(Regulation=="Up", 
                                       Stage!=i) %>%
                                select(Gene) %>%
                                unlist() %>% 
                                unique()
              marker.genes <- rmat %>%
                              filter(Regulation=="Up",
                                     Stage==i,
                                     !(Gene %in% exclusion.list))
              # repeat for down-reg genes and return
              exclusion.list <- rmat %>%
                                filter(Regulation=="Down", 
                                       Stage!=i) %>%
                                select(Gene) %>%
                                unlist() %>% 
                                unique()
              rmat %>%
                filter(Regulation=="Down",
                       Stage==i,
                       !(Gene %in% exclusion.list)) %>%
                rbind(marker.genes)
            }) %>%
            do.call(rbind, .)
# plot volcano and annotate with each stage's marker genes
rmat %>%
  ggplot(aes(lfc, -log10(padj))) +
  geom_point(aes(size=Regulation, col=Regulation), alpha=0.5) +
  ggrepel::geom_text_repel(data=topgenes, aes(label=Gene), 
                           size=5/.pt, max.overlaps=15, force=40) +
  scale_size_manual("Regulation", values=reg.size, na.value=0.5) +
  scale_color_manual("Regulation", values=reg.col, na.value="lightgrey") +
  facet_grid(~Stage) +
  labs(x="Fold change (log2)", y="Adjusted p-value (-log10)",
       title="Characteristic mRNAs per disease stage") +
  guides(size="none", col=guide_legend(override.aes=list(size=3))) +
  theme(legend.position="none")
ggsave("nanostring/volcano-stage.png", units="in", width=8.5, height=3.5)
rm(topgenes)

# celltypes: since we're comparing each stage to all, use wilcoxon
pval <- cibx %>%
        group_by(Celltype) %>%
        rstatix::wilcox_test(Score ~ Stage, ref.group="all") %>%
        # remove celltypes DE at baseline -- only care about post-challenge
        filter(p.adj < 0.05,
               group2!="Baseline") %>%
        # format to add for plotting
        mutate(Stage=group2,
               Differs="Up") %>%
        select(Celltype, Stage, Differs)
cibx %>%
  filter(Celltype %in% pval$Celltype) %>%
  # add in significance info
  left_join(pval, by=c("Celltype", "Stage")) %>% 
  mutate(Stage=factor(Stage, levels=levels(meta$Stage))) %>%
  # plot it and color DE boxplots
  ggplot(aes(Stage, Score)) +
  geom_boxplot(aes(fill=Differs), outlier.shape=21, alpha=0.6) +
  scale_fill_manual(NULL, values=reg.col, na.value="lightgrey") +
  facet_wrap(~Celltype, scales="free_y", ncol=5) +
  labs(x=NULL, y="Cell type score", 
       title="Characteristic cell types per stage") +
  theme(axis.text.x=element_text(angle=45, hjust=1),
        legend.position="none",
        axis.text.y=element_blank(),
        axis.ticks.y=element_line(color="transparent"))
ggsave("nanostring/cibersort-stage.png", units="in", width=8.5, height=4)
rm(pval)

# over time --------------------------------------------------------------------
# keep all baseline samples to increase N and to compare to the same distrib.,
# regardless of treatment group or outcome
# working with three groups here: Survived, succumbed, and treated

# run DE for treated
x <- filter(meta, Group=="Obeldesivir" | Stage=="Baseline")
rmat <- de.time(x, cmat[, x$ID]) %>%
        mutate(Group="Obeldesivir")
# repeat DE for succumbed and survived controls and bind to treated
x <- filter(meta, Group=="Control, survived" | Stage=="Baseline")
rmat <- de.time(x, cmat[, x$ID]) %>%
        mutate(Group="Control, survived") %>%
        rbind(rmat)
x <- meta %>%
     filter(Group=="Control, succumbed" | Stage=="Baseline") %>%
     mutate(Stage=droplevels(Stage)) # no "recovered" here
rmat <- de.time(x, cmat[, x$ID]) %>%
        mutate(Group="Control, succumbed") %>%
        rbind(rmat) %>%
        mutate(Group=factor(Group, levels=names(group.shape)))
rm(x)

# save results
write.csv(rmat, "nanostring/results-time.csv", row.names=FALSE)
# save for IPA
rmat %>%
  select(Gene, Group, Stage, lfc, padj) %>%
  reshape2::melt(id.vars=c("Gene", "Group", "Stage")) %>%
  mutate(variable=interaction(Group, Stage, variable)) %>%
  reshape2::dcast(Gene ~ variable, value.var="value") %>%
  write.csv("nanostring/ipa-input-time.csv", row.names=FALSE)

# plot total DE genes over time
# need the set of all comparisons run
comparisons <- rmat %>%
               select(Group, Stage) %>%
               distinct() %>%
               # add baseline for plotting
               rbind(data.frame(Group=names(group.col),
                                Stage="Baseline"))
# count DEGs and plot it
sup6$c <- rmat %>%
          filter(Significant) %>%
          group_by(Group, Stage) %>%
          summarise(DEGs=n(),
                    .groups="drop") %>%
          # add in missing zeros
          right_join(comparisons, by=c("Group", "Stage")) %>%
          replace_na(list(DEGs=0)) %>%
          # plot it
          ggplot(aes(Stage, DEGs)) +
          geom_hline(yintercept=0, linetype=3, col="lightgrey") +
          geom_line(aes(col=Group, group=Group), lineend="round", linewidth=1) +
          scale_color_manual(NULL, values=group.col) +
          labs(x=NULL, y="Total DE mRNAs", 
               title="mRNA response magnitude") +
          guides(color=guide_legend(override.aes=list(linewidth=1))) +
          theme(axis.text.x=element_text(angle=30, vjust=0.7))
rm(comparisons)

# plot volcano over time for all groups
topgenes <- rmat %>%
            filter(Significant) %>%
            group_by(Group, Stage, Regulation) %>%
            slice_max(order_by=abs(lfc), n=5) %>%
            ungroup()
sup6$d <- rmat %>%
          ggplot(aes(lfc, -log10(padj))) +
          geom_point(aes(size=Regulation, col=Regulation), alpha=0.5) +
          ggrepel::geom_text_repel(data=topgenes, aes(label=Gene), 
                                   size=5/.pt, max.overlaps=15, force=40) +
          scale_size_manual("Regulation", values=reg.size, na.value=0.5) +
          scale_color_manual("Regulation", values=reg.col, na.value="lightgrey") +
          facet_grid(Group ~ Stage) +
          labs(x="Fold change (log2)", y="Adjusted p-value (-log10)",
               title="mRNA expression vs. baseline") +
          guides(size="none", col=guide_legend(override.aes=list(size=3))) +
          theme(legend.position=c(0.85, 0.9))
rm(topgenes, rmat)

# what celltypes change in treated NHP over time?
subtypes <- filter(cibx, Group=="Obeldesivir" | Stage=="Baseline")
# run KW with dunn post-hoc
pval <- subtypes %>%
        group_by(Celltype) %>%
        rstatix::kruskal_test(Score ~ Stage) %>%
        # keep only sig. dif. cell types
        filter(p < 0.05) %>%
        select(Celltype) %>%
        # add back the data and run Dunn with respect to baseline
        left_join(subtypes, by="Celltype") %>%
        group_by(Celltype) %>%
        rstatix::dunn_test(Score ~ Stage, ref.group="Baseline") %>%
        filter(p.adj < 0.05) %>%
        # format to add for plotting
        mutate(Stage=group2,
               Differs="Up") %>%
        select(Celltype, Stage, Differs)
subtypes %>%
  filter(Celltype %in% pval$Celltype) %>%
  # add in significance info
  left_join(pval, by=c("Celltype", "Stage")) %>% 
  mutate(Stage=factor(Stage, levels=levels(meta$Stage))) %>%
  # plot it and color DE boxplots
  ggplot(aes(Stage, Score)) +
  geom_boxplot(aes(fill=Differs), outlier.shape=21, alpha=0.6) +
  scale_fill_manual(NULL, values=reg.col, na.value="lightgrey") +
  facet_wrap(~Celltype, scales="free_y", nrow=1) +
  labs(x=NULL, y="Cell type score", 
       title="Changes in cell types (obeldesivir)") +
  theme(axis.text.x=element_text(angle=45, hjust=1),
        legend.position="none",
        axis.text.y=element_blank(),
        axis.ticks.y=element_line(color="transparent"))
ggsave("nanostring/cibersort-time.png", units="in", width=8.5, height=2.5)
rm(subtypes, pval)

## treatment comparison, controlling for differences from baseline -------------
# 1. Can we distinguish treated survivors from succumbing NHP?
# 2. Can we distinguish treated survivors from natural survivors?

# build model matrix
modmat <- model.matrix(~Batch+Group+Stage+Group:Stage, data=meta)
colnames(modmat) <- colnames(modmat) %>%
                    str_remove_all("Batch|Group|Stage|:|\\(|\\)") 
# remove SuccumbedRecovered, since that doesn't exist
modmat <- modmat[, colnames(modmat)!="Control, succumbedRecovery"]

# run limma
rmat <- cmat[, meta$ID] %>%
        voom(modmat) %>%
        lmFit(modmat) %>%
        eBayes(robust=TRUE)

# get results for each contrast and return
rmat <- colnames(rmat)[9:length(colnames(modmat))] %>%
        lapply(get.results, de.obj=rmat) %>%
        do.call(rbind, .) %>% 
        # extract stage, control outcome group, and update regulation
        mutate(Control=str_extract(coef, "^[A-Z][^A-Z]+"),
               Control=factor(Control, levels=names(group.col)), 
               Stage=factor(str_extract(coef, "(?<=[a-z])[A-Z][a-z]+"), 
                            levels=levels(meta$Stage)),
               Regulation=factor(Regulation, levels=c("Up", "None", "Down"),
                                 labels=c("Control", "None", "Obeldesivir")),
               # differentiate control groups in regulation column
               Regulation=if_else(Regulation=="Control", Control, Regulation),
               Regulation=factor(Regulation, levels=c(names(group.col), "None"))) 
write.csv(rmat, "nanostring/results-treatment.csv", row.names=FALSE)

# plot higher expression per stage
# get combination of all valid comparisons
comparisons <- rmat %>%
               select(Control, Stage) %>%
               distinct() %>%
               cross_join(data.frame(Regulation=names(group.col))) %>%
               filter(Regulation=="Obeldesivir" | Regulation==Control)
fig2$a <- rmat %>%
          filter(Significant) %>%
          group_by(Regulation, Stage, Control) %>%
          summarise(DEGs=n(),
                    .groups="drop") %>%
          right_join(comparisons, by=c("Regulation", "Stage", "Control")) %>%
          replace_na(list(DEGs=0)) %>%
          ggplot(aes(Stage, DEGs)) +
          geom_col(aes(group=interaction(Regulation, Stage), fill=Regulation),
                   position="dodge", col="black") +
          geom_text(aes(group=interaction(Regulation, Stage), label=DEGs, y=DEGs+1),
                    position=position_dodge(width=0.8)) +
          scale_fill_manual("Higher in", values=group.col) +
          scale_y_continuous("Total DE mRNAs", limits=c(0, 15)) +
          facet_wrap(~Control, scales="free_x") +
          labs(x=NULL, title="Treatment-based mRNA differences") +
          theme(legend.position=c(0.25, 0.65),
                axis.text.x=element_text(angle=30, hjust=1))
rm(comparisons)

# plot volcano -- only vs. succumbed
topgenes <- rmat %>%
            filter(Significant,
                   Control=="Control, succumbed") 
rmat %>%
  filter(Control=="Control, succumbed") %>%
  ggplot(aes(lfc, -log10(padj))) +
  geom_point(aes(size=Regulation, col=Regulation), alpha=0.5) +
  ggrepel::geom_text_repel(data=topgenes, aes(label=Gene), 
                           size=5/.pt, max.overlaps=15, force=30) +
  scale_size_manual("Higher in", values=group.size, na.value=0.5) +
  scale_color_manual("Higher in", values=group.col, na.value="lightgrey") +
  scale_y_continuous("Adjusted p-value (-log10)", limits=c(0, 5)) +
  facet_wrap(~Stage, nrow=1) +
  labs(x="Fold change (log2)", y="Adjusted p-value (-log10)",
       title="mRNA expression, treated vs. succumbing controls") +
  guides(size="none", col=guide_legend(override.aes=list(size=3)))
ggsave("nanostring/volcano-treatment.png", units="in", width=8.5, height=3)
# plot late subset
fig2$b <- rmat %>%
          filter(Control=="Control, succumbed",
                 Stage=="Late") %>%
          ggplot(aes(lfc, -log10(padj))) +
          geom_point(aes(size=Regulation, col=Regulation), alpha=0.5) +
          ggrepel::geom_text_repel(data=filter(topgenes, Stage=="Late"), 
                                   aes(label=Gene), 
                                   size=5/.pt, max.overlaps=15, force=30) +
          scale_size_manual("Higher expr. in", values=group.size, na.value=0.5) +
          scale_color_manual("Higher expr. in", values=group.col, na.value="lightgrey") +
          scale_y_continuous("Adjusted p-value (-log10)", limits=c(0, 3)) +
          labs(x="Fold change (log2)", y="Adjusted p-value (-log10)",
               title="Treated vs. controls, late mRNA") +
          guides(size="none", col=guide_legend(override.aes=list(size=3)))
rm(topgenes, modmat, rmat)

## cell types ------------------------------------------------------------------
# what cell types differ in treated animals relative to controls after cx?
subtypes <- filter(cibx, Stage!="Baseline")

# test with KW and dunn post hoc again
pval <- subtypes %>%
        group_by(Celltype, Stage) %>%
        rstatix::kruskal_test(Score ~ Group) %>%
        # keep only sig. dif. cell types
        filter(p < 0.05) %>%
        select(Celltype, Stage) %>%
        # add back the data and run Dunn
        left_join(subtypes, by=c("Celltype", "Stage")) %>%
        group_by(Celltype, Stage) %>%
        rstatix::dunn_test(Score ~ Group, ref.group="Obeldesivir") %>%
        filter(p.adj < 0.05) %>%
        # subset to significantly different celltypes
        select(Celltype) %>%
        unlist() %>%
        unique()

# plot all
subtypes %>%
  filter(Celltype %in% pval) %>%
  # set baseline as its own group
  mutate(Group=if_else(Stage=="Baseline", "Baseline", Group),
         Group=factor(Group, levels=c(names(group.col), "Baseline"))) %>%
  ggplot(aes(Stage, Score)) +
  geom_boxplot(aes(group=interaction(Stage, Group), fill=Group),
               col="black", alpha=0.6, outlier.shape=21) +
  ggpubr::stat_pwc(aes(group=Group), label="p.signif", hide.ns=TRUE, 
                   ref.group="Obeldesivir", bracket.group.by="x.var", tip.length=0) +
  scale_fill_manual(NULL, values=group.col) +
  scale_y_continuous("Cell type score", expand=expansion(c(0.05, 0.15))) +
  facet_wrap(~Celltype, scales="free_y", ncol=4) +
  labs(x=NULL, title="Predicted differential cell types in treated NHP") +
  theme(axis.text.x=element_text(angle=45, hjust=1),
        axis.text.y=element_blank(),
        axis.ticks.y=element_line(color="transparent"))
ggsave("nanostring/cibersort-treatment.png", units="in", width=8.5, height=5)

# clean up
rm(subtypes, pval)

## save figures ----------------------------------------------------------------
# save fig2 object
saveRDS(fig2, "nanostring/fig2.rds")
rm(fig2)

# save SVG of supplemental figure 6
x <- cowplot::plot_grid(sup6$b, sup6$c, ncol=1, align="hv", axis="l", 
                        labels=c("b", "c"))
x <- cowplot::plot_grid(x, sup6$d, nrow=1, labels=c(NA, "d"))
cowplot::plot_grid(sup6$a, x, ncol=1, labels=c("a", NA), rel_heights=c(1, 2))
ggsave("nanostring/sup6.pdf", units="in", width=8.5, height=10)
rm(x, sup6)

## fin -------------------------------------------------------------------------
sessionInfo()
