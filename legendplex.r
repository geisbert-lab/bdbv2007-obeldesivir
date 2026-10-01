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
               "Acute"="#b10026",
               "Recovery"="grey80")
# for volcano
reg.col <- c(Up="#e41a1c", Down="#377eb8")
reg.size <- c(Up=1, Down=1)
group.size <- c("Obeldesivir"=1, 
                "Control, survived"=1, 
                "Control, succumbed"=1)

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
de.time <- function(meta.mat, log.conc) {
  meta.mat <- mutate(meta.mat, Batch=droplevels(Batch), Stage=droplevels(Stage))
  # build model matrix
  modmat <- model.matrix(~Batch+Stage, data=meta.mat)
  colnames(modmat) <- str_remove(colnames(modmat), "^Stage")
  
  # run limma
  de <- log.conc %>%
        lmFit(modmat) %>%
        eBayes(robust=TRUE)
  
  # get results for each contrast and return
  intersect(c("Acute", "Recovery"), colnames(de)) %>%
    lapply(get.results, de.obj=de) %>%
    do.call(rbind, .) %>%
    mutate(Stage=factor(coef, levels=c("Baseline", "Acute", "Recovery"))) %>%
    select(-coef)
}

## inputs ----------------------------------------------------------------------
# metadata
meta <- readxl::read_excel("data.xlsx", "animals") %>%
        select(-Batch)
meta <- readxl::read_excel("data.xlsx", "samplesheet.legendplex") %>%
        left_join(meta, by="NHP") %>%
        mutate(Batch=factor(Batch),
               Stage=factor(Stage, levels=names(stage.col)),
               Group=factor(Group, levels=names(group.shape))) %>%
        # drop D1 samples
        filter(DPI!=1) %>%
        as.data.frame()
rownames(meta) <- meta$ID

# concentration matrix
cmat <- readxl::read_excel("data.xlsx", "matrix.legendplex") %>%
        # average technical duplicates
        reshape2::melt(id.vars="ID",
                       variable.name="Protein",
                       value.name="Concentration") %>%
        group_by(ID, Protein) %>%
        summarise(Concentration=mean(Concentration),
                  .groups="drop") %>%
        reshape2::dcast(Protein ~ ID, value.var="Concentration") %>%
        column_to_rownames("Protein") %>%
        as.matrix()

# align rows and column
x <- intersect(rownames(meta), colnames(cmat))
meta <- meta[x, ]
cmat <- cmat[, x]
rm(x)

# remove plate-based and study-based batch effect
log.cmat <- model.matrix(~0 + Stage, data=meta)
log.cmat <- log2(cmat + 1) %>%
            removeBatchEffect(batch=meta$Batch, design=log.cmat)

## clustering ------------------------------------------------------------------
# cluster with K-means using gap statistic
# max k = all bleed days plus terminal
clst <- log.cmat %>%
         t() %>%
         NbClust::NbClust(method="kmeans", index="gap",
                          max.nc=length(unique(meta$DPI)))
clst <- data.frame(Cluster=clst$Best.partition,
                   ID=names(clst$Best.partition))

# run PCA
pca <- log.cmat %>%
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
  labs(x=pcs[1], y=pcs[2], title="LEGENDplex PCA: K-means") +
  guides(fill=guide_legend(override.aes=list(shape=21)),
         shape=guide_legend(override.aes=list(fill="black")))

# plot PCA by disease stage
pca %>%
  ggplot(aes(PC1, PC2)) +
  geom_hline(yintercept=0, linetype=3, col="lightgrey") +
  geom_vline(xintercept=0, linetype=3, col="lightgrey") +
  geom_point(aes(shape=Group, fill=Stage), size=3) +
  scale_shape_manual(NULL, values=group.shape) +
  scale_fill_manual(NULL, values=stage.col) +
  labs(x=pcs[1], y=pcs[2], title="LEGENDplex PCA: disease stage") +
  guides(fill=guide_legend(override.aes=list(shape=21, size=5)),
         shape=guide_legend(override.aes=list(fill="black", size=5))) +
  theme(legend.box="horizontal")
ggsave("LEGENDplex/pca-stage.png", units="in", width=8.5, height=3)
rm(clst, pca, pcs)

# plot samples per group
meta %>%
  arrange(Death, NHP) %>%
  mutate(NHP=factor(NHP, levels=unique(NHP))) %>%
  ggplot(aes(DPI, NHP)) +
  geom_line(aes(group=NHP)) +
  geom_point(aes(fill=Stage, shape=Group), size=3) +
  scale_shape_manual(NULL, values=group.shape) +
  scale_fill_manual(NULL, values=stage.col) +
  #facet_wrap(~Group, ncol=1, scales="free_y") +
  labs(x=NULL, y=NULL, title="Progression per NHP") +
  guides(fill=guide_legend(override.aes=list(shape=21)),
         shape=guide_legend(override.aes=list(fill="black")))
ggsave("LEGENDplex/samples.png", units="in", width=8.5, height=3)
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

# over time --------------------------------------------------------------------
# keep all baseline samples to increase N and to compare to the same distrib.,
# regardless of treatment group or outcome
# working with three groups here: Survived, succumbed, and treated

# run DE for treated
x <- filter(meta, Group=="Obeldesivir" | Stage=="Baseline")
rmat <- de.time(x, log.cmat[, x$ID]) %>%
        mutate(Group="Obeldesivir")
# repeat DE for succumbed and survived controls and bind to treated
x <- filter(meta, Group=="Control, survived" | Stage=="Baseline")
rmat <- de.time(x, log.cmat[, x$ID]) %>%
        mutate(Group="Control, survived") %>%
        rbind(rmat)
x <- filter(meta, Group=="Control, succumbed" | Stage=="Baseline")
rmat <- de.time(x, log.cmat[, x$ID]) %>%
        mutate(Group="Control, succumbed") %>%
        rbind(rmat) %>%
        mutate(Group=factor(Group, levels=names(group.shape)))
rm(x)

# save results
write.csv(rmat, "LEGENDplex/results-time.csv", row.names=FALSE)

# plot total DE proteins over time
# need the set of all comparisons run
comparisons <- rmat %>%
               select(Group, Stage) %>%
               distinct() %>%
               # add baseline for plotting
               rbind(data.frame(Group=names(group.col),
                                Stage="Baseline"))
# count DEGs and plot it
rmat %>%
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
  labs(x=NULL, y="Total DE proteins", 
       title="Circulating protein response magnitude") +
  guides(color=guide_legend(override.aes=list(linewidth=1))) +
  theme(axis.text.x=element_text(angle=30, vjust=0.7))
ggsave("LEGENDplex/de-time.png", units="in", width=4.25, height=3)
rm(comparisons)

# plot volcano over time for all groups
topgenes <- rmat %>%
            filter(Significant)
rmat %>%
  ggplot(aes(lfc, -log10(padj))) +
  geom_point(aes(size=Regulation, col=Regulation), alpha=0.5) +
  ggrepel::geom_text_repel(data=topgenes, aes(label=Gene), 
                           size=2, force=40) +
  scale_size_manual("Regulation", values=reg.size, na.value=0.5) +
  scale_color_manual("Regulation", values=reg.col, na.value="lightgrey") +
  facet_grid(Group ~ Stage) +
  labs(x="Fold change (log2)", y="FDR-adjusted p-value (-log10)",
       title="Circulating protein abundance vs. baseline") +
  guides(size="none", col=guide_legend(override.aes=list(size=3))) +
  theme(legend.position=c(0.7, 0.15))
ggsave("LEGENDplex/volcano-time.png", units="in", width=4.25, height=7.5)
# plot subset for main figure
rmat <- rmat %>%
  filter(Group=="Obeldesivir" | Group=="Control, succumbed" & Stage=="Acute") %>%
  mutate(facet=paste0(Group, " (", tolower(Stage), ")"))
topgenes <- rmat %>%
  filter(Significant) 
rmat %>% 
  ggplot(aes(lfc, -log10(padj))) +
  geom_point(aes(size=Regulation, col=Regulation), alpha=0.5) +
  ggrepel::geom_text_repel(data=topgenes, aes(label=Gene), 
                           size=2, force=40) +
  scale_size_manual("Regulation", values=reg.size, na.value=0.5) +
  scale_color_manual("Regulation", values=reg.col, na.value="lightgrey") +
  facet_wrap(~facet, nrow=1) +
  labs(x="Fold change (log2)", y="FDR-adjusted p-value (-log10)",
       title="Circulating protein abundance vs. baseline") +
  guides(size="none", col=guide_legend(override.aes=list(size=3))) +
  theme(legend.position=c(0.9, 0.7))
ggsave("LEGENDplex/volcano-time-selected.png", units="in", width=8.5, height=3)

rm(topgenes, rmat)

## treatment comparison, controlling for differences from baseline -------------
# 1. Can we distinguish treated survivors from succumbing NHP?
# 2. Can we distinguish treated survivors from natural survivors?

# build model matrix
modmat <- model.matrix(~Batch+Group+Stage+Group:Stage, data=meta)
colnames(modmat) <- colnames(modmat) %>%
                    str_remove_all("Group|Stage|:|\\(|\\)") 
# remove SuccumbedRecovered, since that doesn't exist
modmat <- modmat[, colnames(modmat)!="Control, succumbedRecovery"]

# run limma
rmat <- log.cmat[, meta$ID] %>%
        lmFit(modmat) %>%
        eBayes(robust=TRUE)

# get results for each contrast and return
rmat <- colnames(rmat)[10:length(colnames(modmat))] %>%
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
               Regulation=factor(Regulation, levels=c(names(group.col), "None"))) %>%
        select(-coef)
write.csv(rmat, "LEGENDplex/results-treatment.csv", row.names=FALSE)

# plot higher expression per stage
# get combination of all valid comparisons
comparisons <- expand.grid(Regulation=names(group.col),
                           Stage=unique(rmat$Stage),
                           Control=unique(rmat$Control)) %>%
               filter(!(Control=="Control, succumbed" & Stage=="Recovery"),
                      !(Control=="Control, succumbed" & Regulation=="Control, survived"),
                      !(Control=="Control, survived" & Regulation=="Control, succumbed"))
rmat %>%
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
  scale_y_continuous("Total DE proteins", limits=c(0, 15)) +
  facet_wrap(~Control, scales="free_x") +
  labs(x=NULL, title="Treatment-based protein differences") +
  theme(axis.text.x=element_text(angle=30, hjust=1),
        legend.position=c(0.25, 0.65))
ggsave("LEGENDplex/degenes-treatment.png", units="in", width=4.25, height=3)
rm(comparisons)

# plot volcano -- only vs. succumbed
topgenes <- filter(rmat, Significant) 
rmat %>%
  ggplot(aes(lfc, -log10(padj))) +
  geom_point(aes(size=Regulation, col=Regulation), alpha=0.5) +
  ggrepel::geom_text_repel(data=topgenes, aes(label=Gene), 
                           size=2, max.overlaps=15, force=30) +
  scale_size_manual("Higher in", values=group.size, na.value=0.5) +
  scale_color_manual("Higher in", values=group.col, na.value="lightgrey") +
  scale_y_continuous("FDR-adjusted p-value (-log10)", limits=c(0, 3)) +
  facet_grid(Control ~ Stage) +
  labs(x="Fold change (log2)", y="FDR-adjusted p-value (-log10)",
       title="Protein abundance, treated vs. controls") +
  guides(size="none", col=guide_legend(override.aes=list(size=3))) +
  theme(legend.position=c(0.75, 0.2))
ggsave("LEGENDplex/volcano-treatment.png", units="in", width=4.25, height=4.5)
# plot late subset
rmat %>%
  filter(Control=="Control, succumbed",
         Stage=="Acute") %>%
  ggplot(aes(lfc, -log10(padj))) +
  geom_point(aes(size=Regulation, col=Regulation), alpha=0.5) +
  ggrepel::geom_text_repel(data=filter(topgenes, 
                                       Stage=="Acute", 
                                       Control=="Control, succumbed"), 
                           aes(label=Gene), 
                           size=2, max.overlaps=15, force=30) +
  scale_size_manual("Higher in", values=group.size, na.value=0.5) +
  scale_color_manual("Higher in", values=group.col, na.value="lightgrey") +
  scale_y_continuous("FDR-adjusted p-value (-log10)", limits=c(0, 3)) +
  labs(x="Fold change (log2)", y="FDR-adjusted p-value (-log10)",
       title="Treated vs. controls, acute protein") +
  guides(size="none", col=guide_legend(override.aes=list(size=3)))
ggsave("LEGENDplex/volcano-treatment-subset.png", 
       units="in", width=4.25, height=3)
rm(topgenes, modmat, rmat)

## compare peak protein abundances ---------------------------------------------
# format batch-corrected log concentration matrix
cmat <- log.cmat %>%
        as.data.frame() %>%
        rownames_to_column("Protein") %>%
        reshape2::melt(id.vars="Protein",
                       variable.name="ID",
                       value.name="logConc") %>%
        # add metadata
        left_join(meta, by="ID")

# calculate fold changes relative to baseline 
bl <- cmat %>%
      filter(Stage=="Baseline") %>%
      rename(Baseline=logConc) %>%
      select(Protein, NHP, Baseline)
bl <- cmat %>%
      filter(Stage=="Acute") %>%
      left_join(bl, by=c("Protein", "NHP")) %>%
      mutate(logConc=logConc-Baseline) %>%
      group_by(Protein, NHP) %>%
      slice_max(order_by=logConc, n=1, with_ties=FALSE)

# what analytes vary within max/min? KW with dunn post hoc
pval.grp <- bl %>%
            group_by(Protein) %>%
            rstatix::kruskal_test(logConc ~ Group) %>%
            # only keep analytes that pass
            filter(p < 0.05) %>%
            select(Protein) %>%
            # add back data and run Dunn
            left_join(bl, by="Protein") %>%
            group_by(Protein) %>%
            rstatix::dunn_test(logConc ~ Group) %>%
            filter(p.adj < 0.05) %>%
            rstatix::add_xy_position(x="Group", step.increase=0)

# get set of proteins with significant differences and plot
peak.plots <- unique(pval.grp$Protein) %>%
  lapply(function(i) {
    # subset concentration
    conc <- filter(bl, Protein==i)
    
    # adding brackets for multiple comparisons is difficult bc yaxis spacing
    # set an increment equal to 10% of the range
    y.increment <- 0.1*diff(range(conc$logConc))
    y.max <- max(conc$logConc)
    
    # init plot
    peakplot <- conc %>%
      ggplot(aes(Group, logConc)) +
      geom_violin(aes(group=Group, fill=Group), 
                   alpha=0.8) +
      scale_fill_manual(NULL, values=group.col, na.value="lightgrey") +
      labs(x=NULL, title=i) +
      theme(legend.position="none")
    
    # add group comparisons if applicable
    pg <- filter(pval.grp, Protein==i)
    if(dim(pg)[1] > 0) {
      # adjust y pos
      pg$y.position <- (1:dim(pg)[1])*y.increment + pg$y.position
      # add to plot
      peakplot <- peakplot +
        ggpubr::stat_pvalue_manual(data=pg)
    }
    
    # adjust y scale and return
    peakplot +
      scale_y_continuous("Max fold change (log2)", 
                         expand=expansion(c(0.05, 0.1))) +
      theme(axis.text.x=element_text(angle=30, hjust=1))
  })
names(peak.plots) <- unique(pval.grp$Protein)
cowplot::plot_grid(plotlist=peak.plots, labels="auto", ncol=4)
ggsave("LEGENDplex/peakplots-all.png", units="in", width=8.5, height=6)

# run it again but just odv vs. succumbed (wilcox/MWU)
pval.grp <- bl %>%
            filter(Group!="Control, survived") %>%
            mutate(Group=droplevels(Group)) %>%
            group_by(Protein) %>%
            rstatix::wilcox_test(logConc ~ Group) %>%
            filter(p < 0.05) %>%
            rstatix::add_xy_position(x="Group", step.increase=0) %>%
            rstatix::add_significance()

# get set of proteins with significant differences and plot
peak.plots <- unique(pval.grp$Protein) %>%
  lapply(function(i) {
    # subset concentration
    conc <- filter(bl, Protein==i, Group!="Control, survived")
    
    # adding brackets for multiple comparisons is difficult bc yaxis spacing
    # set an increment equal to 10% of the range
    y.increment <- 0.1*diff(range(conc$logConc))
    
    # init plot
    peakplot <- conc %>%
      ggplot(aes(Group, logConc)) +
      geom_hline(yintercept=0, linetype=3, col="lightgrey") +
      geom_violin(aes(group=Group, fill=Group), 
                   alpha=0.5) +
      geom_jitter(width=0.2, height=0, size=0.5) +
      scale_fill_manual(NULL, values=group.col, na.value="lightgrey") +
      labs(x=NULL, title=i) +
      theme(legend.position="none")
    
    # add group comparisons if applicable
    pg <- filter(pval.grp, Protein==i)
    if(dim(pg)[1] > 0) {
      # adjust y pos
      pg$y.position <- (1:dim(pg)[1])*y.increment + pg$y.position
      # add to plot
      peakplot <- peakplot +
        ggpubr::stat_pvalue_manual(data=pg, label="p.signif")
    }
    
    # adjust y scale and return
    peakplot +
      scale_y_continuous("Max FC (log2)", limits=c(min(conc$logConc, 0), NA), 
                         expand=expansion(c(0.05, 0.1))) +
      theme(axis.text.x=element_blank(),
            axis.ticks.x=element_blank())
  })
names(peak.plots) <- unique(pval.grp$Protein)
# extract legend
peak.plots$legs <- cowplot::get_legend(peak.plots$Eotaxin + 
                                       theme(legend.position="right"))
cowplot::plot_grid(plotlist=peak.plots, 
                   labels=letters[1:length(unique(pval.grp$Protein))], ncol=6)
ggsave("LEGENDplex/peakplots-all.png", units="in", width=8.5, height=4)

# plot selected
x <- cowplot::plot_grid(plotlist=peak.plots[c("NGAL", "tPA", "IL-6", "IFN-β")], 
                        nrow=1, labels=c("f", "g", "h", "i"))
cowplot::plot_grid(x, peak.plots$legs, rel_widths = c(4, 1))
ggsave("LEGENDplex/peakplots-selected.png", units="in", width=8.5, height=2)

# plot distribution overlap
bl %>%
  filter(Protein %in% unique(pval.grp$Protein),
         Group!="Control, survived") %>%
  ggplot(aes(logConc)) +
  geom_density(aes(fill=Group), alpha=0.5) +
  scale_fill_manual(NULL, values=group.col) +
  facet_wrap(~Protein, scales="free", ncol=6) +
  labs(x="Max fold change (log2)", y="", fill=NULL,
       title="Max fold change distributions in acute disease") +
  theme(axis.text.y=element_blank(),
        axis.ticks.y=element_line(color="transparent"),
        legend.position=c(0.9, 0.25))
ggsave("LEGENDplex/distributions-all.png", 
       units="in", width=8.5, height=4)

## fin -------------------------------------------------------------------------
sessionInfo()
